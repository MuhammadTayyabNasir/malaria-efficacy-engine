"""Boundary and property tests for the region-code to sampling-geography mapping.

What this file is guarding against is **fabricated geography that validates**.  A sampling
point is five significant figures of latitude and longitude; there is nothing about a wrong
one that looks wrong.  POWER will answer a request for the middle of the Indian Ocean with
a perfectly well-formed year of weather, ``EnvironmentSchema`` will accept the resulting
frame, and the Layer 3 back-test will quietly fit a model on the climate of open sea.

So the failures tested here are the ones with no symptom:

* a point that is not inside the region it claims to describe;
* latitude and longitude transposed, which lands every country somewhere else on Earth;
* a region key that does not match the vocabularies this repository actually uses;
* a region that silently contributes zero points;
* a polygon stitched across the antimeridian, where a bounding box covers the whole globe.

``points_in_polygons`` is the single function every containment claim rests on, so it is
not trusted on its own: a Hypothesis property checks it against an **independent**
winding-number implementation written for the test and nothing else.  Two algorithms
agreeing is evidence; one algorithm agreeing with itself is not, and this project has
already been bitten by a suite that agreed with a broken implementation sixteen times.

Nothing here touches the network.  Containment against real boundaries is checked offline
against ``data/geography/region_boundaries_simplified.json``, which the build script
publishes only after proving that every published point still falls inside its own
simplified polygon.
"""

from __future__ import annotations

import hashlib
import json
import math
import warnings
from pathlib import Path
from typing import Any
from urllib.parse import unquote_plus

import numpy as np
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st
from numpy.typing import NDArray

from dse.ingest.environment import (
    LATITUDE_MAX,
    LATITUDE_MIN,
    REGION_CODE_MAX_LEN,
    REGION_CODE_MIN_LEN,
    GridPoint,
    UnknownRegionError,
)
from dse.ingest.geography import (
    DEFAULT_GEOGRAPHY_PATH,
    GEOGRAPHY_FORMAT,
    POWER_GRID_LAT_DEG,
    POWER_GRID_LON_DEG,
    GeographyError,
    NonCountryRegionError,
    farthest_point_sample,
    great_circle_km,
    grid_cells_in_polygons,
    interior_point,
    load_region_geography,
    load_region_points,
    payload_record,
    points_for,
    points_in_polygons,
    points_in_ring,
    provenance,
    refused_regions,
    ring_area_steradians,
    ring_centroid,
    snap_to_power_grid,
)

pytestmark = pytest.mark.boundary

BOUNDARY_PATH = DEFAULT_GEOGRAPHY_PATH.with_name("region_boundaries_simplified.json")

#: The alpha-2 codes the Layer 3 back-test assembles arms for, as measured by
#: ``scripts/analysis/build_region_geography.py`` against ``data/who/`` on 29 December 2026:
#: 49 countries for artemether-lumefantrine, 30 for artesunate-amodiaquine, 52 in union.
#: Written down here on purpose -- the mapping is built from the live assembly, and a test
#: that re-derived the list from the same code could not notice the list changing.
BACKTEST_ALPHA2: frozenset[str] = frozenset(
    [
        "AF",
        "AO",
        "BD",
        "BF",
        "BI",
        "BJ",
        "BR",
        "CD",
        "CF",
        "CG",
        "CI",
        "CM",
        "CO",
        "ER",
        "ET",
        "GA",
        "GH",
        "GM",
        "GN",
        "GQ",
        "ID",
        "IN",
        "KE",
        "KH",
        "KM",
        "LA",
        "LR",
        "MG",
        "ML",
        "MM",
        "MW",
        "MZ",
        "NE",
        "NG",
        "PG",
        "PH",
        "PK",
        "RW",
        "SB",
        "SD",
        "SL",
        "SN",
        "SO",
        "SS",
        "ST",
        "TD",
        "TG",
        "TH",
        "TZ",
        "UG",
        "YE",
        "ZM",
    ]
)


# ----------------------------------------------------------------------------------
# Hand-built polygons with analytically known answers.
# ----------------------------------------------------------------------------------

UNIT_SQUARE = np.asarray([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]])
#: An L: the notch at (0.75, 0.75) is in the bounding box and outside the shape.
EL_SHAPE = np.asarray(
    [[0.0, 0.0], [1.0, 0.0], [1.0, 0.5], [0.5, 0.5], [0.5, 1.0], [0.0, 1.0], [0.0, 0.0]]
)
#: A 4x4 square with a 2x2 hole in the middle, like a country enclosing an enclave.
DONUT_OUTER = np.asarray([[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0], [0.0, 0.0]])
DONUT_HOLE = np.asarray([[1.0, 1.0], [3.0, 1.0], [3.0, 3.0], [1.0, 3.0], [1.0, 1.0]])


def _winding_number(px: float, py: float, ring: np.ndarray) -> int:
    """Independent containment oracle: Sunday's winding number, written for this test.

    Deliberately a *different* algorithm from the ray casting under test, and deliberately
    scalar and slow.  If the two disagree on any point, one of them is wrong and the
    property test says so instead of both agreeing on a shared mistake.
    """
    winding = 0
    n = len(ring)
    for i in range(n - 1 if np.array_equal(ring[0], ring[-1]) else n):
        ax, ay = float(ring[i][0]), float(ring[i][1])
        bx, by = float(ring[(i + 1) % n][0]), float(ring[(i + 1) % n][1])
        side = (bx - ax) * (py - ay) - (px - ax) * (by - ay)
        if ay <= py:
            if by > py and side > 0:
                winding += 1
        elif by <= py and side < 0:
            winding -= 1
    return winding


def _load(path: Path) -> dict[str, Any]:
    payload: dict[str, Any] = json.loads(path.read_text(encoding="utf-8"))
    return payload


@pytest.fixture(scope="module")
def mapping() -> dict[str, Any]:
    if not DEFAULT_GEOGRAPHY_PATH.is_file():
        pytest.fail(
            f"{DEFAULT_GEOGRAPHY_PATH} is missing. It is a committed artefact, not a build "
            f"product: without it environment.py has no regions and Layer 3 cannot be run."
        )
    return _load(DEFAULT_GEOGRAPHY_PATH)


@pytest.fixture(scope="module")
def boundaries() -> dict[str, list[list[list[list[float]]]]]:
    if not BOUNDARY_PATH.is_file():
        pytest.fail(f"{BOUNDARY_PATH} is missing; no point can be checked against a polygon.")
    payload = _load(BOUNDARY_PATH)
    polygons: dict[str, list[list[list[list[float]]]]] = payload["boundaries"]
    return polygons


def _as_arrays(polygons: list[list[list[list[float]]]]) -> list[list[np.ndarray]]:
    return [[np.asarray(ring, dtype=np.float64) for ring in poly] for poly in polygons]


# ----------------------------------------------------------------------------------
# Containment: the function everything else rests on
# ----------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("lon", "lat", "expected"),
    [
        (0.5, 0.5, True),  # dead centre
        (0.001, 0.5, True),  # just inside the west edge
        (0.999, 0.5, True),  # just inside the east edge
        (0.5, 0.001, True),  # just inside the south edge
        (0.5, 0.999, True),  # just inside the north edge
        (-0.001, 0.5, False),  # just outside
        (1.001, 0.5, False),
        (0.5, -0.001, False),
        (0.5, 1.001, False),
        (2.0, 2.0, False),  # far outside
    ],
)
def test_containment_at_the_edges_of_a_known_square(lon: float, lat: float, expected: bool) -> None:
    assert bool(points_in_ring(np.array([lon]), np.array([lat]), UNIT_SQUARE)[0]) is expected


def test_a_point_in_the_notch_of_a_concave_shape_is_outside_it() -> None:
    """The bounding box contains it and the polygon does not.

    This is the Somalia case in miniature, and the reason a bounding-box check is not a
    containment check: Somalia's centroid sits in its own bounding box and in Ethiopia.
    """
    inside = points_in_ring(np.array([0.75, 0.25]), np.array([0.75, 0.25]), EL_SHAPE)
    assert list(inside) == [False, True]


def test_a_point_in_a_hole_is_not_in_the_country_around_it() -> None:
    polygons = [[DONUT_OUTER, DONUT_HOLE]]
    inside = points_in_polygons([2.0, 0.5], [2.0, 0.5], polygons)
    assert list(inside) == [False, True]


def test_winding_order_does_not_change_the_answer() -> None:
    """GeoJSON does not guarantee a winding direction and MAP's layer mixes them.

    Ray casting is insensitive to it by construction; this pins that down, because a
    containment check that depended on winding would silently invert for some countries.
    """
    forward = points_in_ring(np.array([0.5]), np.array([0.5]), UNIT_SQUARE)
    reversed_ring = UNIT_SQUARE[::-1].copy()
    backward = points_in_ring(np.array([0.5]), np.array([0.5]), reversed_ring)
    assert bool(forward[0]) and bool(backward[0])


@settings(max_examples=250, deadline=None)
@given(
    vertices=st.lists(
        st.tuples(
            st.floats(-5.0, 5.0, allow_nan=False, allow_infinity=False),
            st.floats(-5.0, 5.0, allow_nan=False, allow_infinity=False),
        ),
        min_size=3,
        max_size=10,
    ),
    query=st.tuples(
        st.floats(-6.0, 6.0, allow_nan=False, allow_infinity=False),
        st.floats(-6.0, 6.0, allow_nan=False, allow_infinity=False),
    ),
)
def test_ray_casting_agrees_with_an_independent_winding_number(
    vertices: list[tuple[float, float]], query: tuple[float, float]
) -> None:
    """Two different algorithms, or the containment claim is one implementation's opinion.

    Points within a whisker of an edge are skipped: on a boundary the two methods are
    entitled to disagree, and the sample points this module publishes are lattice nodes,
    never deliberately placed on a border.
    """
    ring = np.asarray([*vertices, vertices[0]], dtype=np.float64)
    px, py = query
    edges = np.column_stack([ring[:-1], ring[1:]])
    for ax, ay, bx, by in edges:
        seg = math.hypot(bx - ax, by - ay)
        if seg == 0.0:
            continue
        distance = abs((bx - ax) * (py - ay) - (px - ax) * (by - ay)) / seg
        if distance < 1e-6:
            pytest.skip("query point sits on an edge, where the two methods may differ")
    mine = bool(points_in_ring(np.array([px]), np.array([py]), ring)[0])
    oracle = _winding_number(px, py, ring) != 0
    assert mine == oracle, f"ray casting says {mine}, winding number says {oracle}"


# ----------------------------------------------------------------------------------
# Transposition
# ----------------------------------------------------------------------------------


def test_transposing_latitude_and_longitude_changes_the_answer() -> None:
    """If swapping the axes did not change containment, the axis order would be untested.

    The polygon is a tall thin box over West Africa: (lon 8, lat 10) is inside it and
    (lon 10, lat 8) is not.  Any payload read in the wrong axis order therefore fails this
    rather than quietly relocating every country.
    """
    box = np.asarray([[7.0, 4.0], [9.0, 4.0], [9.0, 14.0], [7.0, 14.0], [7.0, 4.0]])
    correct = bool(points_in_ring(np.array([8.0]), np.array([10.0]), box)[0])
    swapped = bool(points_in_ring(np.array([10.0]), np.array([8.0]), box)[0])
    assert correct is True
    assert swapped is False


def test_every_published_point_is_a_latitude_then_a_longitude(mapping: dict[str, Any]) -> None:
    """``GridPoint`` is ``(latitude, longitude)``; the file must store them under names.

    A positional pair in a JSON file is exactly how a transposition gets in, so the file
    stores ``{"latitude": ..., "longitude": ...}`` and this asserts both the names and the
    ranges.  A latitude above 90 is impossible, so it is proof rather than a heuristic.
    """
    for code, record in mapping["regions"].items():
        for point in record["points"]:
            assert set(point) == {"latitude", "longitude"}, code
            assert -90.0 <= point["latitude"] <= 90.0, (code, point)
            assert -180.0 <= point["longitude"] <= 180.0, (code, point)


def test_the_published_points_would_not_all_survive_being_transposed(
    mapping: dict[str, Any], boundaries: dict[str, list[list[list[list[float]]]]]
) -> None:
    """The containment test above must be able to fail, and this proves it can.

    Feeding the same coordinates in the wrong order must put most points outside their own
    country.  If a transposed mapping passed containment, containment would be checking
    nothing.
    """
    escaped = 0
    total = 0
    for code, record in mapping["regions"].items():
        polygons = _as_arrays(boundaries[code])
        for point in record["points"]:
            total += 1
            # Swapped on purpose: latitude fed as longitude.
            if not bool(points_in_polygons([point["latitude"]], [point["longitude"]], polygons)[0]):
                escaped += 1
    assert total > 0
    assert escaped > total * 0.9, (
        f"only {escaped} of {total} transposed points fell outside their country; a "
        f"containment check that tolerates transposition is not a containment check"
    )


# ----------------------------------------------------------------------------------
# The real mapping
# ----------------------------------------------------------------------------------


def test_every_published_point_is_inside_the_region_it_claims_to_describe(
    mapping: dict[str, Any], boundaries: dict[str, list[list[list[list[float]]]]]
) -> None:
    """The one that matters.

    A point outside its own country is the failure with no symptom: POWER answers it, the
    schema accepts it, and the model learns the weather of somewhere else.
    """
    offenders: dict[str, list[dict[str, float]]] = {}
    for code, record in mapping["regions"].items():
        assert code in boundaries, f"{code} has no boundary to check against"
        polygons = _as_arrays(boundaries[code])
        inside = points_in_polygons(
            [p["longitude"] for p in record["points"]],
            [p["latitude"] for p in record["points"]],
            polygons,
        )
        if not bool(inside.all()):
            offenders[code] = [p for p, ok in zip(record["points"], inside, strict=True) if not ok]
    assert offenders == {}, f"sampling points outside their own country: {offenders}"


def test_no_region_silently_contributes_zero_points(mapping: dict[str, Any]) -> None:
    """A region with no points is not "no weather here", it is a hole in the covariates."""
    empty = [code for code, record in mapping["regions"].items() if not record["points"]]
    assert empty == []
    loaded = load_region_points()
    assert all(len(points) >= 1 for points in loaded.values())


def test_a_region_with_an_empty_point_list_is_refused_at_load(tmp_path: Path) -> None:
    """Refused at load, not at fetch: by fetch time the region is already half built."""
    path = tmp_path / "broken.json"
    path.write_text(
        json.dumps(
            {
                "format": GEOGRAPHY_FORMAT,
                "provenance": {},
                "regions": {"NGA": {"iso2": "NG", "points": []}},
                "refused": {},
            }
        ),
        encoding="utf-8",
    )
    with pytest.raises(GeographyError, match="no sampling points"):
        load_region_geography(path)


def test_the_mapping_covers_exactly_the_countries_the_backtest_draws_arms_from(
    mapping: dict[str, Any],
) -> None:
    published = {record["iso2"] for record in mapping["regions"].values()}
    assert published == set(BACKTEST_ALPHA2), {
        "missing": sorted(BACKTEST_ALPHA2 - published),
        "unexpected": sorted(published - BACKTEST_ALPHA2),
    }


def test_region_keys_match_the_vocabularies_this_repository_actually_uses(
    mapping: dict[str, Any],
) -> None:
    """Both of them.

    ``who_gho.py`` keys on GHO's ``SpatialDim``, which is ISO 3166-1 alpha-3 (``NGA``);
    the Layer 3 back-test keys on the WHO Malaria Threats Map download, which is alpha-2
    (``NG``).  ``docs/ENVIRONMENTAL_DATA.md`` says only ISO3, and that is half the truth.
    Every key must also fit ``environment.py``'s own length window or
    ``build_environment_table`` will refuse it.
    """
    for iso3, record in mapping["regions"].items():
        assert len(iso3) == 3 and iso3.isalpha() and iso3.isupper(), iso3
        iso2 = record["iso2"]
        assert len(iso2) == 2 and iso2.isalpha() and iso2.isupper(), iso2
        for code in (iso3, iso2):
            assert REGION_CODE_MIN_LEN <= len(code) <= REGION_CODE_MAX_LEN, code

    loaded = load_region_geography()
    # One polygon backs both keys, so the two can never disagree about where a country is.
    for iso3, record in mapping["regions"].items():
        assert loaded[iso3].points == loaded[record["iso2"]].points


def test_no_two_countries_claim_the_same_alpha_two_code(tmp_path: Path) -> None:
    """One country's weather answering for another's is a join bug with no symptom."""
    path = tmp_path / "clash.json"
    point = [{"latitude": 9.0, "longitude": 8.125}]
    path.write_text(
        json.dumps(
            {
                "format": GEOGRAPHY_FORMAT,
                "provenance": {},
                "regions": {
                    "NGA": {"iso2": "NG", "points": point},
                    "NER": {"iso2": "NG", "points": point},
                },
                "refused": {},
            }
        ),
        encoding="utf-8",
    )
    with pytest.raises(GeographyError, match="claimed by both"):
        load_region_geography(path)


def test_a_file_from_another_format_is_refused_rather_than_read(tmp_path: Path) -> None:
    path = tmp_path / "future.json"
    path.write_text(json.dumps({"format": "something-else/9", "regions": {}}), encoding="utf-8")
    with pytest.raises(GeographyError, match="declares format"):
        load_region_geography(path)


def test_a_missing_file_says_how_it_is_built(tmp_path: Path) -> None:
    with pytest.raises(GeographyError, match="build_region_geography"):
        load_region_geography(tmp_path / "absent.json")


# ----------------------------------------------------------------------------------
# Regions that are not countries
# ----------------------------------------------------------------------------------


@pytest.mark.parametrize("code", ["GLOBAL", "AFR", "AMR", "EMR", "EUR", "SEAR", "WPR"])
def test_a_non_country_region_is_refused_with_its_reason(code: str) -> None:
    """Refusal is the answer, and it has to say why.

    ``who_gho.py`` publishes WHO region aggregates and a ``GLOBAL`` row.  Giving them
    sampling points would put a mean over every climate on Earth in the same columns as a
    country figure.  The refusal is recorded as data so a reader meets a decision rather
    than an omission.
    """
    reasons = refused_regions()
    assert code in reasons
    assert len(reasons[code]) > 30, "a refusal without a reason is an omission"
    with pytest.raises(NonCountryRegionError) as caught:
        points_for(code)
    assert reasons[code][:20] in str(caught.value)


def test_a_non_country_refusal_is_still_an_unknown_region_to_an_older_caller() -> None:
    """``environment.py`` already raises ``UnknownRegionError``; nothing should have to change."""
    with pytest.raises(UnknownRegionError):
        points_for("GLOBAL")


def test_an_unpublished_country_is_refused_rather_than_guessed() -> None:
    with pytest.raises(UnknownRegionError, match="no sampling points"):
        points_for("ZWE")


# ----------------------------------------------------------------------------------
# The antimeridian
# ----------------------------------------------------------------------------------


def test_no_published_region_is_stitched_across_the_antimeridian(
    boundaries: dict[str, list[list[list[list[float]]]]],
) -> None:
    """A polygon that wraps 180 degrees makes its own bounding box the whole planet.

    ``grid_cells_in_polygons`` lays its lattice over the bounding box of the outer rings,
    so a country expressed as a single ring running from +179 to -179 would be sampled
    across the entire Pacific and most candidate points would be rejected only by the
    ray-cast -- which itself gives the wrong answer for such a ring.  Fiji and Kiribati do
    this; **none of the 52 countries in scope does**, and this test is what keeps that
    true if the region list grows.
    """
    for code, polygons in boundaries.items():
        lons = np.concatenate([np.asarray(poly[0], dtype=np.float64)[:, 0] for poly in polygons])
        assert float(np.ptp(lons)) < 180.0, (
            f"{code} spans {float(np.ptp(lons)):.1f} degrees of longitude: it is either "
            f"stitched across the antimeridian or the axes are transposed"
        )


def test_a_ring_crossing_the_antimeridian_is_not_silently_sampled_worldwide() -> None:
    """The failure mode itself, on a synthetic country, so it is a demonstrated risk.

    A ring from +179 to -179 has a bounding box 358 degrees wide.  The point of this test
    is that the lattice over that box is absurd -- it spans the globe -- which is why the
    guard above exists rather than a fix nobody needs for the countries in scope.
    """
    wrapped = np.asarray(
        [[179.0, -1.0], [-179.0, -1.0], [-179.0, 1.0], [179.0, 1.0], [179.0, -1.0]]
    )
    cells = grid_cells_in_polygons([[wrapped]])
    longitudes = [p.longitude for p in cells]
    assert max(longitudes) - min(longitudes) > 180.0


# ----------------------------------------------------------------------------------
# The sampling rule
# ----------------------------------------------------------------------------------


def test_published_points_sit_on_the_power_lattice_or_say_why_not(
    mapping: dict[str, Any],
) -> None:
    """POWER resolves any request to its own cell, so an unsnapped coordinate is a claim.

    The two exceptions are countries smaller than one POWER cell, where no cell centre
    falls inside the polygon at all; they carry ``smaller_than_one_power_cell`` and are
    sampled at an interior point instead.
    """
    for code, record in mapping["regions"].items():
        sub_cell = record.get("smaller_than_one_power_cell", False)
        for point in record["points"]:
            on_lat = (
                abs(
                    point["latitude"] / POWER_GRID_LAT_DEG
                    - round(point["latitude"] / POWER_GRID_LAT_DEG)
                )
                < 1e-9
            )
            on_lon = (
                abs(
                    point["longitude"] / POWER_GRID_LON_DEG
                    - round(point["longitude"] / POWER_GRID_LON_DEG)
                )
                < 1e-9
            )
            if sub_cell:
                assert record["candidate_cells"] == 0, code
            else:
                assert on_lat and on_lon, (code, point)


def test_a_country_smaller_than_one_power_cell_is_flagged_not_hidden(
    mapping: dict[str, Any],
) -> None:
    """Comoros is 1 678 km2; a POWER cell in the tropics is roughly 3 500 km2.

    No lattice node falls inside it, so POWER answers from a cell that is mostly sea.  That
    is a real property of asking a 50 km reanalysis about a small island and it is flagged
    rather than smoothed over.
    """
    flagged = {
        code
        for code, record in mapping["regions"].items()
        if record.get("smaller_than_one_power_cell")
    }
    assert flagged, "at least Comoros and Sao Tome and Principe are sub-cell"
    for code in flagged:
        record = mapping["regions"][code]
        assert record["candidate_cells"] == 0
        assert len(record["points"]) == 1


def test_sampling_points_are_a_subset_of_the_cells_the_polygon_contains(
    mapping: dict[str, Any], boundaries: dict[str, list[list[list[list[float]]]]]
) -> None:
    """``candidate_cells`` must not be able to claim more than the polygon supports.

    Recomputed here from the committed simplified boundaries rather than trusted: a count
    nobody re-derives is a number that can drift away from the geometry it describes.
    """
    for code, record in mapping["regions"].items():
        if record.get("smaller_than_one_power_cell"):
            continue
        recomputed = len(grid_cells_in_polygons(_as_arrays(boundaries[code])))
        # Simplification moves borders by up to the tolerance, so a handful of edge cells
        # can appear or vanish.  An order-of-magnitude disagreement cannot be that.
        assert recomputed > 0, code
        assert 0.5 <= recomputed / record["candidate_cells"] <= 2.0, (
            code,
            recomputed,
            record["candidate_cells"],
        )
        assert len(record["points"]) <= record["candidate_cells"], code


def test_farthest_point_sampling_is_deterministic_and_spread() -> None:
    candidates = [GridPoint(float(lat), float(lon)) for lat in range(0, 10) for lon in range(0, 10)]
    first = farthest_point_sample(candidates, 6, start_near=(5.0, 5.0))
    second = farthest_point_sample(candidates, 6, start_near=(5.0, 5.0))
    assert first == second, "the rule must not depend on a seed or on iteration order"
    assert len(set(first)) == 6, "no point may be chosen twice"
    assert set(first) <= set(candidates)
    # A clustered choice would silently weight one corner of the country.
    pairwise = [
        float(
            great_circle_km(
                np.array([a.latitude]), np.array([a.longitude]), b.latitude, b.longitude
            )[0]
        )
        for i, a in enumerate(first)
        for b in first[i + 1 :]
    ]
    # Measured: over a 10x10 degree lattice the rule leaves 458 km between the closest
    # chosen pair, while simply taking the first six in lattice order leaves 111 km.  The
    # bar sits between the two, so the degenerate "take the first k" implementation fails
    # this test and a genuine spread passes it.
    assert (
        min(pairwise) > 300.0
    ), f"chosen points are clustered: closest pair {min(pairwise):.0f} km"


def test_asking_for_more_points_than_exist_returns_every_one_rather_than_repeating() -> None:
    candidates = [GridPoint(0.0, 0.0), GridPoint(1.0, 1.0)]
    assert farthest_point_sample(candidates, 10, start_near=(0.0, 0.0)) == tuple(candidates)


def test_asking_for_no_points_is_an_error_not_an_empty_region() -> None:
    with pytest.raises(ValueError, match="count must be positive"):
        farthest_point_sample([GridPoint(0.0, 0.0)], 0, start_near=(0.0, 0.0))


def test_snapping_lands_on_the_lattice_and_does_not_move_twice() -> None:
    snapped = snap_to_power_grid(9.37, 8.11)
    assert snapped == GridPoint(9.5, 8.125)
    assert snap_to_power_grid(*snapped) == snapped


def test_an_interior_point_is_found_for_a_polygon_smaller_than_a_cell() -> None:
    """Smaller than one POWER cell *and* offset from the lattice, so no node is inside."""
    tiny = np.asarray(
        [[43.21, -11.81], [43.29, -11.81], [43.29, -11.73], [43.21, -11.73], [43.21, -11.81]]
    )
    assert grid_cells_in_polygons([[tiny]]) == ()
    # ``near`` is deliberately *outside* the polygon, which is the real case: the centroid
    # of an archipelago is open sea.  The answer must still be a point the polygon
    # contains, so an implementation that simply hands ``near`` back fails here.
    outside = (-11.50, 43.60)
    assert not bool(points_in_polygons([outside[1]], [outside[0]], [[tiny]])[0])
    found = interior_point([[tiny]], near=outside)
    assert bool(points_in_polygons([found.longitude], [found.latitude], [[tiny]])[0])
    # And it is the nearest interior node, not just any: within the polygon's own extent.
    assert 43.21 <= found.longitude <= 43.29
    assert -11.81 <= found.latitude <= -11.73


# ----------------------------------------------------------------------------------
# Arithmetic the rest of the module leans on
# ----------------------------------------------------------------------------------


def test_spherical_area_of_a_known_cap_matches_the_closed_form() -> None:
    """A 1-degree lune at the equator, against the analytic steradian value."""
    lune = np.asarray([[0.0, -90.0], [1.0, -90.0], [1.0, 90.0], [0.0, 90.0], [0.0, -90.0]])
    expected = 4.0 * math.pi * (1.0 / 360.0)
    assert abs(abs(ring_area_steradians(lune)) - expected) < 1e-9


#: A real ring from the fetched payload, quoted verbatim: one of Myanmar's 1 190 polygons
#: in ``Explorer:mapadmin_0_2022``.  Three distinct, collinear vertices spanning 0.0003 deg
#: -- about **33 metres** -- enclosing an area that exact rational arithmetic puts at
#: **exactly zero**.  float64's shoelace sum makes it ``5.684e-14`` instead, which is why an
#: ``area == 0.0`` guard does not fire, and the division that follows put its "centroid" at
#: ``(65.48, 6.70)``: roughly **3 700 km** from a shape 33 m across.
DEGENERATE_SLIVER_MMR = np.asarray(
    [
        [98.2224, 10.0429],
        [98.2221, 10.0426],
        [98.2223, 10.0428],
        [98.2224, 10.0429],
    ]
)


def test_a_zero_area_sliver_does_not_produce_a_centroid_thousands_of_km_away() -> None:
    """The defect Sonar's ``python:S1244`` named on the ``area == 0.0`` guard, on real data.

    This is not a style finding.  The ring's true area *is* zero, the guard tested for
    exactly zero, and floating point put the computed area at 5.684e-14 so the guard did not
    fire.  An exact equality was the wrong test for the condition it guarded.

    Across the 52 countries' 9 626 rings this produced **17** centroids outside their own
    bounding box, the worst a 93-vertex Bangladesh sandbar (0.0066 deg by 0.0032 deg) whose
    centroid came out at ``(-667.03, 409.24)``.  A latitude of 409 is not a point on Earth.
    """
    low_lon, high_lon = 98.2221, 98.2224
    low_lat, high_lat = 10.0426, 10.0429
    centre_lon, centre_lat, _ = ring_centroid(DEGENERATE_SLIVER_MMR)
    assert low_lon <= centre_lon <= high_lon, (
        f"longitude {centre_lon} is outside the ring's own extent "
        f"[{low_lon}, {high_lon}] -- the shoelace sum cancelled away and was divided by"
    )
    assert (
        low_lat <= centre_lat <= high_lat
    ), f"latitude {centre_lat} is outside the ring's own extent [{low_lat}, {high_lat}]"


#: The second real ring quoted verbatim, from Bangladesh: 47 vertices spanning 0.0073 deg
#: by 0.0026 deg of the Ganges delta, exact area **zero**, computed area ``-1.137e-13``.
#: Only two of the 9 626 rings drove the old implementation to report a latitude that does
#: not exist, and both are Bangladeshi sandbars; this is the shorter of the two.  The old
#: guard put its centroid at ``(-630.38, 330.08)``.
DEGENERATE_SLIVER_BGD = np.asarray(
    [
        [90.1684, 22.3284],
        [90.1686, 22.3284],
        [90.1687, 22.3284],
        [90.169, 22.3284],
        [90.1691, 22.3284],
        [90.1693, 22.3284],
        [90.1696, 22.3285],
        [90.1696, 22.3285],
        [90.1693, 22.3284],
        [90.1691, 22.3284],
        [90.169, 22.3284],
        [90.1687, 22.3284],
        [90.1686, 22.3284],
        [90.1684, 22.3284],
        [90.1683, 22.3284],
        [90.1681, 22.3284],
        [90.168, 22.3285],
        [90.1678, 22.3286],
        [90.1673, 22.3289],
        [90.1668, 22.3292],
        [90.1662, 22.3295],
        [90.1655, 22.3299],
        [90.1649, 22.3301],
        [90.1644, 22.3302],
        [90.164, 22.3303],
        [90.1637, 22.3305],
        [90.1636, 22.3306],
        [90.1632, 22.3307],
        [90.1626, 22.3309],
        [90.1623, 22.331],
        [90.1623, 22.331],
        [90.1627, 22.3309],
        [90.1632, 22.3307],
        [90.1636, 22.3306],
        [90.1637, 22.3305],
        [90.164, 22.3303],
        [90.1644, 22.3302],
        [90.1649, 22.3301],
        [90.1655, 22.3299],
        [90.1662, 22.3295],
        [90.1668, 22.3292],
        [90.1673, 22.3289],
        [90.1678, 22.3286],
        [90.168, 22.3284],
        [90.1682, 22.3284],
        [90.1683, 22.3284],
        [90.1684, 22.3284],
    ]
)


def test_a_degenerate_ring_still_reports_a_latitude_that_exists() -> None:
    """The cheapest possible check there is, and the old guard failed it outright.

    Latitude is bounded by 90 as a matter of definition, not of tolerance, so a centroid
    outside that range is proof rather than suspicion.  The old implementation returned
    330.08 for this ring and 409.24 for its 93-vertex neighbour.

    This test exists separately from the bounding-box one because it needs no knowledge of
    the ring at all: anything downstream that treats a centroid as a place on Earth --
    ``great_circle_km``, ``snap_to_power_grid``, a POWER request -- is broken by this
    whatever the ring was.
    """
    _, centre_lat, _ = ring_centroid(DEGENERATE_SLIVER_BGD)
    assert (
        LATITUDE_MIN <= centre_lat <= LATITUDE_MAX
    ), f"latitude {centre_lat} is not a point on Earth"


def test_a_degenerate_ring_centroid_stays_within_the_sandbar_it_describes() -> None:
    """And it must be in the right place, not merely a legal coordinate."""
    centre_lon, centre_lat, _ = ring_centroid(DEGENERATE_SLIVER_BGD)
    assert 90.1623 <= centre_lon <= 90.1696
    assert 22.3284 <= centre_lat <= 22.3310


@settings(max_examples=300, deadline=None)
@given(
    offset=st.tuples(
        st.floats(-179.0, 179.0, allow_nan=False, allow_infinity=False),
        st.floats(-89.0, 89.0, allow_nan=False, allow_infinity=False),
    ),
    scale=st.floats(1e-5, 1.0, allow_nan=False, allow_infinity=False),
    vertices=st.lists(
        st.tuples(
            st.floats(0.0, 1.0, allow_nan=False, allow_infinity=False),
            st.floats(0.0, 1.0, allow_nan=False, allow_infinity=False),
        ),
        min_size=3,
        max_size=12,
    ),
)
def test_a_ring_centroid_always_lies_inside_its_own_bounding_box(
    offset: tuple[float, float], scale: float, vertices: list[tuple[float, float]]
) -> None:
    """The invariant, not the instance.

    The area centroid of a ring lies inside its convex hull and therefore inside its
    bounding box.  That is a mathematical fact with no tolerance in it, which is why the
    implementation checks against the bounding box rather than against an epsilon on an
    area in square degrees -- a threshold right for Sao Tome at 1 013 km2 is not right for
    the DRC.

    ``scale`` shrinks the ring towards degeneracy while ``offset`` pushes it away from the
    origin, which is the combination that causes the cancellation: the products
    ``x_i * y_(i+1)`` are of order ``|x||y|`` while their difference is far smaller.
    """
    offset_lon, offset_lat = offset
    ring = np.asarray(
        [(offset_lon + x * scale, offset_lat + y * scale) for x, y in vertices],
        dtype=np.float64,
    )
    centre_lon, centre_lat, _ = ring_centroid(ring)
    assert math.isfinite(centre_lon) and math.isfinite(centre_lat)
    # Zero extent in an axis leaves a purely relative margin at zero, so the vertex-mean
    # fallback can round a few ULPs outside a box of no height.  Allowing an absolute
    # 1e-9 degrees -- about 0.1 mm -- admits that and nothing else; the failures this
    # guards against were 757 degrees.
    assert ring[:, 0].min() - 1e-9 <= centre_lon <= ring[:, 0].max() + 1e-9
    assert ring[:, 1].min() - 1e-9 <= centre_lat <= ring[:, 1].max() + 1e-9


#: A ring whose planar area is **exactly** zero with a numerator that is **not**: the
#: vertices cross, so the two lobes cancel.  It is the second of the two ways the division
#: can be reached with a zero denominator, and the one that yields an infinity rather than
#: a nan -- numerator -1.0, so ``-inf``.  Both have to land on the fallback, because an
#: infinity passes any bounding-box comparison written with ``<=``.
SELF_CROSSING_RING = np.asarray([[0.0, 0.0], [1.0, 1.0], [1.0, 0.0], [0.0, 1.0], [0.0, 0.0]])

#: Three distinct collinear points: area exactly zero and numerator exactly zero, so the
#: division yields a nan.  The first of the two ways in.
COLLINEAR_RING = np.asarray([[0.0, 0.0], [1.0, 1.0], [3.0, 3.0], [0.0, 0.0]])


@pytest.mark.parametrize(
    ("name", "ring"),
    [
        ("self-crossing, divides to -inf", SELF_CROSSING_RING),
        ("collinear, divides to nan", COLLINEAR_RING),
    ],
)
def test_a_zero_denominator_lands_on_the_fallback_however_it_divides(
    name: str, ring: NDArray[np.float64]
) -> None:
    """There is no ``area == 0.0`` guard any more, so these two paths are live.

    Removing that guard was the right call -- over the 9 626 rings of the fetched payload,
    36 reach this division with an exactly-zero area and removing the guard changed the
    result for none of them -- but "unreachable in effect" is a claim worth pinning down,
    since it is now the only thing standing between a zero denominator and a published
    coordinate.

    Measured while writing this: deleting the ``isfinite`` check does **not** make this
    test fail, because the bounding-box test is two-sided.  ``-inf`` fails ``low <= centre``
    rather than passing ``centre <= high``; ``+inf`` fails the upper bound; and every
    comparison against nan is false.  So the two checks are mutually redundant, and the
    finiteness check is kept for saying plainly what it means, not because the box needs
    it.  That is worth knowing rather than assuming, which is why it is written down here:
    a future simplification that keeps only ``isfinite`` and drops the box would be a
    serious regression -- the box is what catches the 17 real offenders, and none of those
    is infinite.
    """
    centre_lon, centre_lat, area = ring_centroid(ring)
    assert area == 0.0, name
    assert math.isfinite(centre_lon) and math.isfinite(centre_lat), name
    assert ring[:, 0].min() <= centre_lon <= ring[:, 0].max(), name
    assert ring[:, 1].min() <= centre_lat <= ring[:, 1].max(), name


def test_a_degenerate_ring_lets_no_numpy_warning_escape() -> None:
    """Dividing by zero is now a documented code path, so it must be silent.

    ``pyproject.toml`` only turns ``DeprecationWarning`` from ``dse.*`` into an error, so a
    stray ``RuntimeWarning`` would not fail the suite -- it would just print, on a path the
    tests above exercise on purpose, and teach a reader to ignore numpy warnings from this
    module.  This test is the reason the division is wrapped in ``np.errstate``.
    """
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        for ring in (SELF_CROSSING_RING, COLLINEAR_RING, DEGENERATE_SLIVER_MMR):
            ring_centroid(ring)


def test_the_centroid_of_a_square_is_its_middle() -> None:
    cx, cy, area = ring_centroid(UNIT_SQUARE)
    assert (round(cx, 9), round(cy, 9)) == (0.5, 0.5)
    assert abs(abs(area) - 1.0) < 1e-9


def test_great_circle_distance_matches_a_known_pair() -> None:
    """London to Paris, 343 km by the standard figure."""
    distance = float(great_circle_km(np.array([51.5074]), np.array([-0.1278]), 48.8566, 2.3522)[0])
    assert 340.0 < distance < 346.0


def test_distance_from_a_point_to_itself_is_zero() -> None:
    assert float(great_circle_km(np.array([9.0]), np.array([8.0]), 9.0, 8.0)[0]) == 0.0


# ----------------------------------------------------------------------------------
# Provenance
# ----------------------------------------------------------------------------------


def test_every_coordinate_can_be_traced_to_a_request(mapping: dict[str, Any]) -> None:
    """The whole point of the exercise: no coordinate came from anywhere but a fetch."""
    block = provenance()
    assert block["layer"] == "Explorer:mapadmin_0_2022"
    assert block["request_url"].startswith("https://data.malariaatlas.org/geoserver/ows")
    # The CQL filter is what ties the payload to this exact set of countries, so it has to
    # be in the recorded URL and not merely implied by it.  Decoded, because requests
    # percent-encodes the filter and the test is about the request, not its spelling.
    decoded = unquote_plus(block["request_url"])
    assert "iso2 IN (" in decoded
    for record in mapping["regions"].values():
        assert f"'{record['iso2']}'" in decoded, record["iso2"]
    assert len(block["payload_sha256"]) == 64
    assert block["feature_count"] == len(mapping["regions"])
    assert "built_utc" in block


def test_the_digest_a_reviewer_can_recompute_is_published_and_is_not_the_other_one() -> None:
    """``payload_sha256`` answers "what arrived", not "has the source moved".

    GeoServer stamps ``timeStamp`` into every response, so two fetches of unchanged
    boundaries hash differently: measured on 29 December 2026, 94 minutes apart, the
    literal digests were ``3d5653c3...`` and ``765e4f37...`` while the content digest was
    ``e11e53dc...`` both times and every one of the 394 points was unchanged.

    A provenance field that cannot be recomputed cannot distinguish "the boundaries
    changed" from "the clock advanced", which is the only question it is there to answer,
    so both digests are published and the file says which is which.  The two must differ:
    equal digests would mean the volatile key was not actually excluded.
    """
    block = provenance()
    assert len(block["content_sha256"]) == 64
    assert block["content_sha256"] != block["payload_sha256"]
    assert "timeStamp" in block["content_sha256_recipe"]
    assert "cannot be reproduced" in block["payload_sha256_note"]


def test_the_recorded_size_counts_the_same_bytes_the_digest_hashes() -> None:
    """``payload_bytes`` and ``payload_sha256`` have to describe one object, or neither helps.

    They did not.  ``payload_bytes`` was ``len(json.dumps(payload))`` -- a *re-serialisation*
    with Python's default ``", "`` separators -- while the digest was over the bytes that
    arrived.  On the cached payload that is 41 052 731 against 36 968 658 on disk: a reviewer
    checking the download finds a 36.97 MB file whose digest matches and whose recorded size
    is 4 MB larger, and cannot tell which field to believe.

    The fixture below is the defect in miniature.  Its literal bytes are compact; a
    re-serialisation inflates them, exactly as it inflated the real payload, so a
    ``payload_record`` that measured the parsed object instead of ``raw`` fails here.
    """
    raw = b'{"type":"FeatureCollection","features":[{"a":1,"b":2}],"timeStamp":"2026-01-01"}'
    inflated = json.dumps(json.loads(raw))
    assert len(inflated) > len(raw), "fixture must actually be inflated by re-serialisation"

    record = payload_record(raw)
    assert record["payload_bytes"] == len(raw)
    assert record["payload_sha256"] == hashlib.sha256(raw).hexdigest()


def test_the_content_digest_ignores_the_clock_and_nothing_else() -> None:
    """Two responses differing only in ``timeStamp`` must agree; differing in data must not.

    The first half is what makes the digest recomputable.  The second half is what stops it
    becoming useless: a digest that ignored too much would agree with everything, which is
    the failure mode of hashing a summary instead of the content.
    """
    base = b'{"type":"FeatureCollection","features":[{"a":1}],"timeStamp":"2026-01-01T00:00:00Z"}'
    later = b'{"type":"FeatureCollection","features":[{"a":1}],"timeStamp":"2026-12-29T11:38:40Z"}'
    moved = b'{"type":"FeatureCollection","features":[{"a":2}],"timeStamp":"2026-01-01T00:00:00Z"}'

    assert payload_record(base)["payload_sha256"] != payload_record(later)["payload_sha256"]
    assert payload_record(base)["content_sha256"] == payload_record(later)["content_sha256"]
    assert payload_record(base)["content_sha256"] != payload_record(moved)["content_sha256"]


def test_each_country_carries_the_authority_its_boundary_came_from(
    mapping: dict[str, Any],
) -> None:
    """MAP's layer names a source per country -- a national bureau, GADM, GAUL, WHO.

    Carrying it per region rather than citing "MAP" means a reader can tell a boundary
    from Uganda's own bureau of statistics from one interpolated out of GADM v2.8.
    """
    for code, record in mapping["regions"].items():
        assert record["boundary_source"], f"{code} has no boundary source"
        assert record["name"], f"{code} has no name"
