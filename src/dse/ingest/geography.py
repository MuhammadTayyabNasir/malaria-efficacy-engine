"""Where a region *is*: the sampling geography ``environment.py`` refuses to invent.

``src/dse/ingest/environment.py`` takes ``regions: region_code -> sample points`` with no
default, because NASA POWER is a *point* API and a coordinate table written from memory is
fabricated data wearing a schema.  This module is the other half: it loads a mapping that
was **derived from fetched polygons**, and it carries the provenance of every coordinate so
a reader can re-issue the request that produced it.

Where the polygons come from
----------------------------
The Malaria Atlas Project's open GeoServer, layer ``Explorer:mapadmin_0_2022``, over WFS.
No account, no key, no form, no terms to accept -- the same access test every source in
``docs/ENVIRONMENTAL_DATA.md`` had to pass.  The layer publishes ``iso`` (ISO 3166-1
alpha-3), ``iso2`` (alpha-2), ``name_0`` and a per-country ``source`` naming the national
authority or global product each boundary came from, so provenance survives down to the
individual country rather than stopping at "MAP".

Why the sample points are grid cells and not a centroid
-------------------------------------------------------
A country's area centroid is the obvious primitive and it is the wrong one, by measurement
rather than by argument: for 6 of the 52 countries the Layer 3 back-test draws arms from
(``ID``, ``KM``, ``PH``, ``SB``, ``SO``, ``ST``) the area centroid falls **outside the
country**, because an archipelago's centre of area is open sea and Somalia is a crescent.
A "country point" in the Indian Ocean would have been fetched happily by POWER and would
have validated against every schema in this project.

The primitive here is instead the centre of a **POWER grid cell that lies inside the
country**.  POWER resolves any request to its own 0.5 deg latitude by 0.625 deg longitude
MERRA-2 cell -- roughly 55 km by 60 km in the tropics -- so a coordinate quoted to finer
than that is false precision, and snapping the sample to the grid says so in the data.

How many points, and which ones
-------------------------------
The count is not a preference.  ``docs/ENVIRONMENTAL_DATA.md`` records the measurement: the
error of a ``k``-point mean against the mean over *every* in-country POWER cell falls fast
for the first few points and then flattens, because the fields are spatially correlated.
The chosen ``k`` is the point past which more POWER requests buy almost nothing.

Which ``k`` cells is decided by deterministic **farthest-point sampling**: start from the
in-country cell nearest the polygon's area centroid, then repeatedly add the in-country cell
farthest (great-circle) from every cell already chosen.  No random seed, no hand-placed
coordinate, and a well-spread sample rather than a clustered one -- which is what an
unweighted mean of a spatial field needs.

What this still loses
---------------------
Everything ``environment.py``'s own docstring says it loses, undiminished.  The points are
spread by **area**, not by population and not by where transmission actually happens, so a
country mean still averages a desert with a delta.  Spreading the sample does not make the
mean meaningful; it only stops the mean being an accident of one arbitrary location.  The
fix is sub-national region codes or population weighting, and neither is in this release.

Regions that are not countries
-------------------------------
``who_gho.py``'s vocabulary also contains WHO region codes (``AFR``, ``SEAR``, ...) and
``GLOBAL``.  Those are **refused**, with the reason, rather than given points.  A rainfall
mean over Africa is not a covariate of anything: the continent contains every climate the
model is trying to tell apart, so the aggregation would average the signal away and then
present the result in the same columns as a country figure.  The refusal is recorded in the
data file as data, so a reader sees a decision rather than an omission.

Two region-code vocabularies, not one
-------------------------------------
``docs/ENVIRONMENTAL_DATA.md`` and ``environment.py`` both say ``region_code`` is ISO3.
That is true of ``who_gho.py``, whose codes come from GHO's ``SpatialDim`` (``NGA``,
``UGA``), and **not** true of the Layer 3 back-test, whose ``region_code`` comes from the
WHO Malaria Threats Map download and is alpha-2 (``NG``, ``UG``) -- see
``docs/WHO_THREATS_MAP.md`` section 7, which flags the same thing.  Both are real keys in
this repository, so the mapping is published under **both**, from one fetched polygon per
country, and :func:`load_region_points` returns both.  Mapping one to the other is not done
here: nothing silently rewrites a region code.
"""

from __future__ import annotations

import hashlib
import json
import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Final

import numpy as np
from numpy.typing import NDArray

from dse.ingest.environment import GridPoint, UnknownRegionError

#: POWER's meteorological grid, from its own methodology page: "1/2 degree latitude by
#: 5/8 degree longitude grid from GMAO MERRA-2".  Sample points are snapped to it because
#: POWER resolves them to it anyway; a finer coordinate is precision the source does not
#: have.
POWER_GRID_LAT_DEG: Final[float] = 0.5
POWER_GRID_LON_DEG: Final[float] = 0.625

#: The open WFS this mapping is derived from.  Probed unauthenticated on 29 December 2026:
#: GetCapabilities returned HTTP 200 and 279 469 bytes.
MAP_WFS_URL: Final[str] = "https://data.malariaatlas.org/geoserver/ows"
MAP_ADMIN0_LAYER: Final[str] = "Explorer:mapadmin_0_2022"

#: Mean Earth radius (IUGG), for the great-circle distances farthest-point sampling uses.
EARTH_RADIUS_KM: Final[float] = 6371.0088

DEFAULT_GEOGRAPHY_PATH: Final[Path] = (
    Path(__file__).resolve().parents[3] / "data" / "geography" / "region_sampling_points.json"
)

#: Schema version of the data file.  Bumped when the file's shape changes, so a loader
#: cannot read a file it does not understand and call the result geography.
GEOGRAPHY_FORMAT: Final[str] = "dse-region-sampling-points/1"


class GeographyError(RuntimeError):
    """Raised when the sampling-geography file is absent, unreadable or inconsistent."""


class NonCountryRegionError(UnknownRegionError):
    """Raised for a region code that is real but has no defensible sampling geography.

    A subclass of :class:`~dse.ingest.environment.UnknownRegionError` so a caller that
    already handles "no points for this region" keeps working, while a caller that wants to
    tell "we have not built this country yet" from "this region cannot have points" can.
    """


@dataclass(frozen=True)
class RegionGeography:
    """One region's sampling points, with enough provenance to re-derive them."""

    region_code: str
    iso3: str
    iso2: str
    name: str
    points: tuple[GridPoint, ...]
    #: How many in-country POWER cells existed to choose from.  ``points`` is a subset.
    candidate_cells: int
    #: Spherical area of the fetched polygon, km^2.
    area_km2: float
    #: The per-country ``source`` attribute of the MAP feature: the authority or product
    #: the boundary itself came from.
    boundary_source: str
    #: ``True`` when the polygon's own area centroid falls outside the polygon, which is
    #: why this module does not use centroids.
    centroid_outside: bool


# ----------------------------------------------------------------------------------
# Spherical and planar geometry.  Pure numpy: this project carries no GIS stack, and
# docs/ENVIRONMENTAL_DATA.md rejected three otherwise-good sources rather than add one.
# ----------------------------------------------------------------------------------


def _closed(ring: NDArray[np.float64]) -> NDArray[np.float64]:
    """Ensure a ring's first vertex is repeated last, so edges wrap."""
    if ring.shape[0] >= 2 and bool(np.all(ring[0] == ring[-1])):
        return ring
    return np.vstack([ring, ring[:1]])


def payload_record(raw: bytes) -> dict[str, Any]:
    """Everything provenance says about the response, all of it measured on ``raw``.

    This exists as one function taking one ``bytes`` because the two fields disagreed when
    it did not.  ``payload_bytes`` used to be ``len(json.dumps(payload))`` -- the length of
    a *re-serialisation* with Python's default ``", "`` separators -- while
    ``payload_sha256`` was the digest of the bytes that actually arrived.  Measured on the
    cached payload: 36 968 658 bytes on disk, 36 968 674 re-serialised compactly, and
    **41 052 731** re-serialised the way the field was computed, which is the number that
    was published.  A reviewer checking the download would have found a 36.97 MB file whose
    digest matched and whose recorded size was 4 MB larger.

    That is the same defect as the one ``content_sha256`` exists to fix, reached twice: a
    provenance field that does not describe what its name claims.  Taking ``raw`` and
    nothing else makes it structurally impossible for the size and the digest to be
    measured on different objects.

    Two digests are published because only one of them can be rechecked.  GeoServer stamps
    ``"timeStamp":"2026-12-29T11:38:40.094Z"`` into every response, so two fetches of
    unchanged boundaries hash differently -- measured 94 minutes apart, ``3d5653c3...`` and
    ``765e4f37...``, against a ``content_sha256`` of ``e11e53dc...`` both times and not one
    of the 394 points moved.  ``payload_sha256`` records what arrived; ``content_sha256``,
    over the response with ``timeStamp`` dropped and keys sorted, answers "have the
    boundaries moved", which is the question the field is there for.

    The timestamp is 24 characters wide, so it is also why the old ``payload_bytes`` looked
    stable across fetches: a fixed-width field cannot change a length.  That agreement was
    an artefact of the bug, not evidence of anything.
    """
    payload = json.loads(raw)
    stable = {k: v for k, v in payload.items() if k != "timeStamp"}
    canonical = json.dumps(stable, sort_keys=True, separators=(",", ":"))
    return {
        "payload_sha256": hashlib.sha256(raw).hexdigest(),
        "payload_sha256_note": (
            "SHA-256 of the literal response, the same bytes payload_bytes counts. "
            "GeoServer stamps its own clock into every answer, so this records a download "
            "and cannot be reproduced; use content_sha256 to check whether the boundaries "
            "themselves moved."
        ),
        "content_sha256": hashlib.sha256(canonical.encode("utf-8")).hexdigest(),
        "content_sha256_recipe": (
            "sha256 of json.dumps({k: v for k, v in response.items() if k != 'timeStamp'}, "
            'sort_keys=True, separators=(",", ":")).encode("utf-8")'
        ),
        "payload_bytes": len(raw),
    }


def ring_area_steradians(ring: NDArray[np.float64]) -> float:
    """Signed spherical area of a ring of ``(lon, lat)`` degrees, in steradians.

    Chamberlain & Duquette's formula.  Used for areas and for area-weighted centroids; the
    sign carries the winding direction, which is why callers take the absolute value.
    """
    closed = _closed(np.asarray(ring, dtype=np.float64))
    lon = np.radians(closed[:, 0])
    lat = np.radians(closed[:, 1])
    terms = (lon[1:] - lon[:-1]) * (2.0 + np.sin(lat[:-1]) + np.sin(lat[1:]))
    return float(terms.sum() / 2.0)


#: Slack allowed when checking a computed centroid against its own ring's bounding box,
#: as a fraction of that ring's own extent.  Relative, so it introduces no absolute scale:
#: it covers rounding in the comparison itself, nothing more.  A legitimate centroid that
#: sits exactly on a bounding-box edge -- a triangle's does not, but a degenerate-looking
#: real shape's can -- is within about 1e-16 of it relatively, so one part in a billion is
#: generous by seven orders of magnitude and still rejects the failures measured below.
_CENTROID_BBOX_SLACK: Final[float] = 1e-9


def ring_centroid(ring: NDArray[np.float64]) -> tuple[float, float, float]:
    """Planar area centroid of a ``(lon, lat)`` ring, with the signed planar area.

    Planar in degrees, deliberately.  The centroid is only ever used as the *starting
    point* of farthest-point sampling and as a per-polygon weight, and every candidate it
    picks from is a real in-country grid cell, so the projection error cannot put a
    published point anywhere a polygon does not contain.  It is not published as "the
    centre" of anything.

    Why this is not a plain shoelace divided by a plain area
    -------------------------------------------------------
    Because that was wrong on the real data, and silently.  Of the 9 626 rings in the 52
    countries' admin-0 polygons, **17 produced a centroid outside their own bounding box**;
    the worst was a 93-vertex Bangladesh sandbar spanning 0.0066 deg by 0.0032 deg -- about
    700 m by 350 m in the Ganges delta -- whose centroid came out at
    ``(-667.03, 409.24)``.  A latitude of 409 is not a point on Earth.

    Two separate things were wrong, and both are fixed here:

    1. **Catastrophic cancellation.**  The products ``x_i * y_(i+1)`` are of order
       ``|x||y|`` -- about 2 000 at Bangladesh's coordinates -- while their difference, for
       a sliver, is around 1e-13 of that.  Computing the sum about the ring's own centre
       instead of about ``(0, 0)`` removes it: on that ring the shoelace sum goes from
       ``-1.137e-13`` to ``-7.111e-19``, **159 878 times smaller**, against a true area that
       exact rational arithmetic puts at **exactly 0**.  The formula is translation
       invariant in exact arithmetic, so this changes no correct answer.
    2. **An exact equality guarding a division.**  The previous guard was ``area == 0.0``.
       The true area of that ring *is* zero and the computed one was ``-1.137e-13``, so the
       guard did not fire and the division went ahead.  That is ``python:S1244`` in Sonar's
       terms, and it is not a style preference here: the exact comparison was the wrong
       test for the condition it guarded, and four of the seventeen offenders have an
       exactly-zero true area that float64 never reports as zero.

    The replacement is a **validity check, not a tolerance**.  The area centroid of a simple
    ring lies inside its convex hull and therefore inside its bounding box; a result outside
    it, or not finite, is *proof* that the sum cancelled away rather than a number to be
    trusted.  No epsilon on an area in square degrees has to be justified, which matters
    because a threshold right for Sao Tome at 1 013 km2 is not right for the DRC.

    When the result is unusable the vertex mean is returned, which is always inside the
    convex hull -- the same fallback the exact-zero branch used to take.

    There is deliberately **no** guard on ``area`` left in front of the division: the
    validity check subsumes it, as the comment on the division records with the
    measurement.  A float equality that decides nothing is worse than no equality at all,
    because it reads as though the scale question had been answered.
    """
    closed = _closed(np.asarray(ring, dtype=np.float64))
    x, y = closed[:, 0], closed[:, 1]

    origin_x = float(x.mean())
    origin_y = float(y.mean())
    local_x = x - origin_x
    local_y = y - origin_y
    cross = local_x[:-1] * local_y[1:] - local_x[1:] * local_y[:-1]
    area = float(cross.sum() / 2.0)

    # Always inside the convex hull, so it is a safe answer whenever the real one is not.
    fallback = (float(x[:-1].mean()), float(y[:-1].mean()), area)

    # No guard on ``area`` before this division, by measurement rather than by nerve.  An
    # exactly-zero area divides to nan when the numerator is zero too and to +-inf when it
    # is not -- both exist among real rings: a collinear sliver gives the first and a
    # self-crossing figure-eight ring gives the second, numerator -1.0 -> -inf.  The
    # numerator is always a ``numpy.float64``, never a Python float, so the division
    # yields a value and cannot raise ``ZeroDivisionError``.  ``isfinite`` rejects nan and
    # both infinities alike and returns this same fallback, so an ``area == 0.0`` guard in
    # front of it is unreachable in effect: over the 9 626 rings of the fetched admin-0
    # payload, 36 take that path and removing the guard changes the result for none of
    # them.  An exact float equality that decides nothing is worse than none, because it
    # reads as though the scale question had been answered somewhere.
    with np.errstate(invalid="ignore", divide="ignore"):
        centre_x = float(((local_x[:-1] + local_x[1:]) * cross).sum() / (6.0 * area)) + origin_x
        centre_y = float(((local_y[:-1] + local_y[1:]) * cross).sum() / (6.0 * area)) + origin_y
    if not (math.isfinite(centre_x) and math.isfinite(centre_y)):
        return fallback

    low_x, high_x = float(x.min()), float(x.max())
    low_y, high_y = float(y.min()), float(y.max())
    slack_x = (high_x - low_x) * _CENTROID_BBOX_SLACK
    slack_y = (high_y - low_y) * _CENTROID_BBOX_SLACK
    inside_own_extent = (
        low_x - slack_x <= centre_x <= high_x + slack_x
        and low_y - slack_y <= centre_y <= high_y + slack_y
    )
    if not inside_own_extent:
        return fallback
    return centre_x, centre_y, area


def points_in_ring(
    lon: NDArray[np.float64], lat: NDArray[np.float64], ring: NDArray[np.float64]
) -> NDArray[np.bool_]:
    """Ray-casting containment for many points against one ring, vectorised.

    ``ring`` is ``(n, 2)`` of ``(lon, lat)``.  A point exactly on an edge is not promised
    either way -- the sample points are cell centres on a 0.5 x 0.625 degree lattice and a
    national border falling exactly on one is not a case this has to decide.
    """
    closed = _closed(np.asarray(ring, dtype=np.float64))
    x1 = closed[:-1, 0][None, :]
    y1 = closed[:-1, 1][None, :]
    x2 = closed[1:, 0][None, :]
    y2 = closed[1:, 1][None, :]
    px = np.asarray(lon, dtype=np.float64)[:, None]
    py = np.asarray(lat, dtype=np.float64)[:, None]
    straddles = (y1 > py) != (y2 > py)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        crossing_lon = x1 + (py - y1) * (x2 - x1) / (y2 - y1)
    hits = straddles & (px < crossing_lon)
    return np.asarray(hits.sum(axis=1) % 2 == 1)


def points_in_polygons(
    lon: Sequence[float] | NDArray[np.float64],
    lat: Sequence[float] | NDArray[np.float64],
    polygons: Sequence[Sequence[NDArray[np.float64]]],
) -> NDArray[np.bool_]:
    """Containment against a MultiPolygon: inside an outer ring and in none of its holes.

    ``polygons`` is a sequence of polygons, each a sequence of rings whose first element is
    the outer ring and whose remainder are holes.
    """
    px = np.asarray(lon, dtype=np.float64)
    py = np.asarray(lat, dtype=np.float64)
    if px.shape != py.shape:
        raise ValueError(f"lon and lat must be the same length, got {px.shape} and {py.shape}")
    inside = np.zeros(px.shape, dtype=bool)
    for rings in polygons:
        outer = np.asarray(rings[0], dtype=np.float64)
        # Bounding-box prefilter.  Archipelagos reach a few thousand polygons (Indonesia
        # has 2 938 in this layer) and without this the ray-cast runs against every island
        # for every query point.
        in_box = (
            (px >= outer[:, 0].min())
            & (px <= outer[:, 0].max())
            & (py >= outer[:, 1].min())
            & (py <= outer[:, 1].max())
        )
        if not in_box.any():
            continue
        candidates = np.flatnonzero(in_box)
        hit = points_in_ring(px[candidates], py[candidates], outer)
        for hole in rings[1:]:
            hit &= ~points_in_ring(px[candidates], py[candidates], np.asarray(hole, np.float64))
        inside[candidates] |= hit
    return inside


def great_circle_km(
    lat_a: NDArray[np.float64],
    lon_a: NDArray[np.float64],
    lat_b: float,
    lon_b: float,
) -> NDArray[np.float64]:
    """Great-circle distance in km from many points to one, by the haversine formula.

    Haversine rather than the spherical law of cosines because the candidate cells of a
    small country are a few km apart, where the cosine form loses its precision.
    """
    phi_a = np.radians(np.asarray(lat_a, dtype=np.float64))
    phi_b = math.radians(lat_b)
    d_phi = phi_a - phi_b
    d_lambda = np.radians(np.asarray(lon_a, dtype=np.float64) - lon_b)
    h = np.sin(d_phi / 2.0) ** 2 + np.cos(phi_a) * math.cos(phi_b) * np.sin(d_lambda / 2.0) ** 2
    return np.asarray(2.0 * EARTH_RADIUS_KM * np.arcsin(np.sqrt(np.clip(h, 0.0, 1.0))))


def snap_to_power_grid(latitude: float, longitude: float) -> GridPoint:
    """Snap a coordinate to the nearest POWER cell centre.

    POWER resolves any request to this lattice regardless, so publishing an unsnapped
    coordinate would claim a precision the source does not have.
    """
    lat = round(round(latitude / POWER_GRID_LAT_DEG) * POWER_GRID_LAT_DEG, 4)
    lon = round(round(longitude / POWER_GRID_LON_DEG) * POWER_GRID_LON_DEG, 4)
    return GridPoint(lat, lon)


def grid_cells_in_polygons(
    polygons: Sequence[Sequence[NDArray[np.float64]]],
) -> tuple[GridPoint, ...]:
    """Every POWER cell centre that falls inside the given MultiPolygon.

    The lattice is anchored at 0 degrees in both axes, so the same country always yields
    the same cells however the bounding box happens to fall.
    """
    if not polygons:
        return ()
    outer = np.vstack([np.asarray(rings[0], dtype=np.float64) for rings in polygons])
    lons = _lattice(float(outer[:, 0].min()), float(outer[:, 0].max()), POWER_GRID_LON_DEG)
    lats = _lattice(float(outer[:, 1].min()), float(outer[:, 1].max()), POWER_GRID_LAT_DEG)
    if lons.size == 0 or lats.size == 0:
        return ()
    mesh_lon, mesh_lat = np.meshgrid(lons, lats)
    flat_lon = mesh_lon.ravel()
    flat_lat = mesh_lat.ravel()
    inside = points_in_polygons(flat_lon, flat_lat, polygons)
    return tuple(
        GridPoint(round(float(la), 4), round(float(lo), 4))
        for lo, la in zip(flat_lon[inside], flat_lat[inside], strict=True)
    )


#: Refinement ladder for :func:`interior_point`, degrees.  Stops at 0.005 deg (~550 m),
#: which is far finer than anything POWER can resolve and only has to land *somewhere*
#: inside a polygon smaller than one POWER cell.
_INTERIOR_STEPS: Final[tuple[float, ...]] = (0.1, 0.05, 0.02, 0.01, 0.005)


def interior_point(
    polygons: Sequence[Sequence[NDArray[np.float64]]], near: tuple[float, float]
) -> GridPoint:
    """A point the polygon provably contains, as close to ``near`` as a lattice allows.

    Needed because a country can be smaller than a POWER cell: Comoros is 1 678 km2 and a
    0.5 x 0.625 degree cell is roughly 3 500 km2 in the tropics, so **no** cell centre falls
    inside it and :func:`grid_cells_in_polygons` correctly returns nothing.  The answer is
    not to place a coordinate by hand.  It is to search the polygon's own bounding box on a
    progressively finer lattice and take the first interior node, which is still a point
    derived from the fetched geometry and nothing else.

    POWER will resolve such a point to a cell that is mostly ocean.  That is a real property
    of asking a 50 km reanalysis about a small island, and the mapping flags it rather than
    hiding it.
    """
    if not polygons:
        raise ValueError("no polygons given")
    outer = np.vstack([np.asarray(rings[0], dtype=np.float64) for rings in polygons])
    lo_lon, hi_lon = float(outer[:, 0].min()), float(outer[:, 0].max())
    lo_lat, hi_lat = float(outer[:, 1].min()), float(outer[:, 1].max())
    near_lat, near_lon = near
    for step in _INTERIOR_STEPS:
        lons = _lattice(lo_lon, hi_lon, step)
        lats = _lattice(lo_lat, hi_lat, step)
        if lons.size == 0 or lats.size == 0:
            continue
        mesh_lon, mesh_lat = np.meshgrid(lons, lats)
        flat_lon, flat_lat = mesh_lon.ravel(), mesh_lat.ravel()
        inside = points_in_polygons(flat_lon, flat_lat, polygons)
        if not inside.any():
            continue
        kept_lon, kept_lat = flat_lon[inside], flat_lat[inside]
        nearest = int(np.argmin(great_circle_km(kept_lat, kept_lon, near_lat, near_lon)))
        return GridPoint(round(float(kept_lat[nearest]), 4), round(float(kept_lon[nearest]), 4))
    raise ValueError(
        "no interior point found down to "
        f"{_INTERIOR_STEPS[-1]} degrees; this polygon needs a different rule, not a guess"
    )


def _lattice(low: float, high: float, step: float) -> NDArray[np.float64]:
    first = math.floor(low / step) * step
    count = math.floor((high - first) / step) + 1
    return np.asarray([first + i * step for i in range(max(count, 0))], dtype=np.float64)


def farthest_point_sample(
    candidates: Sequence[GridPoint], count: int, *, start_near: tuple[float, float]
) -> tuple[GridPoint, ...]:
    """Pick ``count`` well-spread cells, deterministically.

    Greedy max-min: begin at the candidate nearest ``start_near`` (the polygon's area
    centroid), then repeatedly take the candidate whose distance to the nearest already-
    chosen cell is greatest.  Ties break on the candidate's own order, which is the
    lattice order, so the result does not depend on a seed or on dictionary ordering.

    An unweighted mean over a spatial field wants a low-discrepancy sample; a clustered one
    silently weights whichever corner it clustered in.
    """
    if count <= 0:
        raise ValueError(f"count must be positive, got {count}")
    if not candidates:
        return ()
    lats = np.asarray([p.latitude for p in candidates], dtype=np.float64)
    lons = np.asarray([p.longitude for p in candidates], dtype=np.float64)
    if len(candidates) <= count:
        return tuple(candidates)

    start_lat, start_lon = start_near
    first = int(np.argmin(great_circle_km(lats, lons, start_lat, start_lon)))
    chosen = [first]
    nearest = great_circle_km(lats, lons, lats[first], lons[first])
    while len(chosen) < count:
        nxt = int(np.argmax(nearest))
        chosen.append(nxt)
        nearest = np.minimum(nearest, great_circle_km(lats, lons, lats[nxt], lons[nxt]))
        nearest[nxt] = -1.0
    return tuple(candidates[i] for i in chosen)


# ----------------------------------------------------------------------------------
# Loading the published mapping
# ----------------------------------------------------------------------------------


def _read_file(path: Path | str | None) -> dict[str, Any]:
    resolved = Path(path) if path is not None else DEFAULT_GEOGRAPHY_PATH
    if not resolved.is_file():
        raise GeographyError(
            f"no sampling-geography file at {resolved}. It is built by "
            f"scripts/analysis/build_region_geography.py from {MAP_ADMIN0_LAYER} at "
            f"{MAP_WFS_URL}; it is not written by hand and no coordinate in it comes from "
            f"anywhere but that layer."
        )
    try:
        payload = json.loads(resolved.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise GeographyError(f"sampling-geography file {resolved} is unreadable: {exc}") from exc
    if not isinstance(payload, dict):
        raise GeographyError(f"sampling-geography file {resolved} is not a JSON object")
    fmt = payload.get("format")
    if fmt != GEOGRAPHY_FORMAT:
        raise GeographyError(
            f"sampling-geography file {resolved} declares format {fmt!r}, not "
            f"{GEOGRAPHY_FORMAT!r}; refusing to read a shape this loader does not know"
        )
    return payload


def load_region_geography(path: Path | str | None = None) -> dict[str, RegionGeography]:
    """Load the published mapping, keyed by **both** ISO3 and alpha-2.

    Both because this repository genuinely uses both: ``who_gho.py`` keys on GHO's
    ``SpatialDim``, which is ISO3, and the Layer 3 back-test keys on the WHO Malaria
    Threats Map download, which is alpha-2.  One fetched polygon per country backs both
    entries, so the two keys can never disagree about where a country is.
    """
    payload = _read_file(path)
    regions = payload.get("regions")
    if not isinstance(regions, dict) or not regions:
        raise GeographyError("sampling-geography file carries no regions")

    out: dict[str, RegionGeography] = {}
    for iso3, record in sorted(regions.items()):
        if not isinstance(record, dict):
            raise GeographyError(f"region {iso3!r} is not an object")
        points = tuple(
            GridPoint(float(p["latitude"]), float(p["longitude"])) for p in record.get("points", ())
        )
        if not points:
            # environment.py raises on an empty point list, but it would raise at fetch
            # time with the region already half built.  A region that reaches a consumer
            # with zero points is the silent failure this file exists to prevent, so it
            # is refused at load.
            raise GeographyError(
                f"region {iso3!r} has no sampling points; a region with zero points would "
                f"read as 'this country has no weather', which is never true"
            )
        iso2 = str(record.get("iso2", ""))
        geography = RegionGeography(
            region_code=str(iso3),
            iso3=str(iso3),
            iso2=iso2,
            name=str(record.get("name", "")),
            points=points,
            candidate_cells=int(record.get("candidate_cells", len(points))),
            area_km2=float(record.get("area_km2", 0.0)),
            boundary_source=str(record.get("boundary_source", "")),
            centroid_outside=bool(record.get("centroid_outside", False)),
        )
        out[geography.iso3] = geography
        if iso2:
            if iso2 in out and out[iso2].iso3 != geography.iso3:
                raise GeographyError(
                    f"alpha-2 code {iso2!r} is claimed by both {out[iso2].iso3} and "
                    f"{geography.iso3}; one country's weather would answer for another's"
                )
            out[iso2] = geography
    return out


def load_region_points(path: Path | str | None = None) -> dict[str, tuple[GridPoint, ...]]:
    """The mapping in exactly the shape ``build_environment_table(regions=...)`` wants."""
    return {code: geo.points for code, geo in load_region_geography(path).items()}


def refused_regions(path: Path | str | None = None) -> Mapping[str, str]:
    """Region codes deliberately given no geography, mapped to the stated reason."""
    payload = _read_file(path)
    refused = payload.get("refused", {})
    if not isinstance(refused, dict):
        raise GeographyError(
            "the 'refused' section of the sampling-geography file is not an object"
        )
    return {str(code): str(reason) for code, reason in sorted(refused.items())}


def points_for(region_code: str, path: Path | str | None = None) -> tuple[GridPoint, ...]:
    """Sampling points for one region, raising with the reason where there are none."""
    refused = refused_regions(path)
    if region_code in refused:
        raise NonCountryRegionError(
            f"{region_code!r} has no sampling geography by decision, not by omission: "
            f"{refused[region_code]}"
        )
    geography = load_region_geography(path)
    if region_code not in geography:
        raise UnknownRegionError(
            f"no sampling points for region code {region_code!r}; "
            f"{len(geography)} codes are published and {sorted(refused)} are refused"
        )
    return geography[region_code].points


def provenance(path: Path | str | None = None) -> Mapping[str, Any]:
    """The file's provenance block: the exact requests the coordinates came from."""
    block = _read_file(path).get("provenance")
    if not isinstance(block, dict):
        raise GeographyError("the sampling-geography file carries no provenance block")
    return block


__all__ = [
    "DEFAULT_GEOGRAPHY_PATH",
    "EARTH_RADIUS_KM",
    "GEOGRAPHY_FORMAT",
    "MAP_ADMIN0_LAYER",
    "MAP_WFS_URL",
    "POWER_GRID_LAT_DEG",
    "POWER_GRID_LON_DEG",
    "GeographyError",
    "NonCountryRegionError",
    "RegionGeography",
    "farthest_point_sample",
    "great_circle_km",
    "grid_cells_in_polygons",
    "interior_point",
    "load_region_geography",
    "load_region_points",
    "payload_record",
    "points_for",
    "points_in_polygons",
    "points_in_ring",
    "provenance",
    "refused_regions",
    "ring_area_steradians",
    "ring_centroid",
    "snap_to_power_grid",
]
