"""Derive the region-code to sampling-point mapping from fetched admin-0 polygons.

Usage:
    python -I scripts/analysis/build_region_geography.py
    python -I scripts/analysis/build_region_geography.py --measure-convergence NG

Every coordinate this writes comes from one WFS request, recorded in the output file's
provenance block together with the SHA-256 of the exact payload it was derived from.  The
script re-issues the request rather than trusting a cached file unless ``--cache`` points at
one, so "the source has not moved" is checked rather than assumed.

The region codes it builds are not written down here either.  They are read from the WHO
downloads by the same assembly the Layer 3 back-test runs, so the mapping covers the
countries the test actually draws arms from and no others.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
import pathlib
import socket
import sys
import time
from collections.abc import Sequence
from datetime import UTC, datetime
from typing import Any

import numpy as np
import requests
import urllib3.util.connection

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "src"))

from dse.decision.assemble import AssemblyError
from dse.evaluation.backtest import assemble_arms, readable_components
from dse.ingest.environment import GridPoint
from dse.ingest.geography import (
    EARTH_RADIUS_KM,
    GEOGRAPHY_FORMAT,
    MAP_ADMIN0_LAYER,
    MAP_WFS_URL,
    POWER_GRID_LAT_DEG,
    POWER_GRID_LON_DEG,
    farthest_point_sample,
    grid_cells_in_polygons,
    interior_point,
    points_in_polygons,
    ring_area_steradians,
    ring_centroid,
)
from dse.ingest.who_threats_map import (
    MEASURED_MUTATION_KIND,
    build_wild_type_fractions,
    read_efficacy_studies,
    read_marker_studies,
)
from dse.mechanism.knowledge_base import load_resistance_markers

logger = logging.getLogger("build_region_geography")

ROOT = pathlib.Path(__file__).resolve().parents[2]
MARKERS = ROOT / "data" / "who" / "MTM_MOLECULAR_MARKER_STUDY_20261226.xlsx"
EFFICACY = ROOT / "data" / "who" / "MTM_THERAPEUTIC_EFFICACY_STUDY_20261226.xlsx"
OUTPUT = ROOT / "data" / "geography" / "region_sampling_points.json"

#: Same therapies and drug lists the back-test runner uses.  Which gene stands for which
#: drug is still Layer 2's answer, resolved rather than written down.
RUNS = (
    ("Artemether-lumefantrine", ("artemether", "lumefantrine")),
    ("Artesunate-amodiaquine", ("artesunate", "amodiaquine")),
)

#: Region codes in who_gho.py's vocabulary that are real but get no geography, and why.
#: Kept here rather than in the module so the *reason* is written once, in the artefact
#: that publishes it.
REFUSED: dict[str, str] = {
    "GLOBAL": (
        "a worldwide mean of rainfall, temperature and humidity is not a covariate of "
        "anything: it averages every climate the model is trying to tell apart, and would "
        "then appear in the same columns as a country figure"
    ),
    "AFR": "WHO region, not a country: see GLOBAL -- a continental mean averages the signal away",
    "AMR": "WHO region, not a country: see GLOBAL -- a continental mean averages the signal away",
    "EMR": "WHO region, not a country: see GLOBAL -- a continental mean averages the signal away",
    "EUR": "WHO region, not a country: see GLOBAL -- a continental mean averages the signal away",
    "SEAR": "WHO region, not a country: see GLOBAL -- a continental mean averages the signal away",
    "WPR": "WHO region, not a country: see GLOBAL -- a continental mean averages the signal away",
}

_USER_AGENT = "dse-malaria/0.1 (academic research; contact via repository)"
WFS_TIMEOUT = 300.0


def power_session() -> requests.Session:
    """A session that will not spend three minutes failing over IPv6 for every point.

    Measured on this machine, 29 December 2026: ``power.larc.nasa.gov`` resolves to eight
    AAAA records before any A record, and ``urllib3`` has no Happy Eyeballs fallback -- it
    tries each IPv6 address in turn and waits for the OS to give up.  One daily point
    request took **169.62 s**; with the address family pinned to IPv4 the same request took
    **1.41 s**, a 120-fold difference.  ``curl`` does the fallback itself, which is why a
    ``curl`` probe of the same URL answers in 1.7 s and hides the problem entirely.

    This lives in a script and not in ``dse.ingest.environment`` on purpose: it is a fact
    about *this network*, not about POWER, and ``build_environment_table`` already accepts
    a caller-supplied ``session`` precisely so an environment workaround does not have to
    be written into the library.  Note also that ``POWER_TIMEOUT`` does not bound this:
    ``requests``' timeout is per socket operation, so a chain of failing connects can run
    far past it.  That is recorded in docs/ENVIRONMENTAL_DATA.md as a finding.
    """
    urllib3.util.connection.allowed_gai_family = lambda: socket.AF_INET
    return requests.Session()


# ----------------------------------------------------------------------------------
# Which regions need coverage.  Measured, not listed.
# ----------------------------------------------------------------------------------


def backtest_region_codes() -> tuple[list[str], dict[str, Any]]:
    """The alpha-2 codes the Layer 3 back-test assembles arms for, with the counts."""
    wild_type = build_wild_type_fractions(read_marker_studies(MARKERS))
    efficacy = read_efficacy_studies(EFFICACY)
    kb = load_resistance_markers()
    detail: dict[str, Any] = {}
    union: set[str] = set()
    for therapy, drugs in RUNS:
        genes: dict[str, str] = {}
        inverted: list[str] = []
        for drug in drugs:
            try:
                one, flipped = readable_components(
                    (drug,), markers=kb, measured_kinds=MEASURED_MUTATION_KIND
                )
            except AssemblyError as error:
                detail.setdefault("refused_components", {})[drug] = str(error)
                continue
            genes.update(one)
            inverted.extend(flipped)
        table = assemble_arms(
            efficacy,
            wild_type,
            component_genes=genes,
            therapies=(therapy,),
            inverted=tuple(inverted),
        )
        detail[therapy] = {
            "arms": len(table.frame),
            "patients": int(table.frame["patients"].sum()),
            "regions": list(table.regions),
        }
        union |= set(table.regions)
    return sorted(union), detail


# ----------------------------------------------------------------------------------
# Fetching the polygons
# ----------------------------------------------------------------------------------


def fetch_admin0(
    codes: Sequence[str], cache: pathlib.Path | None
) -> tuple[dict[str, Any], str, str, str]:
    """GeoJSON for the given alpha-2 codes, with the request URL and the payload digest."""
    quoted = ",".join(f"'{c}'" for c in sorted(codes))
    params = {
        "service": "WFS",
        "version": "2.0.0",
        "request": "GetFeature",
        "typeNames": MAP_ADMIN0_LAYER,
        "outputFormat": "application/json",
        "srsName": "EPSG:4326",
        "CQL_FILTER": f"iso2 IN ({quoted})",
    }
    prepared = requests.Request("GET", MAP_WFS_URL, params=params).prepare()
    url = str(prepared.url)

    if cache is not None and cache.is_file():
        raw = cache.read_bytes()
        logger.info("using cached WFS payload %s (%d bytes)", cache, len(raw))
    else:
        response = requests.get(
            MAP_WFS_URL,
            params=params,
            timeout=WFS_TIMEOUT,
            headers={"Accept": "application/json", "User-Agent": _USER_AGENT},
        )
        logger.info(
            "WFS GetFeature -> HTTP %d, %d bytes", response.status_code, len(response.content)
        )
        response.raise_for_status()
        raw = response.content
        if cache is not None:
            cache.parent.mkdir(parents=True, exist_ok=True)
            cache.write_bytes(raw)
    digest = hashlib.sha256(raw).hexdigest()
    payload = json.loads(raw)
    if not isinstance(payload, dict) or "features" not in payload:
        raise SystemExit("WFS answered with something that is not a FeatureCollection")
    return payload, url, digest, content_digest(payload)


def content_digest(payload: dict[str, Any]) -> str:
    """SHA-256 of the payload with the server's own clock removed, so it is reproducible.

    Measured, not assumed: two GetFeature requests 51 minutes apart on 29 December 2026
    returned byte counts that were identical to the digit (36 968 658) and geometry that
    compared equal feature for feature, yet different SHA-256 digests --
    ``c8089ca0...`` and ``ec5ee5e9...``.  GeoServer stamps
    ``"timeStamp":"2026-12-29T10:04:03.526Z"`` into each response, 24 characters wide, so
    the length never moves and the digest always does.

    That makes a digest of the literal bytes a record of a download rather than a check on
    a source: a reviewer who re-fetches cannot tell "the boundaries changed" from "the
    clock advanced", which is the one question the field exists to answer.  So both are
    published.  ``payload_sha256`` says what arrived; this one is over the response with
    ``timeStamp`` dropped and the keys sorted, and is the one that can be recomputed.
    """
    stable = {k: v for k, v in payload.items() if k != "timeStamp"}
    canonical = json.dumps(stable, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(canonical.encode("utf-8")).hexdigest()


def polygons_of(feature: dict[str, Any]) -> list[list[np.ndarray]]:
    """Rings of one feature as ``(lon, lat)`` arrays, outer ring first per polygon."""
    geometry = feature["geometry"]
    kind = geometry["type"]
    if kind == "MultiPolygon":
        groups = geometry["coordinates"]
    elif kind == "Polygon":
        groups = [geometry["coordinates"]]
    else:
        raise SystemExit(f"unexpected geometry type {kind!r} for {feature['properties']}")
    return [[np.asarray(ring, dtype=np.float64) for ring in poly] for poly in groups]


def _assert_lon_lat(polygons: list[list[np.ndarray]], iso2: str) -> None:
    """Refuse a feature whose coordinates are not plausibly ``(lon, lat)``.

    GeoServer answers some requests in EPSG:4326 axis order -- latitude first -- and the
    same payload read the wrong way round puts every country somewhere else on Earth
    without ever failing a schema.  Latitude cannot exceed 90, so a second column outside
    [-90, 90] is proof of transposition; the check is cheap and the failure it catches is
    total.
    """
    stacked = np.vstack([rings[0] for rings in polygons])
    if float(np.abs(stacked[:, 1]).max()) > 90.0:
        raise SystemExit(
            f"{iso2}: second coordinate reaches {float(np.abs(stacked[:, 1]).max()):.3f}, which "
            f"cannot be a latitude -- the payload is (lat, lon), not (lon, lat)"
        )


def describe_feature(feature: dict[str, Any], points_per_region: int) -> dict[str, Any]:
    """Everything the mapping publishes for one country, derived from its own polygon."""
    props = feature["properties"]
    iso2 = str(props["iso2"])
    polygons = polygons_of(feature)
    _assert_lon_lat(polygons, iso2)

    area_steradians = 0.0
    weighted_lon = weighted_lat = weight = 0.0
    for rings in polygons:
        area_steradians += abs(ring_area_steradians(rings[0]))
        for hole in rings[1:]:
            area_steradians -= abs(ring_area_steradians(hole))
        cx, cy, planar = ring_centroid(rings[0])
        weighted_lon += cx * abs(planar)
        weighted_lat += cy * abs(planar)
        weight += abs(planar)
    centroid_lon = weighted_lon / weight if weight else float("nan")
    centroid_lat = weighted_lat / weight if weight else float("nan")
    centroid_inside = bool(points_in_polygons([centroid_lon], [centroid_lat], polygons)[0])

    candidates = grid_cells_in_polygons(polygons)
    if candidates:
        chosen = farthest_point_sample(
            candidates, points_per_region, start_near=(centroid_lat, centroid_lon)
        )
        sub_cell = False
    else:
        # A country can be smaller than one POWER cell, so no cell centre falls inside it.
        # Comoros (1 678 km2) and Sao Tome and Principe (1 013 km2) are both in scope and
        # both do this.  The honest answer is a point the polygon provably contains, found
        # on a finer lattice -- still derived from the fetched geometry, never placed by
        # hand -- and flagged, because POWER will answer from a cell that is mostly ocean.
        chosen = (interior_point(polygons, near=(centroid_lat, centroid_lon)),)
        sub_cell = True
        logger.warning(
            "%s is smaller than one POWER cell (%.0f km2): sampled at one interior point, "
            "which POWER will resolve to a cell that is mostly sea",
            iso2,
            area_steradians * EARTH_RADIUS_KM**2,
        )
    # Belt and braces: every published point is re-checked against the polygon it claims.
    verified = points_in_polygons(
        [p.longitude for p in chosen], [p.latitude for p in chosen], polygons
    )
    if not bool(verified.all()):
        raise SystemExit(f"{iso2}: a chosen sampling point is not inside the polygon")

    return {
        "iso2": iso2,
        "name": str(props.get("name_0", "")),
        "boundary_source": str(props.get("source", "")),
        "boundary_gid": int(props.get("gid", -1)),
        "area_km2": round(area_steradians * EARTH_RADIUS_KM**2, 1),
        "candidate_cells": len(candidates),
        "smaller_than_one_power_cell": sub_cell,
        "centroid_outside": not centroid_inside,
        "centroid_lon_lat": [round(centroid_lon, 4), round(centroid_lat, 4)],
        "points": [{"latitude": p.latitude, "longitude": p.longitude} for p in sorted(chosen)],
    }


# ----------------------------------------------------------------------------------
# The verification artefact
# ----------------------------------------------------------------------------------

#: Simplification tolerances to try, coarsest first.  The coarsest one that still contains
#: every one of a country's own sampling points is the one published *for that country*.
#:
#: Chosen adaptively rather than fixed because a fixed 0.01 deg (~1.1 km) was **measured**
#: to push one sampling point each in Comoros, the Philippines, Sudan, Sierra Leone and
#: Yemen outside its own country -- those points sit near a border, and simplifying the
#: border moved it past them.  A verification file that disagrees with the mapping it
#: verifies is worse than no verification file, so the build refuses to publish one.
BOUNDARY_TOLERANCES_DEG: tuple[float, ...] = (0.01, 0.005, 0.002, 0.001, 0.0005, 0.0002)


def simplify_ring(ring: np.ndarray, tolerance: float) -> np.ndarray:
    """Ramer-Douglas-Peucker, iterative so a 9 732-vertex coastline cannot blow the stack."""
    points = np.asarray(ring, dtype=np.float64)
    if len(points) < 3:
        return points
    keep = np.zeros(len(points), dtype=bool)
    keep[0] = keep[-1] = True
    stack = [(0, len(points) - 1)]
    while stack:
        start, end = stack.pop()
        if end <= start + 1:
            continue
        segment = points[end] - points[start]
        length = float(np.hypot(segment[0], segment[1]))
        offsets = points[start + 1 : end] - points[start]
        if length == 0.0:
            distance = np.hypot(offsets[:, 0], offsets[:, 1])
        else:
            distance = np.abs(segment[0] * offsets[:, 1] - segment[1] * offsets[:, 0]) / length
        worst = int(np.argmax(distance))
        if float(distance[worst]) > tolerance:
            keep[start + 1 + worst] = True
            stack.append((start, start + 1 + worst))
            stack.append((start + 1 + worst, end))
    return points[keep]


def _decimate(feature: dict[str, Any], tolerance: float) -> list[list[list[list[float]]]]:
    polygons: list[list[list[list[float]]]] = []
    for rings in polygons_of(feature):
        kept: list[list[list[float]]] = []
        for ring in rings:
            thinned = simplify_ring(ring, tolerance)
            # A ring reduced below four vertices encloses no area, so keeping it would add
            # a degenerate shape that answers "outside" to everything inside it.
            if len(thinned) >= 4:
                kept.append([[round(float(x), 6), round(float(y), 6)] for x, y in thinned])
        if kept:
            polygons.append(kept)
    return polygons


def simplified_boundaries(
    features: dict[str, Any], regions: dict[str, Any]
) -> tuple[dict[str, Any], dict[str, float], int]:
    """Decimated rings per ISO3, for the offline containment test.

    This file is **verification only**.  No sampling point is ever derived from it: the
    mapping comes from the full-resolution payload, and this exists so a test on a machine
    with no network can still answer "is this point inside the country it names?".

    Each country gets the coarsest tolerance from :data:`BOUNDARY_TOLERANCES_DEG` that
    still contains every one of its own published points, so the file cannot disagree with
    the mapping it exists to check.  The tolerance actually used is published per country,
    because a reader is entitled to know that Comoros needed ten times the detail Chad did.
    """
    out: dict[str, list[list[list[list[float]]]]] = {}
    used: dict[str, float] = {}
    vertices = 0
    for iso3, record in regions.items():
        feature = features[record["iso2"]]
        lons = [p["longitude"] for p in record["points"]]
        lats = [p["latitude"] for p in record["points"]]
        for tolerance in BOUNDARY_TOLERANCES_DEG:
            polygons = _decimate(feature, tolerance)
            arrays = [[np.asarray(r, dtype=np.float64) for r in poly] for poly in polygons]
            if bool(points_in_polygons(lons, lats, arrays).all()):
                out[iso3] = polygons
                used[iso3] = tolerance
                vertices += sum(len(ring) for poly in polygons for ring in poly)
                break
        else:
            raise SystemExit(
                f"{iso3}: even at {BOUNDARY_TOLERANCES_DEG[-1]} deg the simplified boundary "
                f"does not contain its own sampling points. Publishing a verification file "
                f"that disagrees with the mapping would be a false green."
            )
    return out, used, vertices


# ----------------------------------------------------------------------------------
# Convergence measurement: how many points is enough
# ----------------------------------------------------------------------------------


def measure_convergence(
    feature: dict[str, Any], year: int, cache_dir: pathlib.Path, counts: Sequence[int]
) -> None:
    """Fetch POWER for every in-country cell, then score k-point means against the whole.

    This is the measurement that sets ``--points-per-region``.  It is expensive on purpose
    and is not part of building the mapping: it runs once, its numbers go in
    ``docs/ENVIRONMENTAL_DATA.md``, and the mapping is built from the answer.
    """
    from dse.ingest.environment import MEASUREMENT_COLUMNS, fetch_point_daily, monthly_from_daily

    polygons = polygons_of(feature)
    candidates = grid_cells_in_polygons(polygons)
    iso2 = feature["properties"]["iso2"]
    print(f"{iso2}: {len(candidates)} in-country POWER cells; fetching {year}", flush=True)

    session = power_session()
    started = time.time()
    monthly: dict[GridPoint, Any] = {}
    for index, point in enumerate(candidates, start=1):
        daily = fetch_point_daily(point, year, year, cache_dir=cache_dir, session=session)
        monthly[point] = monthly_from_daily(daily).set_index(["year", "month"])
        if index % 10 == 0 or index == len(candidates):
            print(f"  {index}/{len(candidates)}  {time.time() - started:.0f}s", flush=True)

    def mean_over(points: Sequence[GridPoint]) -> Any:
        frames = [monthly[p][list(MEASUREMENT_COLUMNS)] for p in points]
        total = frames[0].copy()
        for frame in frames[1:]:
            total = total.add(frame, fill_value=0.0)
        return total / len(frames)

    truth = mean_over(candidates)
    cx, cy, _ = ring_centroid(polygons[0][0])
    spread = truth.max() - truth.min()
    print()
    print(f"  reference: mean over all {len(candidates)} cells")
    print(
        f"  between-month spread of the reference: "
        f"{', '.join(f'{c}={spread[c]:.3g}' for c in MEASUREMENT_COLUMNS)}"
    )
    print()
    header = f"  {'k':>4}  " + "  ".join(f"{c[:14]:>14}" for c in MEASUREMENT_COLUMNS)
    print(header)
    for k in counts:
        if k > len(candidates):
            continue
        picked = farthest_point_sample(candidates, k, start_near=(cy, cx))
        error = (mean_over(picked) - truth).abs().mean()
        relative = (error / spread.replace(0.0, float("nan"))) * 100.0
        print(f"  {k:>4}  " + "  ".join(f"{relative[c]:13.2f}%" for c in MEASUREMENT_COLUMNS))
    print()
    print("  figures are the mean absolute error of the k-point country-month mean against")
    print("  the all-cell mean, as a percentage of the reference's own between-month spread.")


# ----------------------------------------------------------------------------------


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    # 8, not a round number picked for looks: --measure-convergence put the k=8 error at
    # 0.86 degC for Nigeria and 0.45 degC for the DRC against within-country spreads of
    # 1.20 and 1.62, and at k=16 the error halves while that spread does not move.  The
    # committed mapping was built at 8; a default that disagreed with it would rebuild a
    # weaker file in silence.
    parser.add_argument("--points-per-region", type=int, default=8)
    parser.add_argument("--output", type=pathlib.Path, default=OUTPUT)
    parser.add_argument(
        "--cache", type=pathlib.Path, default=None, help="reuse/write the raw WFS payload here"
    )
    parser.add_argument("--measure-convergence", metavar="ISO2", default=None)
    parser.add_argument("--year", type=int, default=2020)
    parser.add_argument(
        "--power-cache", type=pathlib.Path, default=ROOT / "data" / "external" / "power"
    )
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")

    codes, detail = backtest_region_codes()
    print(f"regions the back-test needs: {len(codes)}")
    for therapy, info in detail.items():
        if isinstance(info, dict) and "arms" in info:
            print(
                f"  {therapy}: {info['arms']} arms, {info['patients']} patients, "
                f"{len(info['regions'])} regions"
            )
    print(f"  union: {' '.join(codes)}")

    payload, url, digest, stable_digest = fetch_admin0(codes, args.cache)
    features = {str(f["properties"]["iso2"]): f for f in payload["features"]}
    missing = [c for c in codes if c not in features]
    if missing:
        raise SystemExit(f"the WFS layer has no admin-0 polygon for {missing}")

    if args.measure_convergence:
        measure_convergence(
            features[args.measure_convergence],
            args.year,
            args.power_cache,
            counts=(1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 24, 32),
        )
        return 0

    regions: dict[str, Any] = {}
    for code in codes:
        described = describe_feature(features[code], args.points_per_region)
        iso3 = str(features[code]["properties"]["iso"])
        regions[iso3] = described

    out = {
        "format": GEOGRAPHY_FORMAT,
        "provenance": {
            "built_utc": datetime.now(tz=UTC).isoformat(timespec="seconds"),
            "source": "Malaria Atlas Project GeoServer, open WFS, no account and no terms accepted",
            "layer": MAP_ADMIN0_LAYER,
            "request_url": url,
            "payload_sha256": digest,
            "payload_sha256_note": (
                "SHA-256 of the literal response. GeoServer stamps its own clock into every "
                "answer, so this records a download and cannot be reproduced; use "
                "content_sha256 to check whether the boundaries themselves moved."
            ),
            "content_sha256": stable_digest,
            "content_sha256_recipe": (
                "sha256 of json.dumps({k: v for k, v in response.items() if k != 'timeStamp'}, "
                'sort_keys=True, separators=(",", ":")).encode("utf-8")'
            ),
            "payload_bytes": len(json.dumps(payload)),
            "feature_count": len(payload["features"]),
            "derivation": (
                "Sample points are the centres of POWER grid cells "
                f"({POWER_GRID_LAT_DEG} deg lat x {POWER_GRID_LON_DEG} deg lon, lattice anchored "
                "at 0) whose centre falls inside the country's own admin-0 polygon, selected by "
                "deterministic farthest-point sampling started from the polygon's area centroid. "
                "No coordinate in this file was written by hand or from memory; every one is a "
                "lattice node the fetched polygon contains."
            ),
            "points_per_region": args.points_per_region,
            "region_codes_from": (
                "the Layer 3 back-test's own assembly over data/who/, not a written list"
            ),
            "backtest_detail": detail,
            "licence": (
                "MAP's GeoServer publishes no licence text on the capabilities document; the "
                "per-country 'boundary_source' field names the authority each boundary came "
                "from and is carried through per region"
            ),
        },
        "regions": regions,
        "refused": REFUSED,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    boundaries, tolerances, vertices = simplified_boundaries(features, regions)
    boundary_path = args.output.with_name("region_boundaries_simplified.json")
    boundary_path.write_text(
        json.dumps(
            {
                "format": "dse-region-boundaries-simplified/1",
                "purpose": (
                    "Verification only. No sampling point is derived from this file; it exists so "
                    "an offline test can answer 'is this published point inside the country it "
                    "names?'. The mapping itself comes from the full-resolution WFS payload."
                ),
                "tolerance_degrees_by_region": tolerances,
                "tolerance_degrees_tried": list(BOUNDARY_TOLERANCES_DEG),
                "simplification": "Ramer-Douglas-Peucker on each ring, planar in degrees",
                "source_layer": MAP_ADMIN0_LAYER,
                "source_request_url": url,
                "source_payload_sha256": digest,
                "source_content_sha256": stable_digest,
                "vertices": vertices,
                "boundaries": boundaries,
            },
            separators=(",", ":"),
            sort_keys=True,
        )
        + "\n",
        encoding="utf-8",
    )
    print()
    coarsest = max(tolerances.values())
    finest = min(tolerances.values())
    needed_detail = sorted(c for c, t in tolerances.items() if t < coarsest)
    print(
        f"wrote {boundary_path} -- {vertices} vertices, tolerance {finest} to {coarsest} deg; "
        f"finer than {coarsest} needed for {needed_detail}"
    )
    print(f"wrote {args.output} -- {len(regions)} regions, {len(REFUSED)} refused")
    outside = [c for c, r in regions.items() if r["centroid_outside"]]
    print(
        f"area centroid falls OUTSIDE its own country for {len(outside)} of {len(regions)}: "
        f"{sorted(outside)}"
    )
    thin = {
        c: r["candidate_cells"]
        for c, r in regions.items()
        if r["candidate_cells"] < args.points_per_region
    }
    print(f"countries with fewer in-country cells than --points-per-region: {thin}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
