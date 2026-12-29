"""Run the environmental ingester end to end against the published sampling geography.

Usage:
    python -I scripts/analysis/run_environment_ingest.py --start 2019 --end 2020
    python -I scripts/analysis/run_environment_ingest.py --start 2026 --end 2026 --regions NGA UGA

This is the proof that the mapping is usable, not merely well formed.  It reports how many
region-months came back, how many are flagged incomplete or missing, and whether POWER's
``-999.0`` fill value appeared -- the trap ``docs/ENVIRONMENTAL_DATA.md`` records, which
arrives inside an HTTP 200 and would otherwise publish about -400 degrees.

It builds the table through ``build_environment_table`` with no shortcuts: the same schema,
the same aggregation, the same cache.  The only thing supplied from outside is a session
with its address family pinned, for the reason ``build_region_geography.power_session``
explains.
"""

from __future__ import annotations

import argparse
import logging
import pathlib
import sys
import time
from collections import Counter

import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "src"))
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))

from build_region_geography import power_session

from dse.ingest.environment import (
    MEASUREMENT_COLUMNS,
    POWER_FILL_VALUE,
    ValueStatus,
    build_environment_table,
    to_annual,
)
from dse.ingest.geography import (
    load_region_geography,
    load_region_points,
    refused_regions,
)

ROOT = pathlib.Path(__file__).resolve().parents[2]
POWER_CACHE = ROOT / "data" / "external" / "power"


def main() -> int:  # noqa: PLR0915 -- a report is a sequence of prints, not branching
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--start", type=int, required=True)
    parser.add_argument("--end", type=int, required=True)
    parser.add_argument("--regions", nargs="*", default=None, help="ISO3 codes; default all")
    parser.add_argument("--cache", type=pathlib.Path, default=POWER_CACHE)
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")

    geography = load_region_geography()
    points = load_region_points()
    # Only the ISO3 half: the file publishes every country under both its ISO3 and its
    # alpha-2 code, and building both would fetch every point twice and then present the
    # same country as two regions.
    iso3_only = {code: pts for code, pts in points.items() if len(code) == 3}
    wanted = list(args.regions) if args.regions else sorted(iso3_only)

    print(f"regions published: {len(iso3_only)}   refused: {sorted(refused_regions())}")
    print(f"sampling points over the regions requested: {sum(len(iso3_only[c]) for c in wanted)}")
    print(f"years {args.start}-{args.end}")
    print()

    started = time.time()
    frame = build_environment_table(
        regions=iso3_only,
        region_codes=wanted,
        start_year=args.start,
        end_year=args.end,
        cache_dir=args.cache,
        session=power_session(),
    )
    elapsed = time.time() - started

    status = Counter(frame["value_status"])
    full = frame["days_observed"] == frame["days_in_month"]
    partial = (frame["days_observed"] > 0) & ~full
    print()
    print(
        f"region-months returned: {len(frame)} over {frame['region_code'].nunique()} regions "
        f"in {elapsed:.0f}s"
    )
    for name, count in sorted(status.items()):
        print(f"  value_status {name:>10}: {count}")
    print(f"  complete months (days_observed == days_in_month): {int(full.sum())}")
    print(f"  partial months (some days missing, still averaged): {int(partial.sum())}")
    no_day = int((frame["days_observed"] == 0).sum())
    print(f"  months with no usable day (measurements null): {no_day}")
    print()

    # The thing that must be true: no measurement anywhere is a fill value, and no month
    # flagged missing carries a number.
    fills = int((frame[list(MEASUREMENT_COLUMNS)] == POWER_FILL_VALUE).to_numpy().sum())
    missing_rows = frame["value_status"] == ValueStatus.MISSING.value
    blanked = frame.loc[missing_rows, list(MEASUREMENT_COLUMNS)]
    print(f"  measurements equal to POWER's fill value {POWER_FILL_VALUE}: {fills}")
    leaked = int(blanked.notna().to_numpy().sum())
    print(f"  months flagged missing that still carry a number: {leaked}")
    print()

    print("  per-variable range over every region-month returned:")
    for column in MEASUREMENT_COLUMNS:
        series = frame[column]
        print(
            f"    {column:>22}: {series.min():9.3f} .. {series.max():9.3f}   "
            f"null {int(series.isna().sum())}"
        )
    print()

    sources = sorted(frame["source"].unique())
    print(f"  archives POWER answered from: {sources}")
    print()

    thin = frame.groupby("region_code")["grid_points"].min().sort_values()
    print("  thinnest sampling, by region (grid_points on the month with fewest):")
    for code, count in thin.head(6).items():
        geo = geography[str(code)]
        print(
            f"    {code} {geo.name[:26]:26} {int(count)} points of "
            f"{geo.candidate_cells} in-country cells"
        )
    print()

    annual = to_annual(frame)
    print(
        f"  to_annual collapses to {len(annual)} region-years; "
        f"months_observed min {int(annual['months_observed'].min())}, "
        f"max {int(annual['months_observed'].max())}"
    )

    out = ROOT / "data" / "interim" / f"environment_{args.start}_{args.end}.parquet"
    out.parent.mkdir(parents=True, exist_ok=True)
    frame.to_parquet(out, index=False)
    print()
    print(f"  wrote {out} ({out.stat().st_size} bytes)")
    with pd.option_context("display.width", 200, "display.max_columns", 20):
        print()
        print(frame.head(3).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
