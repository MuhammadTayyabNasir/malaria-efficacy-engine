"""Run the Layer 3 back-test against the committed WHO downloads.

Usage: python -I scripts/analysis/run_backtest.py <markers.xlsx> <efficacy.xlsx>
"""

from __future__ import annotations

import logging
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "src"))

from dse.evaluation.backtest import assemble_arms, run_backtest
from dse.ingest.who_threats_map import (
    build_wild_type_fractions,
    read_efficacy_studies,
    read_marker_studies,
)

# The gene standing for each component, taken from the mechanism knowledge base, never
# from intuition: applying one gene to every therapy is how a first pass found failure
# collapsing where resistance was near fixation (docs/BACKTEST_DESIGN.md section 4).
# Each therapy is run on its own, because the SAME gene points opposite ways for the two
# partner drugs: the knowledge base grades lumefantrine against pfmdr1 N86 (the WILD TYPE,
# mutation_kind wild_type_allele_selection) and amodiaquine against N86Y (the mutant).
# Pooling them reads one therapy's risk as the other's safety and cancels the signal.
RUNS = (
    {
        "therapy": "Artemether-lumefantrine",
        "genes": {"artemisinin": "pfk13", "lumefantrine": "pfmdr1"},
        "inverted": ("lumefantrine",),
    },
    {
        "therapy": "Artesunate-amodiaquine",
        "genes": {"artemisinin": "pfk13", "amodiaquine": "pfmdr1"},
        "inverted": (),
    },
)


def main() -> int:
    logging.basicConfig(level=logging.WARNING, format="%(levelname)s %(message)s")
    markers, efficacy_path = sys.argv[1], sys.argv[2]
    studies = read_marker_studies(markers)
    wild_type = build_wild_type_fractions(studies)
    efficacy = read_efficacy_studies(efficacy_path)
    for run in RUNS:
        _report(efficacy, wild_type, run)
    return 0


def _report(efficacy, wild_type, run) -> None:  # type: ignore[no-untyped-def]
    print("=" * 78)
    print(run["therapy"])
    print("=" * 78)
    table = assemble_arms(
        efficacy,
        wild_type,
        component_genes=run["genes"],
        therapies=(run["therapy"],),
        inverted=run["inverted"],
    )
    inverted = ", ".join(run["inverted"]) or "none"
    print(f"arms assembled: {len(table.frame)} over {len(table.regions)} regions")
    print(f"  risk carried by the WILD TYPE for: {inverted}")
    for reason, count in table.dropped.items():
        print(f"  dropped, {reason}: {count}")
    print()

    result = run_backtest(table, folds=5)
    print(result.describe())
    print(f"  Brier: model {result.model_brier:.6f} vs baseline {result.baseline_brier:.6f}")
    print()
    print("per-fold fits (each trained without the regions it was tested on):")
    for fit in result.fits:
        print(f"  {fit.describe()}")
    print()
    print("calibration on held-out countries, patient-weighted:")
    left = f"  {'predicted band':>18}  {'predicted':>9}  {'observed':>9}"
    print(f"{left}  {'gap':>8}  {'arms':>5}  {'patients':>8}")
    for b in result.calibration:
        print(
            f"  {f'[{b.low:.2f}, {b.high:.2f})':>18}  {b.predicted:9.4f}  {b.observed:9.4f}"
            f"  {b.gap:+8.4f}  {b.arms:5d}  {b.patients:8d}"
        )
    print()


if __name__ == "__main__":
    raise SystemExit(main())
