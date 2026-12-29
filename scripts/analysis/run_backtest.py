"""Run the Layer 3 back-test against the committed WHO downloads.

Usage: python -I scripts/analysis/run_backtest.py <markers.xlsx> <efficacy.xlsx>

The components are **not** written down here.  They are resolved from the mechanism
knowledge base by :func:`dse.evaluation.backtest.readable_components`, against the kinds of
change the download actually measures, because a hand-written mapping is what let ``pfmdr1``
copy number -- which the knowledge base grades for mefloquine -- stand for lumefantrine in
PR #8.  Each therapy's components are listed as *drugs*, and whichever of them the
knowledge base refuses is reported as refused rather than worked around.
"""

from __future__ import annotations

import logging
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "src"))

from dse.decision.assemble import AssemblyError
from dse.evaluation.backtest import (
    DEFAULT_LOOK_BACK_YEARS,
    assemble_arms,
    readable_components,
    run_backtest,
)
from dse.ingest.who_threats_map import (
    MEASURED_MUTATION_KIND,
    build_wild_type_fractions,
    read_efficacy_studies,
    read_marker_studies,
)
from dse.mechanism.knowledge_base import load_resistance_markers

#: Therapy as the efficacy download spells it, and the drugs it is made of as the knowledge
#: base spells them.  Nothing here says which gene stands for which drug: that is Layer 2's
#: answer and asking it here is the whole point.
RUNS = (
    ("Artemether-lumefantrine", ("artemether", "lumefantrine")),
    ("Artesunate-amodiaquine", ("artesunate", "amodiaquine")),
)

#: Extra splits, to show whether the answer turns over between arbitrary fold assignments.
#: One split reported to five decimal places is a number; eight is a result.
SEEDS = (0, 1, 2, 7, 13, 42, 99, 2026)

#: Look-backs reported beside the default so the bound can be seen rather than trusted.
#: ``None`` is unbounded in practice -- the download's oldest usable ``pfk13`` survey is
#: 1993, so a 40-year look-back admits every one of them.
LOOK_BACKS = (3, DEFAULT_LOOK_BACK_YEARS, 40)


def main() -> int:
    logging.basicConfig(level=logging.WARNING, format="%(levelname)s %(message)s")
    markers_path, efficacy_path = sys.argv[1], sys.argv[2]
    studies = read_marker_studies(markers_path)
    wild_type = build_wild_type_fractions(studies)
    efficacy = read_efficacy_studies(efficacy_path)
    kb = load_resistance_markers()
    for therapy, drugs in RUNS:
        _report(efficacy, wild_type, kb, therapy, drugs)
    return 0


def _resolve(kb, therapy: str, drugs: tuple[str, ...]):  # type: ignore[no-untyped-def]
    """Every component the knowledge base can read, with the refusals named."""
    genes: dict[str, str] = {}
    inverted: list[str] = []
    for drug in drugs:
        try:
            one, flipped = readable_components(
                (drug,), markers=kb, measured_kinds=MEASURED_MUTATION_KIND
            )
        except AssemblyError as error:
            print(f"  component REFUSED, {drug}: {error}")
            continue
        genes.update(one)
        inverted.extend(flipped)
    if not genes:
        print(f"  no component of {therapy} can be read; nothing to back-test\n")
    return genes, tuple(inverted)


def _report(efficacy, wild_type, kb, therapy, drugs) -> None:  # type: ignore[no-untyped-def]
    print("=" * 78)
    print(therapy)
    print("=" * 78)
    genes, inverted = _resolve(kb, therapy, drugs)
    if not genes:
        return
    print(f"  components read: {', '.join(f'{d} -> {g}' for d, g in sorted(genes.items()))}")
    print(f"  risk carried by the WILD TYPE for: {', '.join(inverted) or 'none'}")
    print()

    def build(window: str, look_back: int = DEFAULT_LOOK_BACK_YEARS):  # type: ignore[no-untyped-def]
        return assemble_arms(
            efficacy,
            wild_type,
            component_genes=genes,
            therapies=(therapy,),
            inverted=inverted,
            window=window,  # type: ignore[arg-type]
            look_back=look_back,
        )

    # The look-back sensitivity first, because the bound is a choice and the reader is
    # entitled to see what it cost before reading any score produced under it.
    print("prospective join by look-back (arms / patients / regions):")
    for years in LOOK_BACKS:
        probe = build("prospective", years)
        print(
            f"  {years:2d} years: {len(probe.frame):4d} arms, "
            f"{int(probe.frame['patients'].sum()):6d} patients, {len(probe.regions):3d} regions"
        )
    print()

    for window in ("contemporaneous", "prospective"):
        table = build(window)
        print("-" * 78)
        print(table.describe_window())
        print(
            f"arms assembled: {len(table.frame)} over {len(table.regions)} regions, "
            f"{int(table.frame['patients'].sum())} patients"
        )
        for reason, count in table.dropped.items():
            print(f"  dropped, {reason}: {count}")
        print()
        _score(table)


def _score(table) -> None:  # type: ignore[no-untyped-def]
    result = run_backtest(table, folds=5)
    print(result.describe())
    print(f"  Brier: model {result.model_brier:.6f} vs baseline {result.baseline_brier:.6f}")
    print(f"  model better in {result.difference.model_better:.1%} of country resamples")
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
    print("the same test under other fold assignments (model minus baseline log score):")
    wins = 0
    for seed in SEEDS:
        other = run_backtest(table, folds=5, seed=seed, resamples=1)
        wins += other.difference.difference > 0
        print(f"  seed {seed:5d}: {other.difference.difference:+.5f}")
    print(f"  the model came out ahead under {wins} of {len(SEEDS)} fold assignments")
    print()


if __name__ == "__main__":
    raise SystemExit(main())
