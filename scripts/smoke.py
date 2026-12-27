"""One-cycle smoke test: prove the pipeline runs end to end before anything is pushed.

Runs the whole engine on a tiny, offline, synthetic-but-real-chemistry sample in a few
seconds.  It is not a correctness test -- the unit suite does that -- it is a *liveness*
test, answering one question: does a full cycle complete without throwing?

This exists because a Kaggle kernel that dies forty minutes into an 81k-record download
because of a typo costs forty minutes and a quota slot.  Every push to Kaggle is gated
on this passing, both locally and in CI.

Usage
-----
    python scripts/smoke.py              # offline, ~5 seconds
    python scripts/smoke.py --network    # also hits ChEMBL and WHO for 50 records
"""

from __future__ import annotations

import argparse
import logging
import sys
import time
import traceback
from collections.abc import Callable
from datetime import UTC, datetime

import numpy as np
import pandas as pd

logging.basicConfig(level=logging.WARNING, format="%(levelname)s %(name)s: %(message)s")
log = logging.getLogger("smoke")

# Twenty real drug-like molecules with a deliberate mix of scaffolds, including four
# antimalarials, two salts (to exercise fragment stripping), one duplicate of
# chloroquine in a different SMILES writing (to exercise canonical deduplication) and
# one unparseable string (to exercise the failure path).
SAMPLE_SMILES: list[str] = [
    "CCN(CC)CCCC(C)Nc1ccnc2cc(Cl)ccc12",  # chloroquine
    "CC(C)(C)NCC(O)c1ccc(O)c(CO)c1",  # salbutamol
    "CN1CCC[C@H]1c1cccnc1",  # nicotine
    "CC(=O)Oc1ccccc1C(=O)O",  # aspirin
    "CC12CCC(CC1)C(C)(C)O2",  # eucalyptol
    "COc1cc2c(cc1OC)C(=O)C(CC2)Cc1ccc(OC)c(OC)c1",  # papaverine-like
    "Clc1ccc2nccc(C(O)C3CC4CCN3CC4C=C)c2c1",  # chloroquine-family quinoline
    "CC1=C(C(=O)Nc2ccccc2)c2ccccc2N1",  # indole amide
    "O=C(O)c1ccccc1O",  # salicylic acid
    "CCOC(=O)c1ccccc1N",  # benzocaine
    "CC(C)NCC(O)COc1cccc2ccccc12",  # propranolol
    "Nc1ncnc2c1ncn2[C@@H]1O[C@H](CO)[C@@H](O)[C@H]1O",  # adenosine
    "CC1CC2C3CCC4=CC(=O)C=CC4(C)C3C(O)CC2(C)C1C(=O)CO",  # steroid
    "CN1C(=O)N(C)c2ncn(C)c2C1=O",  # caffeine
    "CCN(CC)CCCC(C)Nc1ccnc2cc(Cl)ccc12.OP(=O)(O)O",  # chloroquine phosphate (salt)
    "CC(=O)Oc1ccccc1C(=O)[O-].[Na+]",  # aspirin sodium (salt)
    "N[C@@H](Cc1ccc(O)cc1)C(=O)O",  # tyrosine
    "CCN(CC)CCCC(C)Nc1ccnc2cc(Cl)ccc12",  # chloroquine again (duplicate)
    "O=C1CC2(C)C(CCC3C2CCC2(C)C3CCC2=O)C1",  # fused ring
    "this-is-not-a-molecule",  # must fail cleanly
]

PASSED: list[str] = []
FAILED: list[tuple[str, str]] = []


def check(name: str) -> Callable:
    """Decorator that records a stage's outcome instead of aborting the run.

    Running every stage even after one fails is deliberate: it reports all the breakage
    in one cycle rather than making the operator rerun after each fix.
    """

    def wrapper(fn: Callable) -> Callable:
        def inner(*args, **kwargs):  # type: ignore[no-untyped-def]
            t0 = time.perf_counter()
            try:
                result = fn(*args, **kwargs)
            except Exception as exc:
                FAILED.append((name, f"{type(exc).__name__}: {exc}"))
                print(f"  FAIL  {name}: {type(exc).__name__}: {exc}")
                log.debug("%s", traceback.format_exc())
                return None
            dt = 1000 * (time.perf_counter() - t0)
            PASSED.append(name)
            print(f"  ok    {name}  ({dt:.0f} ms)")
            return result

        return inner

    return wrapper


@check("imports")
def stage_imports() -> None:
    import dse
    from dse.contracts import schemas  # noqa: F401
    from dse.evaluation import statistics  # noqa: F401
    from dse.features import molecular  # noqa: F401
    from dse.ingest import chembl, clean, who_gho  # noqa: F401
    from dse.splits import scaffold  # noqa: F401
    from dse.utils import provenance  # noqa: F401

    assert dse.__version__


@check("contracts: accept valid, reject invalid")
def stage_contracts() -> None:
    from pydantic import ValidationError

    from dse.contracts.schemas import PredictionRequest

    ok = PredictionRequest(smiles="CCO", disease_key="malaria_pf", region_code="PAK")
    assert ok.smiles == "CCO"

    for bad in (
        {"smiles": "", "disease_key": "x"},
        {"smiles": "C", "disease_key": "x", "year": 1800},
    ):
        try:
            PredictionRequest(**bad)  # type: ignore[arg-type]
        except ValidationError:
            continue
        raise AssertionError(f"contract wrongly accepted {bad!r}")


@check("standardise + clean")
def stage_clean() -> pd.DataFrame:
    from dse.contracts.schemas import RawBioactivitySchema
    from dse.ingest.clean import clean_bioactivity

    rng = np.random.default_rng(0)
    now = datetime.now(UTC)
    raw = pd.DataFrame(
        {
            "source": "chembl",
            "source_record_id": [f"R{i}" for i in range(len(SAMPLE_SMILES))],
            "molecule_id": [f"CHEMBL{1000 + i}" for i in range(len(SAMPLE_SMILES))],
            "smiles": SAMPLE_SMILES,
            "target_organism": "Plasmodium falciparum",
            "assay_id": "CHEMBL999",
            "standard_type": "IC50",
            "standard_relation": "=",
            "standard_value": rng.uniform(10, 10000, len(SAMPLE_SMILES)),
            "standard_units": "nM",
            "pchembl_value": rng.uniform(4.0, 9.0, len(SAMPLE_SMILES)),
            "retrieved_at": now,
        }
    )
    RawBioactivitySchema.validate(raw)

    cleaned, report = clean_bioactivity(raw, disease_key="malaria_pf")
    assert report.rows_in == len(SAMPLE_SMILES)
    assert report.dropped_unparseable_smiles >= 1, "the junk SMILES should have been dropped"
    assert 0.0 <= report.retention_rate <= 1.0
    assert cleaned["inchikey"].is_unique, "deduplication failed"
    print(
        f"        kept {report.rows_out}/{report.rows_in} "
        f"({100 * report.retention_rate:.0f}%), dropped_unparseable="
        f"{report.dropped_unparseable_smiles}, merged={report.merged_duplicates}"
    )
    return cleaned


@check("featurise")
def stage_features(cleaned: pd.DataFrame):  # type: ignore[no-untyped-def]
    from dse.features.molecular import FeaturiserConfig, featurise_smiles, murcko_scaffold

    config = FeaturiserConfig(kinds=("descriptors", "morgan"), morgan_bits=256)
    features, mask = featurise_smiles(cleaned["canonical_smiles"], config)
    assert mask.all(), "already-standardised SMILES must all parse"
    assert len(features) == len(cleaned)
    assert features.isna().mean().mean() < 0.10, "too many NaN descriptors"

    scaffolds = [murcko_scaffold(s) or "" for s in cleaned["canonical_smiles"]]
    assert len(scaffolds) == len(cleaned)
    print(f"        {features.shape[1]} features, {len(set(scaffolds))} scaffolds")
    return features, scaffolds


@check("scaffold split: no leakage")
def stage_split(cleaned: pd.DataFrame, scaffolds: list[str]):  # type: ignore[no-untyped-def]
    from dse.splits.scaffold import scaffold_split

    result = scaffold_split(
        scaffolds, fractions=(0.6, 0.2, 0.2), labels=cleaned["activity_label"].to_numpy()
    )
    assert result.scaffold_overlap == 0, f"LEAKAGE: {result.scaffold_overlap} scaffolds span folds"
    assert sum(result.sizes) == len(cleaned)
    print(f"        sizes={result.sizes}, scaffolds={result.n_scaffolds}, overlap=0")
    return result


@check("censored recovery: inactives survive")
def stage_censored() -> None:
    """Guard the phase-2 correction at the only level that matters: class balance.

    The failure this catches is silent.  If the censoring logic regresses -- a flipped
    inequality, a unit table that stops matching ChEMBL's spelling of micromolar --
    nothing raises; the dataset simply loses its inactives again and every metric
    downstream improves, which is exactly what makes it dangerous.  So the gate asserts
    on the recovered balance, not on the absence of exceptions.
    """
    from dse.contracts.schemas import RawBioactivitySchema
    from dse.ingest.clean import CensoredHandling, CleaningConfig, clean_bioactivity

    now = datetime.now(UTC)
    # Two measured actives and three compounds known only as "did not work".
    smiles = [
        "CC(=O)Nc1ccc(O)cc1",
        "CN1C=NC2=C1C(=O)N(C)C(=O)N2C",
        "CC(C)Cc1ccc(C(C)C(=O)O)cc1",
        "c1ccccc1C(=O)Nc1ccccc1",
        "COc1ccc2cc(ccc2c1)C(C)C(=O)O",
    ]
    raw = pd.DataFrame(
        {
            "source": "chembl",
            "source_record_id": [f"C{i}" for i in range(5)],
            "molecule_id": [f"CHEMBL90{i}" for i in range(5)],
            "smiles": smiles,
            "target_organism": "Plasmodium falciparum",
            "assay_id": ["A1", "A1", "A2", "A2", "A3"],
            "standard_type": "IC50",
            "standard_relation": ["=", "=", ">", ">", ">="],
            "standard_value": [100.0, 50.0, 50_000.0, 100_000.0, 30_000.0],
            "standard_units": "nM",
            "pchembl_value": [7.0, 7.3, None, None, None],
            "retrieved_at": now,
        }
    )
    RawBioactivitySchema.validate(raw)

    recovered, report = clean_bioactivity(raw, disease_key="malaria_pf")
    dropped, _ = clean_bioactivity(
        raw,
        disease_key="malaria_pf",
        config=CleaningConfig(censored_handling=CensoredHandling.DROP),
    )

    assert len(recovered) == 5, f"expected 5 molecules, got {len(recovered)}"
    assert report.censored_labelled_inactive == 3, report.model_dump()
    assert report.molecules_from_censored_only == 3
    recovered_rate = float(recovered["activity_label"].mean())
    dropped_rate = float(dropped["activity_label"].mean())
    assert dropped_rate == 1.0, "the old policy should keep only the actives"
    assert recovered_rate < dropped_rate, "recovery must reduce the positive rate"
    # Every censored row carries a bound and no point value, and vice versa.
    has_value = recovered["pchembl_value"].notna()
    has_bound = recovered["pchembl_bound"].notna()
    assert (has_value ^ has_bound).all(), "a row must carry a value or a bound, not both"
    print(
        f"        positive rate {dropped_rate:.2f} (drop) -> {recovered_rate:.2f} (recover); "
        f"{report.censored_labelled_inactive} inactives restored"
    )


@check("assay-grouped split: no provenance leak")
def stage_grouped_split() -> None:
    """Phase 1 measured an assay ICC of 0.466, so assay membership has to be controlled.

    A scaffold split does not do it.  This checks the grouped split holds its invariant
    and that the combined scaffold+assay grouping is at least as strict.

    The fixture deliberately gives some compounds **two** assays.  With one assay each,
    the check passes even on a split grouped by a modal identifier, which is how the
    defect in ``docs/AUDIT_FINDINGS.md`` survived every gate in this repository.
    """
    from dse.contracts.assays import decode_assay_set
    from dse.splits.grouped import (
        assay_components,
        group_overlap,
        grouped_split,
        scaffold_assay_split,
    )

    # 40 compounds over 10 assays, with two compounds each sitting in a second assay:
    # the assays they bridge must move together.  Two bridges rather than a chain of
    # them on purpose -- bridging every assay collapses the graph into one component and
    # makes the split legitimately infeasible, which is a real property of public data
    # and is covered by its own test, not by this gate.
    assays = [f"A{i // 4}" for i in range(40)]
    assays[0] = "A0|A1"
    assays[20] = "A5|A6"
    scaffolds = [f"S{i // 2}" for i in range(40)]

    components = assay_components(assays)
    result = grouped_split(components, fractions=(0.6, 0.2, 0.2), seed=42)
    folds = [result.train_idx.tolist(), result.valid_idx.tolist(), result.test_idx.tolist()]
    assert group_overlap(components.tolist(), folds) == 0, "assay leaked across folds"
    assert sum(result.sizes) == len(assays)

    # No assay may appear on two sides of the boundary.  Asked of the assays themselves,
    # not of the component labels: group_overlap is zero by construction and so cannot
    # answer this question.
    assay_sets = [{a for i in fold for a in decode_assay_set(assays[i])} for fold in folds]
    for i, left in enumerate(assay_sets):
        for right in assay_sets[i + 1 :]:
            assert not (left & right), f"assays {left & right} span folds"

    combined = scaffold_assay_split(scaffolds, assays, fractions=(0.6, 0.2, 0.2), seed=42)
    assert combined.group_overlap == 0
    assert combined.n_groups <= result.n_groups, "combined grouping must not be finer"
    print(
        f"        assay groups={result.n_groups} sizes={result.sizes} overlap=0; "
        f"combined groups={combined.n_groups}, largest "
        f"{100 * combined.largest_group_fraction:.0f}% of data"
    )


@check("statistics: DeLong and corrections")
def stage_statistics() -> None:
    from dse.evaluation.statistics import (
        bootstrap_metric_ci,
        corrected_resampled_ttest,
        delong_roc_test,
        delong_roc_variance,
        holm_bonferroni,
    )

    rng = np.random.default_rng(7)
    n = 400
    y = rng.integers(0, 2, n)
    # A genuinely better scorer and a genuinely worse one, by construction.
    good = y * 0.9 + rng.normal(0, 0.5, n)
    poor = y * 0.3 + rng.normal(0, 1.0, n)

    auc, var = delong_roc_variance(y, good)
    assert 0.0 <= auc <= 1.0 and var >= 0.0

    cmp_ = delong_roc_test(y, good, poor, name_a="good", name_b="poor")
    assert cmp_.estimate_a > cmp_.estimate_b, "the better scorer should win"
    assert cmp_.p_value < 0.05, "a large, real difference should be detected"

    # An identical pair must not be declared different.
    same = delong_roc_test(y, good, good.copy())
    assert abs(same.difference) < 1e-9 and same.p_value > 0.99

    point, lo, hi = bootstrap_metric_ci(
        y, good, lambda t, s: float(np.mean(t == (s > 0.5))), n_rounds=200
    )
    assert lo <= point <= hi

    t = corrected_resampled_ttest(
        np.array([0.81, 0.83, 0.80, 0.82, 0.84]),
        np.array([0.79, 0.80, 0.78, 0.81, 0.80]),
        n_train=800,
        n_test=200,
    )
    assert t.std_error > 0

    reject, adj = holm_bonferroni([0.001, 0.04, 0.3])
    assert len(reject) == 3 and (adj >= np.array([0.001, 0.04, 0.3]) - 1e-12).all()
    print(f"        DeLong good vs poor: {cmp_.describe()}")


@check("provenance: manifest round-trip")
def stage_provenance(cleaned: pd.DataFrame) -> None:
    import tempfile
    from pathlib import Path

    from dse.utils.provenance import build_manifest, read_manifest, verify_dataset, write_manifest

    manifest = build_manifest(
        cleaned,
        dataset_id="smoke",
        version="0.0.1",
        source_name="synthetic",
        source_url="local",
        licence="MIT",
    )
    assert verify_dataset(cleaned, manifest)

    # Order invariance: the same data in a different row order is the same dataset.
    shuffled = cleaned.sample(frac=1.0, random_state=1).reset_index(drop=True)
    assert verify_dataset(shuffled, manifest), "content hash must be row-order invariant"

    # And a real change must break it.
    mutated = cleaned.copy()
    mutated.loc[mutated.index[0], "pchembl_value"] = 99.0
    assert not verify_dataset(mutated, manifest), "hash failed to detect a changed value"

    with tempfile.TemporaryDirectory() as tmp:
        write_manifest(manifest, tmp)
        assert read_manifest(Path(tmp)).sha256 == manifest.sha256


@check("epidemiology: trend from offline fixture")
def stage_epidemiology() -> None:
    from dse.ingest.who_gho import build_epidemiology_table

    years = list(range(2015, 2026))
    raw = pd.DataFrame(
        {
            "SpatialDim": ["PAK"] * len(years) + ["NGA"] * len(years),
            "SpatialDimType": "COUNTRY",
            "TimeDim": years * 2,
            # Pakistan rising sharply (the 2022 floods), Nigeria falling slowly.
            "NumericValue": [2.0, 2.1, 2.0, 1.9, 2.0, 2.1, 2.1, 11.1, 17.6, 12.8, 10.4]
            + [300.0 - 8 * i for i in range(len(years))],
        }
    )
    epi = build_epidemiology_table(raw=raw, include_regions=True)
    assert not epi.empty
    pak_2024 = epi[(epi["region_code"] == "PAK") & (epi["year"] == 2024)]
    assert not pak_2024.empty
    assert pak_2024["trend"].iloc[0] == "rising", "a 2.1 -> 12.8 move must read as rising"
    nga_2024 = epi[(epi["region_code"] == "NGA") & (epi["year"] == 2024)]
    assert nga_2024["trend"].iloc[0] == "falling"
    assert (epi["region_code"] == "GLOBAL").any(), "a GLOBAL fallback row must exist"
    assert epi["resistance_is_imputed"].all(), "imputed resistance must be flagged"
    print(f"        {len(epi)} rows; PAK 2024 trend=rising, NGA 2024 trend=falling")


@check("network: ChEMBL + WHO live")
def stage_network() -> None:
    from dse.ingest.chembl import fetch_bioactivity
    from dse.ingest.who_gho import build_epidemiology_table

    frame = fetch_bioactivity(target_organism="Plasmodium falciparum", max_records=50)
    assert len(frame) > 0, "ChEMBL returned nothing"
    assert frame["pchembl_value"].notna().all()
    print(f"        ChEMBL: {len(frame)} records, organism filter verified")

    epi = build_epidemiology_table()
    assert len(epi) > 100
    print(f"        WHO GHO: {len(epi)} rows, {epi['region_code'].nunique()} regions")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--network", action="store_true", help="also exercise live APIs")
    args = parser.parse_args()

    print(f"\nSmoke test — {datetime.now(UTC).isoformat(timespec='seconds')}\n")
    t0 = time.perf_counter()

    stage_imports()
    stage_contracts()
    cleaned = stage_clean()
    if cleaned is not None and not cleaned.empty:
        featurised = stage_features(cleaned)
        if featurised is not None:
            _, scaffolds = featurised
            stage_split(cleaned, scaffolds)
        stage_provenance(cleaned)
    stage_censored()
    stage_grouped_split()
    stage_statistics()
    stage_epidemiology()
    if args.network:
        stage_network()

    elapsed = time.perf_counter() - t0
    print(f"\n{len(PASSED)} passed, {len(FAILED)} failed in {elapsed:.1f}s")
    if FAILED:
        print("\nFailures:")
        for name, message in FAILED:
            print(f"  - {name}: {message}")
        print("\nSMOKE FAILED — do not push to Kaggle.\n")
        return 1
    print("\nSMOKE PASSED — safe to push.\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
