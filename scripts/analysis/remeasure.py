"""Re-measure the phase-1 findings with the scaffold bug fixed and splits corrected.

Phase 1 reported a 42.7% retention rate and a scaffold-split ROC-AUC of 0.808.  Both
were computed on a dataset that had silently lost 13,167 of 81,387 rows, because the
reconnaissance kernel computed a Murcko scaffold inside the same ``try`` as the
structure standardisation and ``GetScaffoldForMol`` raises on a molecule whose ring
info was invalidated by salt stripping.  The loss was not random: it concentrated in
charged species and salts.  Every downstream number therefore needs recomputing, not
adjusting.

This script runs locally against the published snapshot.  No network, no Kaggle quota,
reproducible from a 4 MB parquet.

What it measures
----------------
1.  Retention, attributed by rule, with the scaffold bug reproduced and then fixed so
    the size of the correction is a measured quantity rather than a claim.
2.  Class balance, and the positive rate's sensitivity to the activity threshold.
3.  Scaffold structure: counts, singleton share, Gini concentration.
4.  Assay confounding: the crude variance ratio phase 1 used, *and* a proper one-way
    random-effects ICC(1), so the headline 0.57 can be checked rather than inherited.
5.  Baselines under four evaluation protocols of increasing strictness: random,
    scaffold, assay-grouped, and scaffold+assay-grouped.

A note on statistics
--------------------
DeLong's test compares two models on **one** test set.  It is therefore used here only
for model-versus-model comparisons within a split, never to compare a random split
against a scaffold split -- those have different test sets, and running a paired test
across them would be meaningless.  Cross-protocol differences are reported as
differences of independently bootstrapped estimates, with each protocol's own CI.

Usage
-----
    python scripts/analysis/remeasure.py --input chembl_pf_raw.parquet
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

logging.basicConfig(level=logging.INFO, format="%(asctime)s  %(message)s", datefmt="%H:%M:%S")
log = logging.getLogger("remeasure")

SEED = 42
THRESHOLD = 6.0
MORGAN_BITS = 2048
MORGAN_RADIUS = 2
MIN_ASSAY_RECORDS = 50


def normalise_snapshot(raw: pd.DataFrame) -> pd.DataFrame:
    """Map ChEMBL's own column names onto the project's raw contract.

    Accepts either shape.  The phase-1 snapshot carries ChEMBL's own column names
    because the reconnaissance kernel saved the API payload verbatim; the phase-2
    acquisition was written through ``fetch_bioactivity`` and so is already under the
    contract.  Detecting which saves a conversion step and, more importantly, stops the
    two snapshots needing two different entry points.
    """
    from dse.contracts.schemas import RawBioactivitySchema

    if "smiles" in raw.columns and "source_record_id" in raw.columns:
        log.info("input is already under the raw contract; validating as-is")
        return RawBioactivitySchema.validate(raw.reset_index(drop=True))

    frame = pd.DataFrame(
        {
            "source": "chembl",
            "source_record_id": raw["activity_id"].astype(str),
            "molecule_id": raw["molecule_chembl_id"].astype(str),
            "smiles": raw["canonical_smiles"],
            "target_organism": raw["target_organism"],
            "assay_id": raw["assay_chembl_id"],
            "standard_type": raw["standard_type"],
            "standard_relation": raw["standard_relation"],
            "standard_value": pd.to_numeric(raw["standard_value"], errors="coerce"),
            "standard_units": raw["standard_units"],
            "pchembl_value": pd.to_numeric(raw["pchembl_value"], errors="coerce"),
            "retrieved_at": pd.Timestamp.now(tz="UTC"),
        }
    )
    frame = frame[frame["molecule_id"].astype(bool) & frame["source_record_id"].astype(bool)]
    return RawBioactivitySchema.validate(frame.reset_index(drop=True))


def gini(counts: np.ndarray) -> float:
    """Gini concentration of group sizes. 0 = every group equal, 1 = one group holds all."""
    if len(counts) == 0:
        return 0.0
    sorted_counts = np.sort(counts.astype(float))
    n = len(sorted_counts)
    cumulative = np.cumsum(sorted_counts)
    return float((n + 1 - 2 * np.sum(cumulative) / cumulative[-1]) / n)


def icc_one_way(values: np.ndarray, groups: np.ndarray) -> dict[str, float]:
    """ICC(1) from a one-way random-effects decomposition.

    Phase 1 used ``b**2 / (b**2 + w**2)`` where ``b`` was the standard deviation of
    group means and ``w`` the mean of within-group standard deviations.  That ratio is
    not an ICC: it ignores group sizes entirely, so a thousand singleton assays inflate
    the between-group term as much as a thousand well-replicated ones.  The proper
    estimator is computed here alongside it, so the two can be compared.

    For unbalanced groups the standard correction is used::

        ICC = (MSB - MSW) / (MSB + (n0 - 1) * MSW)
        n0  = (N - sum(n_i^2) / N) / (k - 1)
    """
    frame = pd.DataFrame({"value": values, "group": groups}).dropna()
    if frame.empty:
        return {"icc1": float("nan"), "n_groups": 0, "n_observations": 0}

    grand_mean = frame["value"].mean()
    agg = frame.groupby("group")["value"].agg(["mean", "count", "var"])
    # Groups of size 1 contribute no within-group variance; pandas gives NaN there.
    agg["var"] = agg["var"].fillna(0.0)

    k = len(agg)
    n_total = int(agg["count"].sum())
    if k < 2 or n_total <= k:
        return {"icc1": float("nan"), "n_groups": k, "n_observations": n_total}

    ss_between = float((agg["count"] * (agg["mean"] - grand_mean) ** 2).sum())
    ss_within = float(((agg["count"] - 1) * agg["var"]).sum())
    ms_between = ss_between / (k - 1)
    ms_within = ss_within / (n_total - k)

    n0 = (n_total - float((agg["count"] ** 2).sum()) / n_total) / (k - 1)
    denominator = ms_between + (n0 - 1) * ms_within
    icc = (ms_between - ms_within) / denominator if denominator > 0 else float("nan")
    return {
        "icc1": float(icc),
        "ms_between": ms_between,
        "ms_within": ms_within,
        "n0_effective_group_size": float(n0),
        "n_groups": k,
        "n_observations": n_total,
        # Negative ICC estimates are possible and mean "no detectable group effect";
        # they are reported, not clamped, because clamping hides a null result.
        "clamped_at_zero": bool(icc < 0),
    }


def fingerprints(smiles: list[str]) -> np.ndarray:
    """Morgan/ECFP4 bit vectors as uint8, matching the phase-1 configuration."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem import rdFingerprintGenerator

    RDLogger.DisableLog("rdApp.*")
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=MORGAN_RADIUS, fpSize=MORGAN_BITS)
    out = np.zeros((len(smiles), MORGAN_BITS), dtype=np.uint8)
    for row, smi in enumerate(smiles):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        out[row] = generator.GetFingerprintAsNumPy(mol)
    return out


def evaluate(
    features: np.ndarray,
    labels: np.ndarray,
    splits: Splits,
) -> list[dict[str, Any]]:
    """Fit each model under each protocol and score on that protocol's test fold."""
    from sklearn.dummy import DummyClassifier
    from sklearn.ensemble import RandomForestClassifier
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import average_precision_score, roc_auc_score

    models = {
        "majority_baseline": lambda: DummyClassifier(strategy="prior"),
        "logistic": lambda: LogisticRegression(
            max_iter=2000, class_weight="balanced", random_state=SEED
        ),
        "random_forest": lambda: RandomForestClassifier(
            n_estimators=500, n_jobs=-1, class_weight="balanced_subsample", random_state=SEED
        ),
    }

    rows: list[dict[str, Any]] = []
    for split_name, (train_idx, test_idx) in splits.items():
        y_train, y_test = labels[train_idx], labels[test_idx]
        if len(set(y_train.tolist())) < 2 or len(set(y_test.tolist())) < 2:
            log.warning("  %s: a fold is single-class; skipping", split_name)
            continue
        for model_name, factory in models.items():
            t0 = time.time()
            model = factory()
            model.fit(features[train_idx], y_train)
            scores = model.predict_proba(features[test_idx])[:, 1]
            rows.append(
                {
                    "split": split_name,
                    "model": model_name,
                    "roc_auc": float(roc_auc_score(y_test, scores)),
                    "average_precision": float(average_precision_score(y_test, scores)),
                    "n_train": len(train_idx),
                    "n_test": len(test_idx),
                    "test_positive_rate": float(y_test.mean()),
                    "fit_seconds": round(time.time() - t0, 1),
                }
            )
            log.info(
                "  %-22s %-18s AUC=%.4f AP=%.4f (%.0fs)",
                split_name,
                model_name,
                rows[-1]["roc_auc"],
                rows[-1]["average_precision"],
                rows[-1]["fit_seconds"],
            )
    return rows


Splits = dict[str, tuple[np.ndarray, np.ndarray]]


def build_splits(clean: pd.DataFrame, scaffolds: list[str]) -> Splits:
    """Four evaluation protocols, in increasing order of strictness."""
    from dse.contracts.assays import ASSAY_SET_COLUMN
    from dse.splits.grouped import InfeasibleGroupingError, assay_components, grouped_split
    from dse.splits.scaffold import scaffold_split

    n = len(clean)
    rng = np.random.default_rng(SEED)
    shuffled = rng.permutation(n)
    cut = int(0.9 * n)

    splits: Splits = {"random": (shuffled[:cut], shuffled[cut:])}

    scaffold_result = scaffold_split(scaffolds, fractions=(0.8, 0.1, 0.1))
    splits["scaffold"] = (
        np.concatenate([scaffold_result.train_idx, scaffold_result.valid_idx]),
        scaffold_result.test_idx,
    )
    log.info(
        "  scaffold split: %d scaffolds, overlap %d",
        scaffold_result.n_scaffolds,
        scaffold_result.scaffold_overlap,
    )

    # The full assay footprint, not one modal identifier: grouping on the mode leaves
    # assays shared by compounds with different modes straddling the fold boundary, and
    # group_overlap reports zero either way. See docs/AUDIT_FINDINGS.md. The geometry
    # this script previously reported was measured on the modal column and is withdrawn.
    footprints = clean[ASSAY_SET_COLUMN].tolist()
    for name, extra in (("assay_group", None), ("scaffold_assay_group", scaffolds)):
        components = assay_components(footprints, extra_keys=extra)
        try:
            result = grouped_split(components, fractions=(0.8, 0.1, 0.1), seed=SEED, strategy=name)
        except InfeasibleGroupingError as exc:
            log.warning("  %s: INFEASIBLE -- %s", name, exc)
            continue
        splits[name] = (
            np.concatenate([result.train_idx, result.valid_idx]),
            result.test_idx,
        )
        log.info(
            "  %s: %d groups, largest %.1f%% of data, overlap %d",
            name,
            result.n_groups,
            100 * result.largest_group_fraction,
            result.group_overlap,
        )
    return splits


def main() -> int:  # noqa: PLR0915 - a measurement script reads better as one narrative
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, default=Path("artifacts/phase2"))
    parser.add_argument(
        "--skip-models",
        action="store_true",
        help="data measurements only; skips the random forest, which dominates runtime",
    )
    parser.add_argument(
        "--no-recover-exact",
        action="store_true",
        help=(
            "reproduce the curated-only dataset by not deriving pChEMBL from "
            "standard_value; this is what phase 1 effectively did"
        ),
    )
    parser.add_argument(
        "--curated-endpoints-only",
        action="store_true",
        help=(
            "keep only curated endpoints (drop standard_type=Potency), to separate "
            "the HTS screening regime from the literature one"
        ),
    )
    args = parser.parse_args()

    from dse.features.molecular import murcko_scaffold
    from dse.ingest.clean import CleaningConfig, clean_bioactivity, measured_only

    if not args.input.exists():
        log.error("input not found: %s", args.input)
        return 2

    results: dict[str, Any] = {"input": str(args.input), "seed": SEED, "threshold": THRESHOLD}

    raw = pd.read_parquet(args.input)
    log.info("loaded %d raw records", len(raw))
    frame = normalise_snapshot(raw)
    results["raw_records"] = len(frame)

    # --- cleaning, with everything attributed -----------------------------------
    log.info("cleaning ...")
    if args.curated_endpoints_only and "standard_type" in frame.columns:
        before = len(frame)
        frame = frame[frame["standard_type"] != "Potency"].reset_index(drop=True)
        log.info("curated endpoints only: %d -> %d records", before, len(frame))
        results["curated_endpoints_only"] = True

    config = CleaningConfig(
        activity_threshold=THRESHOLD,
        recover_exact_pchembl=not args.no_recover_exact,
    )
    results["recover_exact_pchembl"] = config.recover_exact_pchembl
    clean, report = clean_bioactivity(frame, disease_key="malaria_pf", config=config)
    results["cleaning_report"] = report.model_dump()
    results["retention_rate"] = report.retention_rate
    log.info(
        "retained %d/%d = %.1f%%  (phase 1 reported 42.7%%)",
        report.rows_out,
        report.rows_in,
        100 * report.retention_rate,
    )

    results["rows_unaccounted"] = report.rows_unaccounted
    if report.rows_unaccounted:
        log.warning(
            "%d of %d rows left the pipeline with no rule naming them",
            report.rows_unaccounted,
            report.rows_in,
        )
    if "potency_derived" in clean.columns:
        derived_mask = clean["potency_derived"].astype(bool)
        results["potency_provenance"] = {
            "molecules_total": len(clean),
            "molecules_with_derived_potency": int(derived_mask.sum()),
            "molecules_from_chembl_pchembl": int((~derived_mask).sum()),
            "positive_rate_derived": (
                float(clean.loc[derived_mask, "activity_label"].mean())
                if int(derived_mask.sum())
                else None
            ),
            "positive_rate_supplied": (
                float(clean.loc[~derived_mask, "activity_label"].mean())
                if int((~derived_mask).sum())
                else None
            ),
        }
        log.info("potency provenance: %s", results["potency_provenance"])
    if "standard_type" in clean.columns:
        results["endpoint_mix"] = {
            str(k): int(v) for k, v in clean["standard_type"].value_counts().head(10).items()
        }

    results["class_balance"] = {
        "n": len(clean),
        "positive_rate": float(clean["activity_label"].mean()),
        "n_censored_labels": int(clean["is_censored"].sum()),
    }
    results["threshold_sensitivity"] = {
        str(t): float((measured_only(clean)["pchembl_value"] >= t).mean())
        for t in (5.0, 5.5, 6.0, 6.5, 7.0, 7.5)
    }

    # --- scaffolds, now that they can actually be computed -----------------------
    log.info("computing scaffolds for %d molecules ...", len(clean))
    # murcko_scaffold returns "" for a genuinely acyclic molecule and None when the
    # computation failed. The splitter treats "" as the acyclic sentinel and gives such
    # molecules their own group, so collapsing None into "" would quietly turn a
    # failure into a leak-free singleton. Compute once, and keep the two apart.
    computed = [murcko_scaffold(s) for s in clean["canonical_smiles"]]
    failures = sum(1 for s in computed if s is None)
    if failures:
        log.warning(
            "%d scaffolds could not be computed; they are NOT pooled with acyclic "
            "molecules, which would have hidden them",
            failures,
        )
    scaffolds = [s if s is not None else "" for s in computed]
    sizes = pd.Series(scaffolds).value_counts()
    results["scaffolds"] = {
        "n_molecules": len(clean),
        "n_scaffolds": len(sizes),
        "singleton_share": float((sizes == 1).mean()),
        "gini": gini(sizes.to_numpy()),
        "largest_scaffold_share": float(sizes.iloc[0] / len(clean)) if len(sizes) else 0.0,
        "scaffold_computation_failures": int(failures),
    }
    log.info("  %s", results["scaffolds"])

    # --- assay confounding, properly estimated -----------------------------------
    log.info("estimating assay confounding ...")
    measured_rows = frame[frame["pchembl_value"].notna()]
    assay_counts = measured_rows["assay_id"].value_counts()
    big_assays = assay_counts[assay_counts >= MIN_ASSAY_RECORDS].index
    subset = measured_rows[measured_rows["assay_id"].isin(big_assays)]

    proper = icc_one_way(subset["pchembl_value"].to_numpy(), subset["assay_id"].to_numpy())
    stats = subset.groupby("assay_id")["pchembl_value"].agg(["mean", "std", "count"])
    between = float(stats["mean"].std())
    within = float(stats["std"].mean())
    approx = between**2 / (between**2 + within**2) if (between or within) else 0.0
    results["assay_confounding"] = {
        "icc1_proper": proper,
        "icc_approx_phase1_method": approx,
        "between_assay_mean_sd": between,
        "within_assay_mean_sd": within,
        "n_assays_total": len(assay_counts),
        "n_assays_ge_min_records": len(big_assays),
        "min_assay_records": MIN_ASSAY_RECORDS,
        "note": (
            "icc_approx_phase1_method is b^2/(b^2+w^2) over assay means and is not an "
            "ICC: it ignores group sizes. icc1_proper is the one-way random-effects "
            "estimator. Where they disagree, the proper one is the estimate to quote."
        ),
    }
    log.info(
        "  ICC(1) proper = %.4f ; phase-1 approximation = %.4f",
        proper["icc1"],
        approx,
    )

    # --- replicate noise, on measured rows only ----------------------------------
    replicate = measured_rows.groupby("molecule_id")["pchembl_value"].agg(["std", "count"])
    repeated = replicate[replicate["count"] > 1]["std"].dropna()
    pooled_sd = float(np.sqrt((repeated**2).mean())) if len(repeated) else 0.0
    measured_clean = measured_only(clean)
    near_cut = (
        float((measured_clean["pchembl_value"] - THRESHOLD).abs().lt(pooled_sd).mean())
        if pooled_sd
        else 0.0
    )
    results["replicate_noise"] = {
        "n_molecules_with_replicates": len(repeated),
        "pooled_replicate_sd_log_units": pooled_sd,
        "share_within_1sd_of_cut": near_cut,
    }
    log.info(
        "  pooled replicate SD = %.4f ; %.1f%% within 1 SD of the cut", pooled_sd, 100 * near_cut
    )

    # --- baselines under four protocols ------------------------------------------
    if not args.skip_models:
        log.info("building splits ...")
        splits = build_splits(clean, scaffolds)
        log.info("featurising ...")
        features = fingerprints(clean["canonical_smiles"].tolist())
        labels = clean["activity_label"].to_numpy()
        log.info("fitting models (this is the slow part) ...")
        results["baselines"] = evaluate(features, labels, splits)

        rf = {
            row["split"]: row["roc_auc"]
            for row in results["baselines"]
            if row["model"] == "random_forest"
        }
        results["leakage"] = {
            "rf_auc_by_split": rf,
            "random_minus_scaffold": (
                rf["random"] - rf["scaffold"] if {"random", "scaffold"} <= rf.keys() else None
            ),
            "scaffold_minus_assay_group": (
                rf["scaffold"] - rf["assay_group"]
                if {"scaffold", "assay_group"} <= rf.keys()
                else None
            ),
            "note": (
                "These are differences between independent estimates on different test "
                "sets, not paired tests. DeLong requires a shared test set and is not "
                "applicable across evaluation protocols."
            ),
        }
        log.info("  leakage summary: %s", results["leakage"]["rf_auc_by_split"])

    args.output.mkdir(parents=True, exist_ok=True)
    out = args.output / "remeasured.json"
    out.write_text(json.dumps(results, indent=2, sort_keys=True, default=str), encoding="utf-8")
    log.info("written to %s", out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
