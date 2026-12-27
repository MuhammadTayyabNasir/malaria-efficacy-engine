"""CPU baselines on the curated ChEMBL task and the delayed-death qHTS campaign."""

from __future__ import annotations

import json
import logging
import math
import os
import re
import subprocess
import sys
import time
from contextlib import contextmanager
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path

logging.basicConfig(level=logging.INFO, format="%(asctime)s  %(message)s", datefmt="%H:%M:%S")
log = logging.getLogger("baselines")

OUT = Path("/kaggle/working")
INPUT = Path("/kaggle/input")
PULL = "chembl_pf_raw_with_censored.parquet"
REPO = "https://github.com/MuhammadTayyabNasir/malaria-efficacy-engine.git"
REVISION = "eba7df237a0bbdb33ad36915abb1c9057fbb5e13"
THRESHOLD = 6.0
FRACTIONS = (0.8, 0.1, 0.1)
SEED = 42
N_BOOTSTRAP = 10_000
ALPHA = 0.05
# Fewest clusters for which a two-sided ALPHA percentile interval is identified: a
# cluster bootstrap over k clusters has C(2k-1, k) distinct resamples, and the finest
# tail probability it can express is the reciprocal of that. Computed here rather than
# imported because RESULTS is built before the library is installed; checked against
# dse.eval.minimum_clusters once it is.
MIN_CLUSTERS = next(k for k in range(1, 64) if math.comb(2 * k - 1, k) >= 2 / ALPHA)
EARLY_FRACTIONS = (0.01, 0.05)
BEDROC_ALPHA = 20.0
REPLICATE_SD = 0.4533
NOISE_DRAWS = 100
FP_BITS = 2048
FP_RADIUS = 2
N_FEATURES = 2265
SIM_BLOCK = 1024
THREAD_CAP = 4
LIMIT_HOURS = 9
ESTIMATE_HOURS = (6.0, 8.5)
N_TREES = 200
RF_DEPTH = 18
RF_MIN_LEAF = 2
XGB_DEPTH = 6
MAX_BIN = 64
MODEL_OPTIONS = {
    "dummy": {"strategy": "prior"},
    "random_forest": {
        "n_estimators": N_TREES,
        "max_depth": RF_DEPTH,
        "min_samples_leaf": RF_MIN_LEAF,
    },
    "xgboost": {
        "n_estimators": N_TREES,
        "max_depth": XGB_DEPTH,
        "max_bin": MAX_BIN,
        "tree_method": "hist",
    },
    "lightgbm": {
        "n_estimators": N_TREES,
        "max_bin": MAX_BIN,
        "force_col_wise": True,
        "verbosity": -1,
    },
}
PROTOCOLS = {
    "scaffold": "reported",
    "assay_group": "reported",
    "random": "leakage_reference_only",
    "scaffold_assay_group": "appendix",
}

# Validate the predeclared experiment using only the standard library.
if not isinstance(FRACTIONS, tuple) or FRACTIONS != (0.8, 0.1, 0.1):
    raise SystemExit(f"Expected train/validation/test FRACTIONS=(0.8, 0.1, 0.1), got {FRACTIONS}")
if (THRESHOLD, EARLY_FRACTIONS, BEDROC_ALPHA, REPLICATE_SD) != (6.0, (0.01, 0.05), 20.0, 0.4533):
    raise SystemExit("Invalid activity cut, early fractions, BEDROC alpha or replicate SD")
if (FP_BITS, FP_RADIUS, N_FEATURES) != (2048, 2, 2265):
    raise SystemExit("Expected 2,048 ECFP4 count columns and 217 descriptors")
if type(SEED) is not int or not 0 <= SEED < 2**32:
    raise SystemExit("SEED must be an unsigned 32-bit integer")
if type(N_BOOTSTRAP) is not int or N_BOOTSTRAP < 10_000 or ALPHA != 0.05:
    raise SystemExit("Expected at least 10,000 bootstrap draws and 95% intervals")
if any(type(value) is not int or value < 1 for value in (NOISE_DRAWS, SIM_BLOCK, THREAD_CAP)):
    raise SystemExit("Noise draws, similarity block size and CPU cap must be positive integers")
if len(ESTIMATE_HOURS) != 2 or not 0 < ESTIMATE_HOURS[0] <= ESTIMATE_HOURS[1] < LIMIT_HOURS == 9:
    raise SystemExit("Expected a positive runtime range within the nine-hour limit")
if not re.fullmatch(r"[0-9a-f]{40}", REVISION) or not re.fullmatch(
    r"https://github\.com/[\w.-]+/[\w.-]+\.git", REPO
):
    raise SystemExit("Expected a GitHub repository and a full project commit SHA")
if (
    OUT.as_posix() != "/kaggle/working"
    or INPUT.as_posix() != "/kaggle/input"
    or PULL != "chembl_pf_raw_with_censored.parquet"
):
    raise SystemExit("Invalid Kaggle input or output location")
if tuple(PROTOCOLS.items()) != (
    ("scaffold", "reported"),
    ("assay_group", "reported"),
    ("random", "leakage_reference_only"),
    ("scaffold_assay_group", "appendix"),
):
    raise SystemExit("Invalid protocol names or reporting roles")
if any(
    type(value) is not int or value < 1 for value in (N_TREES, RF_DEPTH, RF_MIN_LEAF, XGB_DEPTH)
):
    raise SystemExit("Invalid fixed CPU baseline hyperparameters")
if type(MAX_BIN) is not int or MAX_BIN < 2:
    raise SystemExit("Tree histogram MAX_BIN must be an integer of at least two")

HOST_CPUS = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count()
JOBS = min(THREAD_CAP, HOST_CPUS or 1)
RESULTS = {
    "configuration": {
        "activity_threshold_pchembl": THRESHOLD,
        "seed": SEED,
        "fractions": FRACTIONS,
        "primary_metric": "average_precision",
        "early_fractions": EARLY_FRACTIONS,
        "top_fraction_ties": "Expected precision under uniform tie-breaking.",
        "fixed_fpr_rule": "Maximum observed TPR at or below the stated FPR.",
        "model_options": MODEL_OPTIONS,
        "n_jobs": JOBS,
        "folds": {"fit": 0, "threshold_selection": 1, "final_evaluation": 2},
        "hyperparameter_selection": "Fixed before splitting; no fold used.",
        "model_selection": "All four baselines declared before splitting; no fold used.",
        "assay_provenance": (
            "The clean table records every assay each molecule was seen in (assay_ids). "
            "Grouping, held-out assay counts and bootstrap clustering use the connected "
            "components of the compound-assay graph built from those sets. Earlier runs "
            "used one modal primary_assay_id per molecule; those grouped-split figures "
            "were not assay-disjoint and are withdrawn (docs/AUDIT_FINDINGS.md)."
        ),
        "bootstrap": {
            "draws": N_BOOTSTRAP,
            "confidence_level": 1 - ALPHA,
            "minimum_clusters": MIN_CLUSTERS,
            "interval_suppression_rule": (
                "A cluster bootstrap over k clusters has C(2k-1, k) distinct resamples; "
                "below 2/alpha of them the requested quantile is not identified, so the "
                "interval is omitted and interval_suppressed says why. The point estimate "
                "is still reported. This is what the screen regime now returns: its whole "
                "assay footprint collapses to one component, and one cluster makes every "
                "draw identical."
            ),
            "cluster_id": "assay_component (connected components of assay_ids)",
            "method": "Unstratified whole-assay percentile bootstrap; single-class draws skipped.",
        },
        "replicate_sd_pchembl": REPLICATE_SD,
        "project_revision": REVISION,
        "estimated_hours": ESTIMATE_HOURS,
        "limit_hours": LIMIT_HOURS,
    },
    "timings_seconds": {},
    "tasks": {},
}


def persist() -> None:
    """Atomically replace the report after each completed model or diagnostic stage."""
    temporary = OUT / "results.json.tmp"
    temporary.write_text(json.dumps(RESULTS, indent=2, allow_nan=False), encoding="utf-8")
    temporary.replace(OUT / "results.json")


@contextmanager
def stage(name: str):
    started = time.perf_counter()
    log.info("Starting %s", name)
    try:
        yield
    finally:
        elapsed = round(time.perf_counter() - started, 2)
        RESULTS["timings_seconds"][name] = elapsed
        log.info("%s took %.2f s", name, elapsed)


RUN_STARTED = time.perf_counter()
log.info(
    "CPU budget estimate %.1f-%.1f h on up to %d threads; Kaggle limit %d h",
    *ESTIMATE_HOURS,
    JOBS,
    LIMIT_HOURS,
)
with stage("install"):
    log.info("Installing project from %s@%s with XGBoost and LightGBM", REPO, REVISION)
    subprocess.run(  # noqa: S603 - fixed argv, no shell
        [
            sys.executable,
            "-m",
            "pip",
            "install",
            "-q",
            f"git+{REPO}@{REVISION}",
            "xgboost",
            "lightgbm",
        ],
        check=True,
    )

import lightgbm as lgb  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import xgboost as xgb  # noqa: E402
from sklearn.calibration import calibration_curve  # noqa: E402
from sklearn.dummy import DummyClassifier  # noqa: E402
from sklearn.ensemble import RandomForestClassifier  # noqa: E402
from sklearn.linear_model import LogisticRegression  # noqa: E402
from sklearn.metrics import confusion_matrix, roc_curve  # noqa: E402
from threadpoolctl import threadpool_limits  # noqa: E402

from dse.contracts.assays import ASSAY_SET_COLUMN, decode_assay_set  # noqa: E402
from dse.contracts.schemas import RawBioactivitySchema  # noqa: E402
from dse.eval import metrics  # noqa: E402
from dse.features.descriptors import describe_feature_block, featurise  # noqa: E402
from dse.features.molecular import murcko_scaffold  # noqa: E402
from dse.ingest.clean import CleaningConfig, clean_bioactivity  # noqa: E402
from dse.ingest.regimes import Regime, compare_regimes, regime_summary, split_regimes  # noqa: E402
from dse.splits.grouped import (  # noqa: E402
    InfeasibleGroupingError,
    assay_components,
    grouped_split,
)
from dse.splits.scaffold import group_by_scaffold, scaffold_split  # noqa: E402

if metrics.minimum_clusters(ALPHA) != MIN_CLUSTERS:
    raise SystemExit("Interval identifiability floor disagrees with the library")

FEATURE_SCHEMA = describe_feature_block(bits=FP_BITS, radius=FP_RADIUS)
if FEATURE_SCHEMA["n_features"] != N_FEATURES:
    raise SystemExit(f"Expected {N_FEATURES} features, got {FEATURE_SCHEMA['n_features']}")
CLEANING = CleaningConfig(activity_threshold=THRESHOLD)
RESULTS["feature_schema"] = FEATURE_SCHEMA
RESULTS["versions"] = {
    package: version(package)
    for package in (
        "dse-malaria",
        "xgboost",
        "lightgbm",
        "scikit-learn",
        "rdkit",
        "numpy",
        "pandas",
    )
}
log.info("Resolved versions %s", RESULTS["versions"])


def cached_features(task: str, smiles: list[str]) -> tuple[np.ndarray, dict]:
    """Use a memory-mapped cache and preserve the input positions omitted by featurise."""
    molecule_hash = sha256(json.dumps(smiles, separators=(",", ":")).encode()).hexdigest()
    schema_json = json.dumps([REVISION, FEATURE_SCHEMA], sort_keys=True)
    schema_hash = sha256(schema_json.encode()).hexdigest()
    matrix_path = OUT / f"features-{task}-{molecule_hash}-{schema_hash}.npy"
    manifest_path = matrix_path.with_suffix(".json")
    cache_hit = matrix_path.is_file() and manifest_path.is_file()
    if cache_hit:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    else:
        computed = featurise(smiles, bits=FP_BITS, radius=FP_RADIUS)
        if list(computed.column_names) != FEATURE_SCHEMA["column_names"]:
            raise ValueError("Featuriser returned columns outside the declared ordered schema")
        if computed.matrix.dtype != np.float32:
            raise ValueError(f"Expected a float32 feature matrix, got {computed.matrix.dtype}")
        manifest = {
            "failed_indices": list(computed.failed_indices),
            "descriptor_replacements": computed.descriptor_replacements,
        }
        temporary = matrix_path.with_suffix(".tmp.npy")
        np.save(temporary, computed.matrix, allow_pickle=False)
        temporary.replace(matrix_path)
        manifest_tmp = manifest_path.with_suffix(".tmp.json")
        manifest_tmp.write_text(json.dumps(manifest), encoding="utf-8")
        manifest_tmp.replace(manifest_path)

    matrix = np.load(matrix_path, mmap_mode="r", allow_pickle=False)
    failed = manifest["failed_indices"]
    if any(type(index) is not int or not 0 <= index < len(smiles) for index in failed):
        raise ValueError(f"{task} cache has invalid failed row indices")
    if len(set(failed)) != len(failed):
        raise ValueError(f"{task} cache has repeated failed row indices")
    if matrix.shape != (len(smiles) - len(failed), N_FEATURES) or matrix.dtype != np.float32:
        raise ValueError(f"{task} cached matrix does not match the molecules and feature schema")
    manifest.update(
        path=str(matrix_path),
        molecule_list_sha256=molecule_hash,
        cache_hit=cache_hit,
        failures=len(failed),
    )
    log.info("%s feature cache hit=%s, dropped %d failed molecules", task, cache_hit, len(failed))
    return matrix, manifest


def make_model(name: str):
    constructors = {
        "dummy": DummyClassifier,
        "random_forest": RandomForestClassifier,
        "xgboost": xgb.XGBClassifier,
        "lightgbm": lgb.LGBMClassifier,
    }
    options = dict(MODEL_OPTIONS[name])
    if name != "dummy":
        options.update(n_jobs=JOBS, random_state=SEED)
    return constructors[name](**options)


def make_split(protocol: str, scaffolds: list[str], footprints: pd.Series):
    """``footprints`` is the full assay set per molecule, never one modal identifier."""
    if protocol in ("random", "scaffold"):
        return scaffold_split(scaffolds, fractions=FRACTIONS, strategy=protocol, seed=SEED)
    groups = assay_components(
        footprints, extra_keys=scaffolds if protocol == "scaffold_assay_group" else None
    )
    return grouped_split(groups, fractions=FRACTIONS, seed=SEED, strategy=protocol)


def nearest_train_similarity(features: np.ndarray, train: np.ndarray, test: np.ndarray) -> dict:
    # Dot-product Tanimoto on counts divides x.y by the sum of squared norms minus x.y.
    # Blocking bounds the working set while retaining the exact maximum over all training rows.
    query = np.ascontiguousarray(features[test, :FP_BITS])
    query_norm = np.einsum("ij,ij->i", query, query)
    maxima = np.zeros(len(test), dtype=np.float32)
    with threadpool_limits(limits=JOBS, user_api="blas"):
        for start in range(0, len(train), SIM_BLOCK):
            reference = np.ascontiguousarray(features[train[start : start + SIM_BLOCK], :FP_BITS])
            ref_norm = np.einsum("ij,ij->i", reference, reference)
            for offset in range(0, len(test), SIM_BLOCK):
                rows = slice(offset, offset + SIM_BLOCK)
                numerator = query[rows] @ reference.T
                denominator = query_norm[rows, None] + ref_norm - numerator
                np.divide(numerator, denominator, out=numerator, where=denominator > 0)
                np.maximum(maxima[rows], numerator.max(axis=1), out=maxima[rows])
    quantiles = np.quantile(maxima, [0, 0.01, 0.25, 0.50, 0.75, 0.99, 1])
    names = ("min", "p01", "p25", "p50", "p75", "p99", "max")
    return {
        "measure": "dot_product_tanimoto_on_ecfp4_counts",
        "n_test": len(test),
        "quantiles": dict(zip(names, quantiles.tolist(), strict=True)),
        "fraction_above_0_8": float(np.mean(maxima > 0.8)),
    }


@lru_cache(maxsize=32)
def bedroc_null(size: int, actives: int) -> float:
    """95th percentile under uniform random ranks at this fold's fixed active count."""
    rng = np.random.default_rng(SEED)
    weights = np.exp(-BEDROC_ALPHA * np.arange(size) / size)
    worst, best = weights[-actives:].sum(), weights[:actives].sum()
    # Sample the smaller class; derive active weight from its complement when needed.
    sample_size = min(actives, size - actives)
    sums = np.array(
        [weights[rng.choice(size, sample_size, replace=False)].sum() for _ in range(N_BOOTSTRAP)]
    )
    if sample_size != actives:
        sums = weights.sum() - sums
    return float(np.quantile((sums - worst) / (best - worst), 1 - ALPHA))


def calibration(labels: np.ndarray, scores: np.ndarray) -> dict:
    report = metrics.calibration_report(labels, scores)
    report.update(intercept=None, slope=None, quantile_reliability_curve=None)
    if np.unique(labels).size < 2:
        return report
    observed, predicted = calibration_curve(labels, scores, n_bins=20, strategy="quantile")
    report["quantile_reliability_curve"] = {
        "mean_probability": predicted.tolist(),
        "fraction_positive": observed.tolist(),
    }
    clipped = np.clip(scores.astype(np.float64), 1e-7, 1 - 1e-7)
    logits = np.log(clipped / (1 - clipped))
    if np.ptp(logits) > 0:
        # Diagnostic fit only. This fit never changes the probabilities used in any metric.
        diagnostic = LogisticRegression(penalty=None, max_iter=1000)
        diagnostic.fit(logits.reshape(-1, 1), labels)
        report.update(
            intercept=float(diagnostic.intercept_[0]), slope=float(diagnostic.coef_[0, 0])
        )
    else:
        observed_rate = float(labels.mean())
        report["intercept"] = math.log(observed_rate / (1 - observed_rate)) - float(logits[0])
        report["intercept_note"] = "Calibration-in-the-large with slope fixed at one."
    return report


def metric_report(labels: np.ndarray, scores: np.ndarray, threshold: float) -> dict:
    prevalence = float(labels.mean()) if labels.size else None
    out = {
        "n_molecules": len(labels),
        "prevalence": prevalence,
        "average_precision": None,
        "ap_over_prevalence": None,
        "roc_auc": None,
        "mcc": None,
        "balanced_accuracy": None,
        "early_recognition": {},
        "confusion_matrix": confusion_matrix(labels, scores >= threshold, labels=[0, 1]).tolist(),
        "appendix": {},
        "calibration_report": calibration(labels, scores) if labels.size else None,
    }
    if np.unique(labels).size < 2:
        out["status"] = "Ranking and threshold metrics require both classes."
        return out

    fpr, tpr, _ = roc_curve(labels, scores, drop_intermediate=False)
    ap = metrics.average_precision(labels, scores)
    out.update(
        average_precision=ap,
        ap_over_prevalence=ap / prevalence,
        roc_auc=metrics.roc_auc(labels, scores),
        mcc=metrics.matthews_corrcoef_at(labels, scores, threshold=threshold),
        balanced_accuracy=metrics.balanced_accuracy_at(labels, scores, threshold=threshold),
    )
    for fraction in EARLY_FRACTIONS:
        ef = metrics.enrichment_factor(labels, scores, fraction=fraction)
        out["early_recognition"][str(fraction)] = {
            "n_selected": math.ceil(Fraction(str(fraction)) * len(labels)),
            "precision": ef * prevalence,
            "tpr_at_fpr": float(tpr[fpr <= fraction].max()),
            "enrichment_factor": ef,
            "enrichment_cap": min(1 / fraction, 1 / prevalence),
        }
    out["appendix"]["bedroc"] = {
        "value": metrics.bedroc(labels, scores, alpha=BEDROC_ALPHA),
        "alpha": BEDROC_ALPHA,
        "null_threshold_95": bedroc_null(len(labels), int(labels.sum())),
        "null_method": "Uniform random ranks with fixed class counts.",
    }
    return out


def metric_changes(full: dict, reduced: dict) -> dict:
    """Subtract scalar metrics and confusion counts using the original decision threshold."""
    result = {}
    for key, before in full.items():
        after = reduced.get(key)
        if isinstance(before, dict) and isinstance(after, dict):
            result[key] = metric_changes(before, after)
        elif key == "confusion_matrix":
            result[key] = (np.asarray(after) - np.asarray(before)).tolist()
        elif (
            key != "alpha" and isinstance(before, (int, float)) and isinstance(after, (int, float))
        ):
            result[key] = after - before
    return result


def noise_ceiling(potency: np.ndarray) -> dict:
    measured = potency[np.isfinite(potency)]
    rng = np.random.default_rng(SEED)
    values = {"roc_auc": [], "average_precision": []}
    for _ in range(NOISE_DRAWS):
        labels = measured + rng.normal(0, REPLICATE_SD, len(measured)) >= THRESHOLD
        if np.unique(labels).size == 2:
            values["roc_auc"].append(metrics.roc_auc(labels, measured))
            values["average_precision"].append(metrics.average_precision(labels, measured))
    return {
        "description": "Measured-potency oracle with independent Gaussian replicate noise.",
        "n_measured": len(measured),
        "n_usable": len(values["roc_auc"]),
        "mean_simulated_metrics": {
            key: float(np.mean(draws)) if draws else None for key, draws in values.items()
        },
    }


def cluster_intervals(labels: np.ndarray, scores: np.ndarray, assays: np.ndarray) -> dict:
    return {
        name: metrics.bootstrap_ci(
            labels, scores, metric, groups=assays, n=N_BOOTSTRAP, seed=SEED, alpha=ALPHA
        )
        for name, metric in (
            ("average_precision", metrics.average_precision),
            ("roc_auc", metrics.roc_auc),
        )
    }


def final_report(
    labels: np.ndarray,
    scores: np.ndarray,
    assays: np.ndarray,
    potency: np.ndarray,
    threshold: float,
) -> dict:
    report = metric_report(labels, scores, threshold)
    if np.unique(labels).size == 2:
        report["confidence_intervals"] = cluster_intervals(labels, scores, assays)
    else:
        report["confidence_intervals"] = {
            name: {
                "estimate": None,
                "lower": None,
                "upper": None,
                "n_usable": 0,
                "n_clusters": int(np.unique(assays).size),
                "interval_suppressed": "The test fold holds a single class.",
            }
            for name in ("average_precision", "roc_auc")
        }
    borderline = np.isfinite(potency) & (np.abs(potency - THRESHOLD) <= REPLICATE_SD)
    keep = ~borderline
    reduced = metric_report(labels[keep], scores[keep], threshold)
    report["borderline_sensitivity"] = {
        "n_removed": int(borderline.sum()),
        "n_removed_positive": int(labels[borderline].sum()),
        "rule": "Exclude measured test molecules within one replicate SD of the activity cut.",
        "metrics": reduced,
        "delta_from_full_test": metric_changes(report, reduced),
    }
    return report


def paired_leakage_gap(first: tuple, second: tuple) -> dict:
    """Give each assay the same bootstrap multiplicity in both fixed test sets."""
    assays = np.union1d(first[2], second[2])
    cluster_rows = []
    for _, _, ids in (first, second):
        cluster_ids = np.searchsorted(assays, ids)
        boundaries = np.bincount(cluster_ids, minlength=len(assays)).cumsum()[:-1]
        cluster_rows.append(np.split(np.argsort(cluster_ids, kind="stable"), boundaries))

    def stats(labels, scores):
        return np.array(
            [
                metrics.roc_auc(labels, scores),
                metrics.average_precision(labels, scores) / labels.mean(),
            ]
        )

    estimate = stats(*first[:2]) - stats(*second[:2])
    rng = np.random.default_rng(SEED)
    draws = []
    for _ in range(N_BOOTSTRAP):
        chosen = rng.integers(len(assays), size=len(assays))
        indices = [np.concatenate([rows[cluster] for cluster in chosen]) for rows in cluster_rows]
        y1, y2 = first[0][indices[0]], second[0][indices[1]]
        if not y1.any() or y1.all() or not y2.any() or y2.all():
            continue
        draws.append(stats(y1, first[1][indices[0]]) - stats(y2, second[1][indices[1]]))
    # Same identifiability floor the library enforces: below it the requested quantile
    # does not exist, so the gap is reported as a point estimate with no interval rather
    # than as a spuriously tight one. This path has its own resampling loop and so needs
    # its own check -- it does not go through metrics.bootstrap_ci.
    floor = MIN_CLUSTERS
    suppressed = (
        None
        if len(assays) >= floor
        else (
            f"{len(assays)} clusters cannot identify an alpha={ALPHA} interval; "
            f"{floor} are needed. The point estimate stands."
        )
    )
    usable = bool(draws) and suppressed is None
    bounds = np.quantile(draws, [ALPHA / 2, 1 - ALPHA / 2], axis=0) if usable else None
    return {
        name: {
            "estimate": float(estimate[i]),
            "lower": float(bounds[0, i]) if usable else None,
            "upper": float(bounds[1, i]) if usable else None,
            "n_clusters": len(assays),
            "n_usable": len(draws),
            "interval_suppressed": (
                suppressed if suppressed else (None if draws else "No usable paired draw.")
            ),
        }
        for i, name in enumerate(("roc_auc", "ap_over_prevalence"))
    }


def test_geometry(
    scaffolds: list[str], footprints: pd.Series, labels: np.ndarray, test: np.ndarray
):
    held_out = [scaffolds[i] for i in test]
    # Distinct assays in the held-out fold, counted over the union of the footprints
    # rather than over one identifier per molecule, which undercounts.
    held_out_assays: set[str] = set()
    for value in footprints.iloc[test]:
        held_out_assays.update(decode_assay_set(value))
    return {
        "n_molecules": len(test),
        "n_scaffolds": len(
            {scaffold for scaffold in held_out if scaffold and not scaffold.startswith("__")}
        ),
        "n_acyclic_molecules": held_out.count(""),
        "n_assays": len(held_out_assays),
        "prevalence": float(labels[test].mean()),
    }


def evaluate_model(model, features: np.ndarray, labels: np.ndarray, split) -> tuple:
    """Make decisions on folds 0 and 1, then predict the test fold exactly once."""
    train, valid = split.train_idx, split.valid_idx
    model.fit(features[train], labels[train])
    validation_scores = model.predict_proba(features[valid])[:, 1]
    threshold = metrics.best_threshold(labels[valid], validation_scores, objective="mcc")
    scores = model.predict_proba(features[split.test_idx])[:, 1]
    return threshold, scores


def run_protocol(
    task: str,
    protocol: str,
    view: dict,
    features: np.ndarray,
    clean: pd.DataFrame,
    *,
    scaffolds: list[str],
    scaffold_predictions: dict,
) -> None:
    prefix = f"{task}/{protocol}"
    labels = clean["activity_label"].to_numpy(dtype=int)
    # The FULL assay footprint, not one modal identifier per molecule. Grouping on the
    # mode makes compounds that share a non-modal assay look unrelated, so that assay
    # straddles the fold boundary while group_overlap still reports zero. See
    # docs/AUDIT_FINDINGS.md; this script is what produced the figures that defect
    # invalidated.
    footprints = clean[ASSAY_SET_COLUMN].replace("", None)
    # Bootstrap clusters are the connected components of the compound-assay graph: the
    # same indivisible unit the grouped split places atomically. A molecule with no
    # recorded provenance becomes its own component, matching the library's documented
    # choice -- it shares provenance with nothing, so it constrains nothing.
    assays = assay_components(footprints)
    potency = clean["pchembl_value"].to_numpy(dtype=float)
    report = {
        "role": PROTOCOLS[protocol],
        "leakage_reference_only": protocol == "random",
        "descriptive_only": protocol == "scaffold_assay_group",
        "models": {},
    }
    view["protocols"][protocol] = report
    if report["descriptive_only"]:
        report["held_out_note"] = (
            "Held-out folds are leftovers of small components from group packing; "
            "they do not form a constructed out-of-distribution evaluation."
        )
    with stage(f"{prefix}/split"):
        try:
            split = make_split(protocol, scaffolds, footprints)
        except InfeasibleGroupingError as exc:
            report.update(status="infeasible", reason=str(exc))
            log.warning("%s INFEASIBLE: %s", prefix, exc)
            return
        train, valid, test = split.train_idx, split.valid_idx, split.test_idx
        report["fold_sizes"] = dict(zip(("0", "1", "2"), split.sizes, strict=True))
        scaffold_sizes = group_by_scaffold(scaffolds) if protocol == "scaffold" else {}
        report["geometry"] = {
            "n_groups": split.n_groups or len(scaffold_sizes) or len(clean),
            "largest_group_fraction": split.largest_group_fraction
            or max(map(len, scaffold_sizes.values()), default=1) / len(clean),
            "group_overlap": (
                split.scaffold_overlap if protocol == "scaffold" else split.group_overlap
            ),
            "degenerate": split.grouping_is_degenerate,
        }
    if len(test):
        report["held_out"] = test_geometry(scaffolds, footprints, labels, test)
        report["held_out"]["n_missing_assay_provenance"] = int(footprints.iloc[test].isna().sum())
    if min(split.sizes) == 0 or any(np.unique(labels[fold]).size < 2 for fold in (train, valid)):
        report.update(status="infeasible", reason="Empty fold or single-class training/validation.")
        log.warning("%s INFEASIBLE: %s", prefix, report["reason"])
        return

    with stage(f"{prefix}/similarity"):
        report["nearest_train_similarity"] = nearest_train_similarity(features, train, test)
    with stage(f"{prefix}/label_noise"):
        report["label_noise_ceiling"] = noise_ceiling(potency[test])
    persist()

    test_labels, test_assays, test_potency = labels[test], assays[test], potency[test]
    for name in MODEL_OPTIONS:
        with stage(f"{prefix}/{name}/predict"):
            threshold, scores = evaluate_model(make_model(name), features, labels, split)
        with stage(f"{prefix}/{name}/metrics"):
            model_result = final_report(test_labels, scores, test_assays, test_potency, threshold)
            model_result["decisions"] = {
                "fit_fold": 0,
                "threshold_fold": 1,
                "threshold_objective": "mcc",
                "threshold": threshold if math.isfinite(threshold) else None,
                "threshold_rule": (
                    "score >= threshold" if math.isfinite(threshold) else "predict all inactive"
                ),
                "evaluation_fold": 2,
                "hyperparameter_selection_fold": None,
                "model_selection_fold": None,
            }
            report["models"][name] = model_result
            log.info(
                "%s/%s AP=%s AUROC=%s",
                prefix,
                name,
                model_result["average_precision"],
                model_result["roc_auc"],
            )
        persist()
        prediction = (test_labels, scores, test_assays)
        if model_result["roc_auc"] is None:
            continue
        if protocol == "scaffold":
            scaffold_predictions[name] = prediction
        if protocol == "random" and name in scaffold_predictions:
            with stage(f"{prefix}/{name}/paired_leakage_gap"):
                model_result["random_minus_scaffold"] = {
                    "method": "Shared assay cluster draws on the union of both fixed test sets.",
                    "intervals": paired_leakage_gap(prediction, scaffold_predictions[name]),
                }
            persist()
    report["status"] = "complete"


def run_task(regime: Regime, frame: pd.DataFrame) -> None:
    task = str(regime)
    view = {
        "headline": regime == Regime.CURATED,
        "description": (
            "Curated ChEMBL antiplasmodial activity"
            if regime == Regime.CURATED
            else "One mechanism-specific qHTS campaign for apicoplast delayed death"
        ),
        "protocols": {},
    }
    RESULTS["tasks"][task] = view
    with stage(f"{task}/clean"):
        clean, cleaning = clean_bioactivity(frame, disease_key="malaria_pf", config=CLEANING)
        view["cleaning"] = cleaning.model_dump(mode="json")
    persist()
    with stage(f"{task}/features"):
        features, view["feature_cache"] = cached_features(task, clean["canonical_smiles"].tolist())
        clean = clean.drop(index=view["feature_cache"]["failed_indices"]).reset_index(drop=True)
        view["molecules"] = len(clean)
        view["n_with_multiple_assays"] = int((clean["n_assays"] > 1).sum())
    if clean.empty:
        view["status"] = "No featurised molecules."
        persist()
        return
    with stage(f"{task}/scaffolds"):
        computed = [murcko_scaffold(smiles) for smiles in clean["canonical_smiles"]]
        view["scaffold_failures"] = computed.count(None)
        if view["scaffold_failures"]:
            log.warning("%s: %d scaffold assignments unavailable", task, view["scaffold_failures"])
        scaffolds = [
            scaffold if scaffold is not None else f"__unavailable_scaffold_{i}"
            for i, scaffold in enumerate(computed)
        ]
    scaffold_predictions = {}
    for protocol in PROTOCOLS:
        run_protocol(
            task,
            protocol,
            view,
            features,
            clean,
            scaffolds=scaffolds,
            scaffold_predictions=scaffold_predictions,
        )
        persist()


with stage("load_and_classify"):
    candidates = sorted(INPUT.rglob(PULL))
    if len(candidates) != 1:
        raise SystemExit(
            f"Expected one {PULL} from justtayyab/malaria-chembl-censored-recovery, "
            f"found {len(candidates)}"
        )
    raw = RawBioactivitySchema.validate(pd.read_parquet(candidates[0]).reset_index(drop=True))
    RESULTS["input"] = {"path": str(candidates[0]), "records": len(raw)}
    regimes = split_regimes(raw)
    unknown = len(regimes[Regime.UNKNOWN])
    RESULTS["unknown_records"] = unknown
    if unknown:
        log.error("UNKNOWN REGIME: %d records need human review; stopping before training", unknown)
    else:
        log.info("UNKNOWN regime records: 0")
    RESULTS["regime_summary"] = regime_summary(raw)
    RESULTS["compare_regimes"] = compare_regimes(raw, threshold=THRESHOLD)
    log.info("Regime summary %s", RESULTS["regime_summary"])
    log.info("Cross-regime comparison %s", RESULTS["compare_regimes"])
persist()
if unknown:
    raise SystemExit("Unknown regime records in the input pull")
del raw

with threadpool_limits(limits=JOBS, user_api="blas"):
    for regime in (Regime.CURATED, Regime.SCREEN):
        run_task(regime, regimes[regime])
RESULTS["elapsed_seconds"] = round(time.perf_counter() - RUN_STARTED, 2)
persist()
log.info("Completed in %.2f h; wrote %s", RESULTS["elapsed_seconds"] / 3600, OUT / "results.json")
