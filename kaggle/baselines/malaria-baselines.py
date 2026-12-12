"""Phase 3 baselines: honest numbers on the recovered dataset, under four protocols.

Why this run exists
-------------------
Every model number this project has ever quoted is superseded, including the 0.808 AUC
in the phase-1 notes.  Two separate biases were removed since it was measured:

*   Censored results were deleted (``drop_censored``), removing bounded "did not work"
    records -- overwhelmingly the inactives.
*   Far larger: the pull filtered on ``pchembl_value`` being present.  ChEMBL does not
    populate that field for most high-throughput ``Potency`` readouts, so the filter
    deleted **306,781 usable exact measurements** out of 410,250 records.  That deleted
    population is 8.7% active; the kept one is 57.6%.

The dataset is consequently 249,888 molecules at a **17.6% positive rate**, not 42,507
at 63.7%.  A model is not comparable to the old figure in any direction: the task is
harder (far more imbalanced) and the data is six times larger.

What this measures, and what it refuses to measure
--------------------------------------------------
Four splitting protocols, because they answer different questions and differ by a lot:

====================== =========================================================
``random``             Optimistic. Reported only as a leakage reference -- the gap
                       between it and ``scaffold`` *is* the leakage estimate.
``scaffold``           Bemis-Murcko. The standard cheminformatics protocol.
``assay_group``        Groups compounds sharing an assay. Matters because the
                       measured assay ICC(1) is 0.466: most potency variance is
                       explained by which assay a record came from.
``scaffold_assay``     Both at once. The strictest, and **degenerate on this
                       data**: one connected component holds 73.1% of molecules,
                       so it must take the training fold and the held-out folds
                       are leftovers. Reported, flagged, never a headline.
====================== =========================================================

The headline is the **strictest non-degenerate protocol**, not the best number.

Reported with the dataset split two ways -- all endpoints, and curated endpoints only
(dropping ``Potency``) -- because the recovered records are a different experimental
regime from the curated IC50 literature and pooling them silently would hide that.

Metrics are AUC and **average precision**, with bootstrap confidence intervals.  At a
17.6% positive rate AUC alone flatters a model badly; average precision is the one that
moves when a model is merely predicting the majority class.  A majority-class baseline
is fitted alongside so there is always something to beat.

Deliberately NOT done here
--------------------------
*   No cross-protocol significance test.  DeLong compares two models on ONE test set;
    the protocols have different test sets, so a paired test across them would be
    meaningless.  Cross-protocol numbers are reported as independent estimates with
    their own intervals.
*   No GPU.  Not requested and not needed: these are linear and tree models.
*   No threshold tuning against the test fold.

Design notes
------------
*   **Reuses the phase-2 raw pull** via ``kernel_sources`` rather than re-downloading
    410,250 records.  The download took 3,163 s; repeating it would burn a quota slot
    to obtain bytes that already exist.
*   **Dependencies first**, before any heavy work.  The phase-1 kernel spent 697 s
    downloading and then died on ``import rdkit``.
*   **Persist after every protocol**, so a timeout costs one protocol rather than all.
*   **Reuses the library** for cleaning, splitting and features.  A second copy of the
    censoring arithmetic or the union-find grouping here would drift from the tested one.
"""

from __future__ import annotations

import json
import logging
import subprocess
import sys
import time
from pathlib import Path

logging.basicConfig(level=logging.INFO, format="%(asctime)s  %(message)s", datefmt="%H:%M:%S")
log = logging.getLogger("baselines")

OUT = Path("/kaggle/working")
REPO = "https://github.com/MuhammadTayyabNasir/malaria-efficacy-engine.git"
BRANCH = "feat/engine-foundation"
THRESHOLD = 6.0
SEED = 42

#: Train / validation / test. ``grouped_split`` requires all three.
#:
#: The validation fold is built and then deliberately left UNTOUCHED by this script.
#: Nothing here tunes a hyperparameter, so using it would only inflate the training
#: set at the cost of having no set left that has never been reported on. Keeping it
#: clean is what makes later model selection honest.
FRACTIONS = (0.8, 0.1, 0.1)
N_BOOTSTRAP = 1000
FP_BITS = 2048
FP_RADIUS = 2

RESULTS: dict[str, object] = {}

# Fail fast on the split configuration, BEFORE the library install, the 410,250-row
# load and the 15 minutes of standardisation.  The first run of this kernel passed a
# 2-tuple to grouped_split, which validates its fractions and raised -- correctly, but
# 19 minutes in, after all the expensive work was already done and discarded.  The
# module docstring claims everything that can fail fast is made to, so it should.
if len(FRACTIONS) != 3 or abs(sum(FRACTIONS) - 1.0) > 1e-9:
    raise SystemExit(f"FRACTIONS must be a 3-tuple summing to 1.0, got {FRACTIONS}")


def persist() -> None:
    """Write results after every stage; a timeout must not cost everything."""
    (OUT / "baseline_results.json").write_text(json.dumps(RESULTS, indent=2, default=str))


# ---------------------------------------------------------------------------------
# Dependencies first
# ---------------------------------------------------------------------------------

log.info("installing the project library from %s@%s ...", REPO, BRANCH)
started = time.time()
subprocess.run(  # noqa: S603 - fixed argv, no shell
    [sys.executable, "-m", "pip", "install", "-q", f"git+{REPO}@{BRANCH}"],
    check=True,
)
log.info("installed in %.1f s", time.time() - started)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from sklearn.dummy import DummyClassifier  # noqa: E402
from sklearn.ensemble import RandomForestClassifier  # noqa: E402
from sklearn.linear_model import LogisticRegression  # noqa: E402
from sklearn.metrics import average_precision_score, roc_auc_score  # noqa: E402

from dse.contracts.schemas import RawBioactivitySchema  # noqa: E402
from dse.features.molecular import murcko_scaffold  # noqa: E402
from dse.ingest.clean import CleaningConfig, clean_bioactivity  # noqa: E402
from dse.splits.grouped import (  # noqa: E402
    InfeasibleGroupingError,
    assay_components,
    grouped_split,
)

log.info("imports fine; rdkit and sklearn are present")

# ---------------------------------------------------------------------------------
# Locate the phase-2 raw pull
# ---------------------------------------------------------------------------------

candidates = sorted(Path("/kaggle/input").rglob("chembl_pf_raw_with_censored.parquet"))
if not candidates:
    raise SystemExit(
        "The phase-2 raw pull is not attached. Add the kernel output of "
        "justtayyab/malaria-chembl-censored-recovery as a source."
    )
raw = pd.read_parquet(candidates[0])
log.info("loaded %d raw records from %s", len(raw), candidates[0])
RESULTS["input"] = {"path": str(candidates[0]), "records": len(raw)}
persist()


def fingerprints(smiles: list[str]) -> np.ndarray:
    """ECFP4 as a dense uint8 matrix."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem import rdFingerprintGenerator

    RDLogger.DisableLog("rdApp.*")
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=FP_RADIUS, fpSize=FP_BITS)
    out = np.zeros((len(smiles), FP_BITS), dtype=np.uint8)
    for row, smi in enumerate(smiles):
        mol = Chem.MolFromSmiles(smi)
        if mol is not None:
            out[row] = generator.GetFingerprintAsNumPy(mol)
    return out


def bootstrap_interval(
    y_true: np.ndarray, scores: np.ndarray, metric, *, seed: int = SEED
) -> dict[str, float]:
    """Percentile bootstrap over the test set.

    Resamples that happen to contain one class only are skipped rather than counted as
    zero: a degenerate resample carries no information about the metric, and scoring it
    as 0.0 would drag the lower bound down for a reason that has nothing to do with the
    model.
    """
    rng = np.random.default_rng(seed)
    point = float(metric(y_true, scores))
    draws: list[float] = []
    n = len(y_true)
    for _ in range(N_BOOTSTRAP):
        idx = rng.integers(0, n, n)
        if len(np.unique(y_true[idx])) < 2:
            continue
        draws.append(float(metric(y_true[idx], scores[idx])))
    if not draws:
        return {"point": point, "lo": float("nan"), "hi": float("nan"), "n_draws": 0}
    return {
        "point": point,
        "lo": float(np.percentile(draws, 2.5)),
        "hi": float(np.percentile(draws, 97.5)),
        "n_draws": len(draws),
    }


def models() -> dict[str, object]:
    """The baselines, each with class_weight balanced where it is available.

    At a 17.6% positive rate an unweighted fit can score well on AUC while predicting
    almost nothing positive, so the majority-class dummy is fitted too: it is the floor
    any real result has to clear on average precision.
    """
    return {
        "majority_class": DummyClassifier(strategy="prior"),
        "logistic": LogisticRegression(
            max_iter=2000, class_weight="balanced", random_state=SEED
        ),
        "random_forest": RandomForestClassifier(
            n_estimators=500,
            min_samples_leaf=2,
            class_weight="balanced_subsample",
            n_jobs=-1,
            random_state=SEED,
        ),
    }


def evaluate(
    features: np.ndarray, labels: np.ndarray, split: dict[str, np.ndarray]
) -> dict[str, object]:
    out: dict[str, object] = {}
    train, test = split["train"], split["test"]
    for name, model in models().items():
        begun = time.time()
        model.fit(features[train], labels[train])
        scores = model.predict_proba(features[test])[:, 1]
        out[name] = {
            "roc_auc": bootstrap_interval(labels[test], scores, roc_auc_score),
            "average_precision": bootstrap_interval(
                labels[test], scores, average_precision_score
            ),
            "fit_seconds": round(time.time() - begun, 1),
        }
        log.info(
            "    %-14s AUC %.4f [%.4f, %.4f]  AP %.4f  (%.0fs)",
            name,
            out[name]["roc_auc"]["point"],
            out[name]["roc_auc"]["lo"],
            out[name]["roc_auc"]["hi"],
            out[name]["average_precision"]["point"],
            out[name]["fit_seconds"],
        )
    return out


def build_splits(clean: pd.DataFrame, scaffolds: list[str]) -> dict[str, object]:
    """One split per protocol, each with the geometry that makes it interpretable."""
    n = len(clean)
    rng = np.random.default_rng(SEED)
    built: dict[str, object] = {}

    order = rng.permutation(n)
    train_cut = int(FRACTIONS[0] * n)
    valid_cut = int((FRACTIONS[0] + FRACTIONS[1]) * n)
    built["random"] = {
        "train": order[:train_cut],
        "test": order[valid_cut:],
        "geometry": {"n_groups": n, "largest_group_fraction": 1 / n, "degenerate": False},
    }

    assays = clean["primary_assay_id"].fillna("__none__").astype(str).to_numpy()
    protocols = {
        "scaffold": np.asarray(pd.factorize(pd.Series(scaffolds))[0]),
        "assay_group": assay_components(assays),
        "scaffold_assay": assay_components(assays, extra_keys=scaffolds),
    }
    for name, groups in protocols.items():
        try:
            result = grouped_split(groups, fractions=FRACTIONS, seed=SEED, strategy=name)
        except InfeasibleGroupingError as exc:
            log.warning("  %s: INFEASIBLE -- %s", name, exc)
            built[name] = {"infeasible": str(exc)}
            continue
        built[name] = {
            "train": np.asarray(result.folds[0]),
            "test": np.asarray(result.folds[2]),
            "geometry": {
                "n_groups": int(result.n_groups),
                "group_overlap": int(result.group_overlap),
                "largest_group_fraction": round(float(result.largest_group_fraction), 4),
                "degenerate": bool(result.grouping_is_degenerate),
            },
        }
        log.info("  %s: %s", name, built[name]["geometry"])
    return built


def run_view(name: str, frame: pd.DataFrame, config: CleaningConfig) -> None:
    """Clean, split and fit one view of the data, recording everything measured."""
    log.info("=== view: %s ===", name)
    clean, report = clean_bioactivity(frame, disease_key="malaria_pf", config=config)
    view: dict[str, object] = {
        "molecules": len(clean),
        "positive_rate": round(float(clean["activity_label"].mean()), 4),
        "rows_in": report.rows_in,
        "rows_unaccounted": report.rows_unaccounted,
        "pchembl_derived_from_value": report.pchembl_derived_from_value,
        "endpoint_mix": {
            str(k): int(v) for k, v in clean["standard_type"].value_counts().head(8).items()
        },
    }
    log.info(
        "  %d molecules, %.4f positive, %d rows unaccounted",
        len(clean),
        view["positive_rate"],
        report.rows_unaccounted,
    )
    RESULTS[name] = view
    persist()

    log.info("  computing scaffolds ...")
    computed = [murcko_scaffold(s) for s in clean["canonical_smiles"]]
    failures = sum(1 for s in computed if s is None)
    # "" is the acyclic sentinel and None is a failure.  Collapsing them would turn a
    # failure into a leak-free singleton, which is why they are kept apart.
    view["scaffold_failures"] = failures
    scaffolds = [s if s is not None else f"__failed_{i}" for i, s in enumerate(computed)]

    log.info("  computing fingerprints ...")
    features = fingerprints(clean["canonical_smiles"].tolist())
    labels = clean["activity_label"].to_numpy().astype(int)

    log.info("  building splits ...")
    splits = build_splits(clean, scaffolds)

    view["protocols"] = {}
    for protocol, split in splits.items():
        if "infeasible" in split:
            view["protocols"][protocol] = split
            persist()
            continue
        test_labels = labels[split["test"]]
        log.info(
            "  protocol %s: train %d / test %d, test positive rate %.4f",
            protocol,
            len(split["train"]),
            len(split["test"]),
            float(test_labels.mean()),
        )
        view["protocols"][protocol] = {
            "geometry": split["geometry"],
            "n_train": len(split["train"]),
            "n_test": len(split["test"]),
            "test_positive_rate": round(float(test_labels.mean()), 4),
            "models": evaluate(features, labels, split),
        }
        persist()


frame = RawBioactivitySchema.validate(raw.reset_index(drop=True))

run_view("all_endpoints", frame, CleaningConfig(activity_threshold=THRESHOLD))

curated = frame[frame["standard_type"] != "Potency"].reset_index(drop=True)
log.info("curated endpoints only: %d -> %d records", len(frame), len(curated))
run_view("curated_endpoints", curated, CleaningConfig(activity_threshold=THRESHOLD))

run_view(
    "phase1_reproduction",
    frame,
    CleaningConfig(activity_threshold=THRESHOLD, recover_exact_pchembl=False),
)

RESULTS["note"] = (
    "The headline is the strictest NON-DEGENERATE protocol. scaffold_assay is "
    "degenerate on this data (one component holds ~73% of molecules) and is reported "
    "for completeness only. random is a leakage reference: the gap between it and "
    "scaffold is the leakage estimate, not a result. No cross-protocol significance "
    "test is computed, because the protocols have different test sets."
)
persist()
log.info("done; wrote %s", OUT / "baseline_results.json")
