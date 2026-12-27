"""Phase 2 acquisition: pull ChEMBL *including* censored measurements.

Why this run exists
-------------------
The phase-1 pull asked ChEMBL for ``pchembl_value__isnull=false``.  That looks like a
quality filter and is in fact the largest source of bias in this project.  ChEMBL
computes ``pchembl_value`` only for exact measurements, so the filter silently removed
every bounded result -- every "IC50 > 10 uM, did not work" -- and bounded results are
overwhelmingly the *inactive* compounds.  Phase 1 consequently measured a dataset that
was 63.7% active with ``standard_relation`` 100% ``=``, which is not what antimalarial
screening looks like; it is what the filter left behind.

This script re-acquires the same organism without that filter and characterises what
comes back.  It does not model: the point is to establish how many inactives were
missing and whether their bounds are decisive enough to label.

Design
------
*   **Dependencies first.**  The phase-1 kernel spent 697 seconds downloading and then
    died on ``import rdkit``, wasting a quota slot.  Everything that can fail fast is
    made to fail fast, before any network work.
*   **Persist before analysing.**  The raw frame is written to ``/kaggle/working``
    immediately after download.  A crash in characterisation must never cost the pull.
*   **Reuse the library, do not re-implement it.**  The censoring arithmetic is subtle
    (the inequality flips across the logarithm) and a second copy here would drift from
    the tested one.  The repository is public, so it installs with pip and this kernel
    exercises the same code path the pipeline uses.
"""

from __future__ import annotations

import json
import logging
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

logging.basicConfig(level=logging.INFO, format="%(asctime)s  %(message)s", datefmt="%H:%M:%S")
log = logging.getLogger("censored")

OUT = Path("/kaggle/working")
ORGANISM = "Plasmodium falciparum"
REPO = "https://github.com/MuhammadTayyabNasir/malaria-efficacy-engine.git"
BRANCH = "feat/engine-foundation"
THRESHOLD = 6.0


def run(*args: str) -> None:
    log.info("$ %s", " ".join(args))
    subprocess.run(args, check=True)  # noqa: S603 - fixed argv, no shell


def ensure_dependencies() -> None:
    """Install everything up front so a missing wheel costs seconds, not a quota slot."""
    for spec, module in [("rdkit", "rdkit"), ("pyarrow", "pyarrow"), ("pandera", "pandera")]:
        try:
            __import__(module)
        except ImportError:
            run(sys.executable, "-m", "pip", "install", "-q", spec)

    try:
        import dse
    except ImportError:
        # Public repository, so no credentials are needed or wanted here.
        run(sys.executable, "-m", "pip", "install", "-q", f"git+{REPO}@{BRANCH}")

    import dse

    log.info("dse installed from %s", getattr(dse, "__file__", "?"))


ensure_dependencies()

import pandas as pd  # noqa: E402

from dse.contracts.schemas import RAW_SMILES_MAX_LEN  # noqa: E402
from dse.ingest.censoring import (  # noqa: E402
    CensoredOutcome,
    derive_censored_labels,
    summarise_outcomes,
)
from dse.ingest.chembl import fetch_bioactivity  # noqa: E402
from dse.ingest.clean import CensoredHandling, CleaningConfig, clean_bioactivity  # noqa: E402

RESULTS: dict[str, object] = {
    "organism": ORGANISM,
    "threshold": THRESHOLD,
    "raw_smiles_max_len": RAW_SMILES_MAX_LEN,
}

# --------------------------------------------------------------------------------------
# 1. Acquire, without the pChEMBL filter
# --------------------------------------------------------------------------------------

log.info("downloading %s activities WITHOUT the pchembl_value filter ...", ORGANISM)
t0 = time.time()
raw = fetch_bioactivity(target_organism=ORGANISM, require_pchembl=False)
elapsed = time.time() - t0
log.info("downloaded %d records in %.0fs", len(raw), elapsed)

raw_path = OUT / "chembl_pf_raw_with_censored.parquet"
raw.to_parquet(raw_path, index=False)
log.info("persisted raw frame to %s (%.1f MB)", raw_path, raw_path.stat().st_size / 1e6)

RESULTS["acquisition"] = {
    "records": len(raw),
    "download_seconds": round(elapsed, 1),
    "molecules": int(raw["molecule_id"].nunique()),
    "assays": int(raw["assay_id"].nunique()),
    "phase1_records_with_filter": 81387,
    "extra_records_recovered": len(raw) - 81387,
}
log.info("Q1 acquisition: %s", RESULTS["acquisition"])

# --------------------------------------------------------------------------------------
# 2. What the filter had been hiding
# --------------------------------------------------------------------------------------

relations = raw["standard_relation"].fillna("(null)").value_counts()
RESULTS["relation_distribution"] = {str(k): int(v) for k, v in relations.items()}
log.info("Q2 relations: %s", RESULTS["relation_distribution"])

has_pchembl = raw["pchembl_value"].notna()
censored_mask = ~raw["standard_relation"].fillna("=").astype(str).str.strip().isin(["=", ""])
RESULTS["coverage"] = {
    "with_pchembl": int(has_pchembl.sum()),
    "without_pchembl": int((~has_pchembl).sum()),
    "censored_relation": int(censored_mask.sum()),
    "censored_and_lacking_pchembl": int((censored_mask & ~has_pchembl).sum()),
    "note": (
        "censored_and_lacking_pchembl is the population the phase-1 filter deleted. "
        "If it is large and mostly upper bounds, the phase-1 class balance was an "
        "artefact of the query, not a property of antimalarial chemistry."
    ),
}
log.info("Q2 coverage: %s", RESULTS["coverage"])

units = raw.loc[censored_mask, "standard_units"].fillna("(null)").value_counts()
RESULTS["censored_units"] = {str(k): int(v) for k, v in units.head(15).items()}

# --------------------------------------------------------------------------------------
# 3. How many bounds are actually decisive?
# --------------------------------------------------------------------------------------

verdicts = derive_censored_labels(raw, threshold=THRESHOLD)
summary = summarise_outcomes(verdicts)
RESULTS["censoring_outcomes"] = summary
usable = summary[str(CensoredOutcome.INACTIVE)] + summary[str(CensoredOutcome.ACTIVE)]
RESULTS["censoring_yield"] = {
    "decisive_bounds": usable,
    "indeterminate": summary[str(CensoredOutcome.INDETERMINATE)],
    "unconvertible_units": summary[str(CensoredOutcome.UNCONVERTIBLE_UNITS)],
    "share_of_censored_that_is_decisive": (
        usable / int(censored_mask.sum()) if int(censored_mask.sum()) else 0.0
    ),
}
log.info("Q3 censoring yield: %s", RESULTS["censoring_yield"])

# Threshold sensitivity of the recovery: a bound decisive at 6.0 may be indeterminate
# at 7.0, so the number of recoverable inactives is itself threshold-dependent.
sensitivity = {}
for threshold in (5.0, 5.5, 6.0, 6.5, 7.0):
    tally = summarise_outcomes(derive_censored_labels(raw, threshold=threshold))
    sensitivity[str(threshold)] = {
        "inactive": tally[str(CensoredOutcome.INACTIVE)],
        "active": tally[str(CensoredOutcome.ACTIVE)],
        "indeterminate": tally[str(CensoredOutcome.INDETERMINATE)],
    }
RESULTS["recovery_vs_threshold"] = sensitivity
log.info("Q3 recovery vs threshold: %s", sensitivity)

# --------------------------------------------------------------------------------------
# 4. The class balance, both ways
# --------------------------------------------------------------------------------------

log.info("cleaning with censored records RECOVERED ...")
recovered, recovered_report = clean_bioactivity(
    raw, disease_key="malaria_pf", config=CleaningConfig(activity_threshold=THRESHOLD)
)
log.info("cleaning with censored records DROPPED (phase-1 behaviour) ...")
dropped, dropped_report = clean_bioactivity(
    raw,
    disease_key="malaria_pf",
    config=CleaningConfig(activity_threshold=THRESHOLD, censored_handling=CensoredHandling.DROP),
)

RESULTS["class_balance_comparison"] = {
    "recovered": {
        "molecules": len(recovered),
        "positive_rate": float(recovered["activity_label"].mean()) if len(recovered) else 0.0,
        "from_bounds_only": recovered_report.molecules_from_censored_only,
        "retention_rate": recovered_report.retention_rate,
    },
    "dropped": {
        "molecules": len(dropped),
        "positive_rate": float(dropped["activity_label"].mean()) if len(dropped) else 0.0,
        "retention_rate": dropped_report.retention_rate,
    },
}
log.info("Q4 class balance: %s", RESULTS["class_balance_comparison"])

RESULTS["cleaning_report_recovered"] = recovered_report.model_dump()
RESULTS["cleaning_report_dropped"] = dropped_report.model_dump()

# Assay footprint, for the grouped split.
RESULTS["assay_footprint"] = {
    "molecules": len(recovered),
    "distinct_primary_assays": int(recovered["primary_assay_id"].nunique()),
    "molecules_in_multiple_assays": int((recovered["n_assays"] > 1).sum()),
    "max_assays_per_molecule": int(recovered["n_assays"].max()) if len(recovered) else 0,
}
log.info("Q5 assay footprint: %s", RESULTS["assay_footprint"])

# --------------------------------------------------------------------------------------
# 5. Persist
# --------------------------------------------------------------------------------------

recovered.to_parquet(OUT / "clean_with_censored.parquet", index=False)
dropped.to_parquet(OUT / "clean_without_censored.parquet", index=False)
(OUT / "censored_results.json").write_text(
    json.dumps(RESULTS, indent=2, sort_keys=True, default=str), encoding="utf-8"
)

assay_counts = Counter(raw["assay_id"].dropna())
pd.DataFrame(
    sorted(assay_counts.items(), key=lambda kv: -kv[1]), columns=["assay_id", "records"]
).to_csv(OUT / "assay_record_counts.csv", index=False)

log.info("done; wrote %s", sorted(p.name for p in OUT.glob("*")))
