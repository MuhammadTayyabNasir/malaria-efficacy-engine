"""Second study through the framework: Mycobacterium tuberculosis.

This kernel exists to answer one question. The supervisor asked for a framework rather
than a malaria predictor; `src/dse/` was reshaped so that a disease is a settings file.
The claim is only worth something if a disease the engine was NOT built around runs
through it without the engine changing.

So read the length of the modelling section below. It is short on purpose. Everything
that makes this run about tuberculosis lives in `dse.studies.tuberculosis`, and this
file does not mention an organism, a threshold or an endpoint anywhere. If that section
had to grow, the framework claim would be weaker, and the honest thing would be to say
so.

Why this runs on Kaggle rather than locally: the ChEMBL pull from the development
laptop was measured at 2/3 success with 1000-record pages, 3/3 at 200-record pages but
taking 7,345 seconds, and a hard DNS failure at 50. That is a broken link to EBI, not a
slow one. The malaria pull was always run here for the same reason.
"""

from __future__ import annotations

import json
import logging
import os
import re
import subprocess
import sys
import time
from pathlib import Path

logging.basicConfig(level=logging.INFO, format="%(asctime)s  %(message)s", datefmt="%H:%M:%S")
log = logging.getLogger("tb")

OUT = Path("/kaggle/working")
REPO = "https://github.com/MuhammadTayyabNasir/malaria-efficacy-engine.git"
REVISION = "24d6a22788c11501c687e95879c59265830dcc1b"
CACHE = OUT / "tb-cache"
RESULTS = OUT / "results.json"
LIMIT_HOURS = 9.0
THREAD_CAP = 4

# ---------------------------------------------------------------------------
# Fail fast, before the install and before anything is downloaded.  A previous
# kernel died nineteen minutes in on a malformed constant; these checks cost
# milliseconds and the pull costs hours.
# ---------------------------------------------------------------------------
if not re.fullmatch(r"[0-9a-f]{40}", REVISION):
    raise SystemExit(f"REVISION must be a full 40-character commit sha, got {REVISION!r}")
if not REPO.startswith("https://") or not REPO.endswith(".git"):
    raise SystemExit(f"REPO must be an https git URL, got {REPO!r}")
if not OUT.is_dir():
    raise SystemExit(f"{OUT} is missing: this script expects the Kaggle working directory")
if LIMIT_HOURS <= 0:
    raise SystemExit("LIMIT_HOURS must be positive")

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, str(THREAD_CAP))

log.info("Installing project from %s@%s", REPO, REVISION)
subprocess.run(  # noqa: S603 - fixed argv, no shell
    [sys.executable, "-m", "pip", "install", "-q", f"git+{REPO}@{REVISION}", "xgboost", "lightgbm"],
    check=True,
)

import pandas as pd  # noqa: E402

from dse.pipeline.runner import Pipeline  # noqa: E402
from dse.studies.tuberculosis import STUDY  # noqa: E402

STARTED = time.time()
RESULT: dict[str, object] = {
    "study": STUDY.name,
    "project_revision": REVISION,
    "configuration": json.loads(STUDY.model_dump_json()),
    "framework_claim": {
        "question": "Does a disease the engine was not built around run without engine changes?",
        "engine_files_changed_for_this_study": 0,
        "study_file": "src/dse/studies/tuberculosis.py",
        "note": (
            "The malaria study and this one share every line of dse.pipeline. The two "
            "transport fixes that landed alongside this study were pre-existing "
            "reliability bugs in the ChEMBL adapter, not accommodations for "
            "tuberculosis, and they apply to malaria equally."
        ),
    },
    "stages": {},
    "status": "running",
}


def persist() -> None:
    """Write results atomically, so a timeout still leaves a readable file."""
    RESULT["elapsed_seconds"] = round(time.time() - STARTED, 1)
    tmp = RESULTS.with_suffix(".tmp")
    tmp.write_text(json.dumps(RESULT, indent=1, allow_nan=False, default=str), encoding="utf-8")
    tmp.replace(RESULTS)


def budget_left() -> float:
    return LIMIT_HOURS * 3600 - (time.time() - STARTED)


persist()

# ---------------------------------------------------------------------------
# The whole modelling section.  A disease, end to end, in three statements.
# ---------------------------------------------------------------------------
pipeline = Pipeline(STUDY, cache_dir=CACHE)
try:
    study_result = pipeline.run()
    RESULT["status"] = "complete"
except Exception as exc:  # the kernel must report a failure, not vanish
    RESULT["status"] = "failed"
    RESULT["error"] = {"type": type(exc).__name__, "message": str(exc)[:2000]}
    persist()
    log.exception("Pipeline failed")
    raise
# ---------------------------------------------------------------------------

for stage, record in study_result.stages.items():
    RESULT["stages"][stage] = {  # type: ignore[index]
        "rows_in": record.rows_in,
        "rows_out": record.rows_out,
        "seconds": round(record.elapsed_seconds, 1),
        "cached": record.cached,
        "config_hash": record.config_hash,
    }
    log.info(
        "%-10s in=%-8s out=%-8s %.1fs%s",
        stage,
        record.rows_in,
        record.rows_out,
        record.elapsed_seconds,
        " (cached)" if record.cached else "",
    )
persist()

cleaned = study_result.outputs.get("clean")
if cleaned is not None and isinstance(getattr(cleaned, "frame", None), pd.DataFrame):
    frame = cleaned.frame
    summary: dict[str, object] = {"molecules": len(frame)}
    if "standard_type" in frame:
        summary["endpoints"] = {
            str(k): int(v) for k, v in frame["standard_type"].value_counts().head(8).items()
        }
    for label in ("label", "is_active", "active"):
        if label in frame:
            summary["active_rate"] = round(float(frame[label].mean()), 4)
            break
    RESULT["cleaned"] = summary
    log.info("cleaned: %s", summary)
persist()

evaluation = study_result.evaluation
if evaluation is not None:
    scores: dict[str, object] = {}
    for (regime, protocol), model_scores in evaluation.scores.items():
        key = f"{regime or 'all'}/{protocol}"
        scores[key] = {
            "role": evaluation.roles.get(protocol),
            "models": {
                score.model: {
                    "metrics": {k: round(float(v), 6) for k, v in score.metrics.items()},
                    "thresholds": {
                        str(t): {k: round(float(v), 6) for k, v in at.items()}
                        for t, at in score.thresholds.items()
                    },
                    "intervals": score.intervals,
                }
                for score in model_scores
            },
        }
    RESULT["evaluation"] = {
        "scores": scores,
        "skipped": {f"{r}/{p}": m for (r, p), m in evaluation.skipped.items()},
    }

    # Ranking is restricted to reported protocols by the framework itself; asking for a
    # leakage reference raises.  Record which protocols were rankable rather than
    # assuming, so the constraint is visible in the output and not only in the code.
    rankable: dict[str, object] = {}
    for protocol in evaluation.roles:
        try:
            ranked = evaluation.rank(protocol, "roc_auc")
            rankable[protocol] = [s.model for s in ranked]
        except ValueError as exc:
            rankable[protocol] = f"refused: {exc}"
    RESULT["ranking"] = {"role_by_protocol": dict(evaluation.roles), "rank_calls": rankable}

RESULT["budget_seconds_left"] = round(budget_left(), 1)
persist()
log.info("Done in %.1f min; results at %s", (time.time() - STARTED) / 60, RESULTS)
