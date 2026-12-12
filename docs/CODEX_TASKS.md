# Tasks ready to hand to Codex

Each brief is self-contained: files, acceptance criteria, and the gates that must pass.
They are chosen to touch **disjoint files**, so several can run at once without
conflicting.

**Repo:** `MuhammadTayyabNasir/malaria-efficacy-engine`, branch `feat/engine-foundation`.

**Gates every task must pass.** CI runs exactly these, and note that CI gates on `black`,
*not* `ruff format` — the two disagree and that has already broken one build:

```
python -m ruff check .
python -m black --check src tests scripts/quality
python -m mypy src scripts/quality
python scripts/quality/dfg_coverage.py    # must exit 0
python -m pytest -q                       # coverage floor is 85%
python scripts/smoke.py                   # must end "SMOKE PASSED"
```

CI also runs the suite once with **RDKit uninstalled**, to prove the core imports without
the chemistry stack. Any test that needs RDKit must `pytest.importorskip("rdkit", ...)` so
it skips rather than fails in that run. This has already caught two tasks.

When several agents share one checkout, each must run `black`, `ruff` and `pytest` **only
on its own files**, or it will reformat another agent's half-finished work.

---

## Completed

| Task | Outcome |
|---|---|
| Mocked-transport suite for `dse.ingest.chembl` | 21% → 98% coverage, and it found a real bug: the organism guard was verifying `assay_organism`, a column the endpoint never filters on |
| Mass-concentration bound conversion | unconvertible censored records 502 → 14; the 14 remaining are 13 per-well doses and one zero |
| Row-accounting completeness | `rows_unaccounted` 7,301 → 0 on the full pull |

## In progress

| Task | Files |
|---|---|
| Virtual-screening metrics module | `src/dse/eval/` |
| ECFP4 counts + RDKit 2D descriptors | `src/dse/features/descriptors.py` |
| Regime separation | `src/dse/ingest/regimes.py` |

---

## Context a fresh session will not have, and must not get wrong

**The dataset is two datasets.** The *P. falciparum* pull is 410,250 records over 6,363
assays, but 302,506 of those records come from four assays sharing one ChEMBL document
(`CHEMBL1201862`) — a single qHTS campaign for *delayed death inhibitors of the malarial
parasite plastid*. "Delayed death" is the apicoplast phenotype, one specific mechanism, not
general antiplasmodial potency. **79.2% of molecules are measured only by that campaign**,
and only 1,650 bridge the two regimes.

Measured cost of pooling, on the 1,442 molecules with an exact value in both: mean bias
+0.137 log units, Kendall tau **0.398**, binary agreement at a pChEMBL 6.0 cut **73.2%**.
The magnitudes agree better than two literature measurements of the same compound do; the
*ranking* agrees worse. Virtual screening is a ranking task.

So: **the headline task is the curated subset** — 56,219 molecules over 6,359 assays (before cleaning). The
screening campaign is a separate, separately named task. Never report one pooled number as
"antimalarial efficacy". `standard_type != "Potency"` selects the curated regime exactly
(verified: zero contamination in either direction).

**Every model number in `docs/FINDINGS_PHASE1.md` is superseded, including the 0.808 AUC.**
Do not treat any of them as a baseline to beat. The dataset they were measured on no longer
exists. `docs/FINDINGS_PHASE2.md` carries the corrected figures and the reasoning.

**Other standing facts.** Assay ICC(1) is 0.466, so assay provenance is a serious
confounder and any split ignoring it leaks. `scaffold_assay_group` splitting is degenerate
— one component holds 73.1% of molecules, which is that campaign — so its number is
reported and flagged, never quoted as a headline. Pooled replicate SD is 0.4533 log units.
GPU use requires the repo owner's explicit permission; CPU and TPU are free to use.

**What the literature says, so nobody reaches for the fashionable option.** At this scale
and under scaffold splits, count-based ECFP plus RDKit 2D descriptors into gradient
boosting is the baseline to beat: XGBoost on that representation "dominated on virtually
all" of 64 benchmark sets (Sieben & Zimmermann, arXiv 2610.18651), and across 25 datasets
ECFP counts beat 24 of 25 pretrained molecular embeddings with only one significantly
better (Praski et al., arXiv 2508.06199). Chemprop D-MPNN with appended RDKit features is
the one learned model with a credible case. Do not prioritise ChemBERTa, MoLFormer,
Uni-Mol or GROVER without evidence measured on **this** data.

**Do not report ROC-AUC alone.** Deng et al. (Nature Communications 14:6395) show models at
ROC-AUC ≈ 0.80 whose best positive predictive value is below 0.25. Report average precision
and early-recognition metrics as well. DeLong's test compares two models on **one** test
set and is invalid across protocols with different test sets — an earlier write-up in this
repo made exactly that error.
