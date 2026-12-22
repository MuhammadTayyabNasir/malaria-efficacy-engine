# Roadmap, and an honest estimate of how much is left

*Written 18 December 2026, in answer to a direct question: is this project so small that
it finishes as soon as it starts?*

## The short answer: no, and the feeling is worth explaining

The project feels finished because **the part that is done is the part nobody sees**.
Data pipelines, test suites, CI gates and a plugin architecture are invisible when they
work. The parts that *look* like a project — a model that beats the state of the art, a
screen you can show someone, an explanation of why a molecule was picked — are almost
entirely unbuilt.

A fair estimate: **roughly 35–40% complete**, and the remaining 60% is the visible
60%.

Three concrete things prove the project is not near its end:

1. **`src/dse/explain/` is an empty file.** Explainability — saying *why* a molecule
   scored well — does not exist. For a health application that is not a feature, it is a
   requirement.
2. **The framework has exactly one study.** Until a second disease runs through it, "I
   built a framework" is a claim, not a demonstration. This is precisely what the
   supervisor will probe.
3. **There is no interface.** MalariaFlow, our closest comparison, ships a web platform
   where you paste a molecule and get a prediction. We have a JSON file.

## What is actually done

| Area | State | Evidence |
|---|---|---|
| Data ingest and curation | **Done** | 410,250 records; 306,889 potencies recovered; `rows_unaccounted == 0` |
| Regime discovery | **Done** | Two tasks separated and measured; D-02 |
| Molecular features | **Done** | 2,265 features; benchmarked at 433 s per 10k molecules |
| Splitting | **Done** | Four protocols, roles enforced in code |
| Metrics and uncertainty | **Done** | 12 metrics; cluster bootstrap verified at 7.22× widening |
| Framework layer | **Done** | 66-line study file; no-hardcoding test passes |
| Baseline models | **Done** | 4 models × 4 protocols × 2 tasks; 0.827 AUROC headline |
| Quality infrastructure | **Done** | 797 tests, 14 CI checks, SonarCloud gate green at 96.8% |
| Literature position | **Done** | Prior art mapped; MalariaFlow comparison settled (D-07) |
| **Everything below** | **Not started** | |

## Phase 4 — Prove the framework *(next)*

Run a second disease end to end, changing only a study file. Tuberculosis is the natural
pick: same source (ChEMBL), same molecule type, different organism, so every seam is
exercised without new plumbing.

**Done when:** a second `StudyConfig` produces a full result set with no edit to
`src/dse/pipeline/`. If an edit *is* needed, that is a finding worth reporting honestly
— it locates the seam that was put in the wrong place.

**Why first:** it is the supervisor's actual question, and it is cheap because the
machinery exists.

## Phase 5 — Validate against what actually happened

Full design in [`docs/VALIDATION_DESIGN.md`](VALIDATION_DESIGN.md). Train on data
published **up to 2010 only**, then score molecules that appeared from 2011 onward, and
check the answers against history — including ChEMBL's own `max_phase`, which records
how far each molecule actually got in clinical development.

Feasibility is confirmed against the live API: 104,377 activities to 2010 and 569,716
from 2011, and the post-2010 clinical antimalarials are present with their phase
attached (tafenoquine phase 4, cipargamin, ganaplacide, artefenomel, cabamiquine).

This **replaces** the narrower known-drugs holdout previously planned here, which is the
same instinct with less information.

**Why it matters:** it is a simulation of actually doing drug discovery, and the answers
genuinely did not exist when the training data was written. It is also the one result a
non-specialist can check by reading drug names. Benchmark: MAIP achieved ~7× better than
random hit rate when tested prospectively in a lab.

**Known limits, to be reported with the result:** ChEMBL's year is a publication date,
not a design date, so this approximates a prospective test rather than being one; the
qHTS campaign has no date at all, so this runs on the curated task only; and clinical
advancement depends on safety, pharmacokinetics and funding, not potency alone.

## Phase 6 — Beat the baseline

Per D-09, from representation rather than a different learner. In order: a
graph/fingerprint hybrid (FP-GNN); explicit assay-heterogeneity modelling; interval
treatment of censored records.

**The one place the GPU grant pays.** Featurisation and tree training are CPU-bound;
graph networks are not.

**Done when:** a model beats 0.827 on the *scaffold* split with non-overlapping
confidence intervals. Overlapping intervals mean no improvement, however pretty the
point estimate — the project has already committed to that standard and must not quietly
abandon it when it is inconvenient.

## Phase 7 — Know when not to answer

An applicability domain: for a molecule unlike anything in training, the honest output
is *"I don't know"*, not a confident number.

Note the trap found in MalariaFlow (D-07): they tune their domain threshold **on the
test set**. Ours must be fixed on training data alone.

Also here: per-prediction uncertainty, and calibration — if the model says 70%, roughly
70% of such molecules should work.

**Why it matters:** this is health. A confident wrong answer is worse than no answer.

## Phase 8 — Explain the prediction

`src/dse/explain/` is currently empty. A chemist will not act on a score; they act on
*which part of the molecule drove it*.

For fingerprints this is tractable — SHAP over feature contributions maps back to
specific substructures.

## Phase 9 — Make it usable

A minimal interface: paste a molecule, get a score, its uncertainty, whether it falls
inside the applicability domain, and the substructures that drove it.

This is also where the **prioritisation layer** belongs (D-08): WHO data answering
*"where does this matter, and which resistance patterns dominate there"* — honestly
labelled as a deployment-context layer, never as validation of the chemistry.

## Phase 10 — Write it up

The report, and the paper as its byproduct. `docs/paper/OUTLINE.md` already maps paper
sections to FYP chapters so the writing is not done twice.

## Debts, carried openly

- **Pairing reconciliation.** The module reports 1,442 paired molecules; an independent
  reconstruction found 169. Unexplained. A paper claim rests on it.
- **Papyrus.** A 60M-datapoint curated resource. Does its curation separate assay
  regimes? If yes, part of our contribution is already published. If no, it shares the
  defect and that strengthens the finding. Either answer is worth having.
- **Few-shot bioactivity under assay heterogeneity** (arXiv 2026) — unread; ChemRxiv
  returned 403.
- **Exposed Google OAuth credentials** — still need rotating; independent of the repo.

## Sequencing, if time is short

Phases 4 and 5 are the two that change what a supervisor thinks of the project, and both
are cheap because the machinery exists. Phase 7 is the one that makes it defensible as a
*health* application. Phases 6, 8 and 9 are where the remaining effort goes if there is
time; phase 10 is not optional.
