# Malaria Efficacy Engine

A contract-driven data-science engine for predicting compound efficacy against a named
disease, instantiated first — and so far only — for **malaria (*Plasmodium falciparum*)**.

> **Corrected 31 December 2026.** This line previously read "A generic, contract-driven
> data-science engine for predicting compound efficacy **and safety**". Both words were
> overclaims and neither is deleted quietly. *Generic*: the framework property is
> machine-checked for `src/dse/pipeline/` only, and 15 of the 41 files under `src/dse/`
> carry malaria's vocabulary. *Safety*: `SafetyLabel` and `safety_probability` are declared
> in `contracts/schemas.py` and exercised by two test modules, and **nothing in `src/`
> constructs either** — there is no toxicity model, and no `Tox21`/`ClinTox` reference
> anywhere in the code. See [`docs/SCOPE.md`](docs/SCOPE.md) §1.

Final Year Project, Group 16 — Information Technology University of the Punjab.
Advisor: Dr. Usman Younis. Co-advisor: Dr. Farrukh Mahmood.

---

## What this is

The proposal's thesis is that existing QSAR/ADMET tools judge a molecule on its
chemistry alone, and that joining chemical evidence with **epidemiological context**
produces a prediction that is both scientifically grounded and usable by someone
deciding what to produce.

This repository implements that as a pipeline with typed contracts at every stage
boundary, so the data-flow graph is checkable and every claim is traceable to a
measurement.

**The join does not happen where the proposal assumed it would.** Epidemiological context
is only informative if the thing being predicted varies by place and time, and in-vitro
activity does not. So the two kinds of evidence are joined in a **decision layer**, over the
resistance mechanisms a therapy is exposed to — not in a feature matrix beside fingerprint
bits, where joining them was measured to narrow every bootstrap interval about tenfold and
to put the same compound in train and test at once.

```
  chemistry      ChEMBL ─► ingest ─► clean ─► featurise ─► split ─► model ─► evaluate
  (layer 1)      (audited)           (RDKit)                        │
                                                                    ╎ one score per compound,
                                                                    ╎ reported — not multiplied in
  mechanism      resistance-marker knowledge base ──────┐           ╎
  (layer 2)      (17 drugs, 18 sources, cited)          │           ╎
                                                        ├─ assemble ─►  decision  ─►  P(works)
  epidemiology   marker frequencies by region & allele ─┘              (layer 4)   |  refusal
  (layer 3)      WHO GHO incidence and trend                                       |  withheld
                 NASA POWER mosquito-pressure covariates
```

Layers 2 and 3 meet in [`dse.decision.assemble`](src/dse/decision/assemble.py), which turns a
drug's markers and their local allele frequencies into the genotype mixture Layer 4 decides
on — and refuses, rather than guessing, when the evidence will not support one. See
[`docs/LAYER3_WIRING.md`](docs/LAYER3_WIRING.md).

**Input:** one SMILES string + a disease key + a region code.

**Output:** this depends on which question is being asked, and the framework is required to
say which one.

- **Layer 1** returns the probability that the compound is potent against the parasite
  *in vitro* — benchmarked under four split protocols, useful as a triage filter, and not
  novel on its own.
- **Layer 4** returns the probability that a named therapy works in one region in one year,
  **or** a refusal, **or** a withheld verdict — each carrying the evidence it rests on. This
  is the contribution, and it rests on Layers 2 and 3.

No single number answers both. `PredictionResponse` in
[`src/dse/contracts/schemas.py`](src/dse/contracts/schemas.py) is the proposal's original
one-number output shape; it is declared and tested, **nothing constructs it**, and its shape
needs redesigning around those three outcomes rather than filling in.
[`docs/ARCHITECTURE_LAYERS.md`](docs/ARCHITECTURE_LAYERS.md) states what each layer may and
may not claim, and why Layer 1's output cannot be converted into a failure probability.

---

## Three things stated plainly

### 1. There is no Google architecture called "Elephant and Goldfish"

The nearest real work is Google Research's **Nested Learning / HOPE**
([research.google, Nov 2025](https://research.google/blog/introducing-nested-learning-a-new-ml-paradigm-for-continual-learning/)),
whose contribution is a *Continuum Memory System*: components that update at different
frequencies, so fast-moving information does not overwrite slow-moving structure.

That idea does map onto this problem. Chemistry is slow — the relationship between a
quinoline core and antimalarial activity does not change month to month. Epidemiology
is fast — incidence, trend and resistance move continuously, and WHO revises them
annually. A single model trained once on a frozen join cannot track the fast half
without retraining the slow half.

So a **dual-timescale fusion model** is implemented and named accordingly:

| Component | Role | Update cadence |
|---|---|---|
| *Elephant* | chemistry backbone — molecular representation, learned on the full corpus | rarely; expensive |
| *Goldfish* | epidemiology head — incidence, trend, resistance | frequently; cheap |
| Gated fusion | learned gate deciding how much context modulates the chemical prior | with the head |

**It is a candidate, not a conclusion.** It competes against the other families on the
same splits and seeds and ships only if it wins by a *paired* statistical test
([`statistics.py`](src/dse/evaluation/statistics.py): DeLong for same-test-set
comparisons, Nadeau–Bengio corrected t for repeated splits, Holm for multiplicity).
If it adds nothing over XGBoost on joined features, that is reported as the finding.

### 2. Published numbers are not comparable to ours, and the gap is measurable

The proposal's Table 4.4 cites ROC-AUC up to **0.973** for an antimalarial random
forest. That figure comes from a random 80/20 split. Public assay data is dense with
congeneric series, so a random split places near-identical analogues on both sides of
the boundary and scores the model on interpolation within a series it has already seen.

We therefore run **both splits and report the difference as a measured quantity**
(`q6_leakage_gap` in the reconnaissance output). The scaffold-split number is the
honest one, and it is the one the 0.80 target is set against.

### 3. Accuracy has a ceiling set by the data, and we measure it before promising anything

ChEMBL contains replicate measurements of the same molecule from different
laboratories. Where replicates disagree, the binary label at pChEMBL = 6 is partly
noise, and no model can predict noise. The reconnaissance run quantifies this —
pooled replicate standard deviation, and the fraction of molecules sitting within one
such deviation of the threshold — which bounds attainable accuracy from above.
Claiming a number above that bound would be claiming to have fitted noise.

---

## Where the work runs

| Stage | Where | Why |
|---|---|---|
| Bulk ChEMBL download, RDKit standardisation, descriptor computation | **Kaggle (CPU)** | ~81k records; Kaggle's bandwidth and 20 GB working storage beat a laptop |
| Model search, repeated-split evaluation | **Kaggle (CPU/TPU)** | GPU quota exhausted; tree models are CPU-bound anyway |
| Contracts, cleaning rules, splitters, statistics, tests, CI | **local + GitHub** | small, reviewable, version-controlled |
| What comes back | **aggregates only** | metrics, audit reports, scaffold statistics, model cards — never the raw table |

Reconnaissance notebook: [`kaggle/recon/`](kaggle/recon/).

---

## Install

```bash
python -m venv .venv && .venv/Scripts/activate      # Windows
pip install -e ".[dev]"
```

RDKit, XGBoost and SHAP come with the base install. Deep models are optional:

```bash
pip install -e ".[deep]"
```

## Ask it a question

```bash
dse "Artemether-lumefantrine" PK 2019 --phi-wild-type 0.311 --phi-marker 0.759 --phi-source predicted
```

Expect a refusal more often than a number, and read the label rather than the figure. The
command above withholds: lumefantrine's markers are graded `yet_to_be_validated` so only
artemether is modelled, and the `φ` supplied is predicted rather than observed. Both guards
are on by default and each has a flag that names what turning it off admits.

## Run the tests

```bash
pytest -q                     # unit + boundary + FSM + Markov + property
pytest -m boundary            # boundary-value analysis only
python scripts/quality/dfg_coverage.py src   # data-flow coverage
```

Coverage gate is **88% with branch coverage**, enforced in `pyproject.toml` and in CI. It is a
ratchet rather than a target: critical paths are tested first, and the number follows.

---

## Repository layout

```
src/dse/              the engine. `pipeline/` knows nothing about malaria and a test
                      enforces it; 15 of 41 files here do. See docs/SCOPE.md §1.
  contracts/          pydantic + pandera schemas; every stage boundary
  ingest/             ChEMBL, WHO GHO; cleaning with a full audit trail
  features/           RDKit descriptors, Morgan, MACCS, Murcko scaffolds
  splits/             scaffold / balanced / stratified splitters with leak detection
  models/             the model zoo
  evaluation/         metrics and inferential statistics
  decision/           layer 4: the answer, and the layer-2/3 join that feeds it
  mechanism/          layer 2: the curated resistance-marker knowledge base
  explain/            EMPTY STUB — no applicability domain, no per-prediction uncertainty
  pipeline/           stage orchestration as an explicit state machine
  cli.py              the `dse` command: layer 4's outcome for a therapy, region and year
src/malaria/          DEAD — superseded by src/dse/studies/malaria_falciparum.py
kaggle/               notebooks that run the heavy stages
tests/                unit, boundary, fsm, markov, property, integration
docs/                 SCM plan, test strategy, quality report
```

## Documentation

Start here. These four carry the project's standing state, and are updated as work
happens rather than written up afterwards:

- [`docs/SCOPE.md`](docs/SCOPE.md) — **what this framework covers, what it does not, and
  on what evidence**; read it before quoting any number from this repository
- [`docs/ARCHITECTURE_LAYERS.md`](docs/ARCHITECTURE_LAYERS.md) — the four layers, which
  three of them join, what each number is allowed to mean, and what is not built
- [`docs/LAYER3_WIRING.md`](docs/LAYER3_WIRING.md) — how Layer 3 reaches Layer 4, the one
  assumption it rests on, and the five things it refuses to guess
- [`docs/FRAMEWORK.md`](docs/FRAMEWORK.md) — how Layer 1's engine is built, and the four
  steps to add a second disease
- [`docs/DECISIONS.md`](docs/DECISIONS.md) — every decision that would be expensive to
  reverse, why it was made, and what evidence would change it
- [`docs/ROADMAP.md`](docs/ROADMAP.md) — what is left, phase by phase, with an honest
  completeness estimate and the debts carried openly

Binding rules and evidence:

- [`docs/EVALUATION_PROTOCOL.md`](docs/EVALUATION_PROTOCOL.md) — what may and may not be
  reported as a result
- [`docs/PRIOR_ART.md`](docs/PRIOR_ART.md) — the literature position, and what survives it
- [`docs/FINDINGS_PHASE2.md`](docs/FINDINGS_PHASE2.md) — measurements, including where a
  prediction was wrong
- [`docs/adr/`](docs/adr/) — architecture decision records

Process:

- [`docs/SCM_PLAN.md`](docs/SCM_PLAN.md) — configuration identification, control,
  status accounting and audit
- [`docs/TEST_STRATEGY.md`](docs/TEST_STRATEGY.md) — technique-to-requirement mapping
- [`docs/QUALITY.md`](docs/QUALITY.md) — SonarQube setup and quality gates

## Data sources and licences

| Source | Used for | Licence |
|---|---|---|
| ChEMBL | bioactivity, efficacy labels | CC BY-SA 3.0 |
| PubChem BioAssay | cross-checks | public domain |
| Tox21 / ClinTox | toxicity labels — **planned, not used**: no code in `src/` references either (31 Dec 2026) | MIT (MoleculeNet) |
| WHO Global Health Observatory | incidence, trend | CC BY-NC-SA 3.0 IGO |

Datasets are configuration items: versioned by SHA-256 manifest, not by committing
bytes. See `DatasetManifest`.

## Disclaimer

Predictions are computational estimates on public data. They do not replace a
laboratory assay and must not be the sole basis for any clinical or manufacturing
decision.

**This has no regulatory standing.** Where it and a national treatment guideline disagree,
**the guideline prevails immediately** and the discrepancy is a defect report against this
model, not against the guideline. Scope, and the evidence for each part of it, is in
[`docs/SCOPE.md`](docs/SCOPE.md).

## Licence

MIT.
