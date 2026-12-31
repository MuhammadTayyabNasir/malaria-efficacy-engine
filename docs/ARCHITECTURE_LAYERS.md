# Four layers exist, three of them join, and Layer 1 does not reach the answer

*Written 23 December 2026, after `docs/EC50_CALIBRATION.md` closed the question of whether
Layer 1's output can be converted into a failure probability. It cannot, and that is a
finding rather than a pending task. This document is the architecture statement that
finding requires: it records what each layer takes, what it returns, which layers join, and
what a reader of any number this framework produces is entitled to conclude from it.*

*It describes what is in `src/`. Where something is absent, this document says so in the
same sentence as the thing it is absent from, rather than in a section at the end.*

---

## The one-sentence version

The framework answers **"will this drug work here, now?"** by combining a curated
resistance-mechanism table with local marker frequencies in a decision layer, and it
answers the separate, upstream question **"is this molecule likely to be potent against the
parasite in a dish?"** with a benchmarked chemistry model whose output does not enter that
combination and, on present evidence, cannot.

Those are two questions, not one question answered twice. Most of the honesty in this
project is in keeping them apart.

---

## 1. What each layer is

The numbering is from `dse.contracts.layers.Layer`, where it exists so that "below" and
"above" are unambiguous in code as well as in prose.

### Layer 1 — Chemistry

| | |
|---|---|
| **Takes** | a SMILES string |
| **Returns** | the probability that the compound's pChEMBL exceeds 6.0 against *P. falciparum* in vitro |
| **Where** | `src/dse/pipeline/` (six stages), `ingest/chembl.py`, `features/`, `splits/`, `models/`, `eval/` |
| **State** | **built and benchmarked**, under four split protocols |

This is the layer with a real machine-learning pipeline in it, and it is the only one. All
ten registered plugins in `pipeline/registry.py` — one source, one featuriser, four
splitters, four models — are Layer 1 plugins. `docs/FRAMEWORK.md` describes this engine;
read it as a description of Layer 1's machinery, not of the framework's answer.

Two properties of this layer decide everything downstream, and both were measured here
rather than assumed:

- **It is a classifier, not a regression.** `contracts/schemas.py` declares
  `activity_label: Series[int] = pa.Field(isin=[0, 1])` at a pChEMBL threshold of 6.0, and
  the evaluation contract scores ROC AUC. The layer emits *yes/no at 1 µM*, not a potency.
- **Its accuracy has a measured ceiling.** ICC(1) on the screening assays is **0.466**
  (`artifacts/phase2/remeasured.json`), so more than half the variance in the label is
  between-replicate noise. No model can be more reliable than its label.

### Layer 2 — Mechanism

| | |
|---|---|
| **Takes** | a drug name, or a combination name |
| **Returns** | the resistance markers that drug is exposed to, each with a mutation kind, a strength and a citation |
| **Where** | `src/dse/mechanism/knowledge_base.py`, `data/knowledge/antimalarial_resistance.yaml` |
| **State** | **built as a curated lookup, and deliberately not a model** |

Seventeen drugs, seven combinations, eighteen sources. Every SMILES in the file re-derives
its own InChIKey on load, so a transcription error in a structure fails the build rather
than propagating. One disagreement between ChEMBL and PubChem — atovaquone — is
*documented and not resolved*, because resolving it by picking a side would hide it.

This layer is a table on purpose. The practical ceiling for learning it instead is set by
the largest matched genotype-by-compound screen in the literature, Luth et al. (*Science*,
2024): **724 clones × 118 compounds**. A hundred and eighteen compounds is not a training
set, and `docs/PRIOR_ART_GEOSPATIAL.md` records the search that established that figure.

### Layer 3 — Epidemiology

| | |
|---|---|
| **Takes** | a region code and a year, or a year range |
| **Returns** | incidence, trend, resistance-marker frequency; and separately, the environmental covariates that drive mosquito pressure |
| **Where** | `src/dse/ingest/who_gho.py`, `src/dse/ingest/environment.py` |
| **State** | **both ingesters built and tested; the marker-frequency path reaches Layer 4, and no rows exist yet** |

`who_gho.py` gives `build_epidemiology_table`, `attach_resistance` and `latest_year`.
`environment.py` gives `build_environment_table` over NASA POWER daily data, with two
traps that were found by probing the API rather than by reading its documentation: POWER's
*monthly* `T2M_MAX` and `T2M_MIN` are monthly extremes rather than averaged daily extremes,
which makes diurnal range about twice too wide if used naively; and `-999.0` fill values
arrive inside an HTTP 200.

Neither module is reachable from `StudyConfig` or `pipeline/registry.py`, **and neither
should be** — that is the wall working, not a gap. This document first called the
disconnection the largest piece of unfinished work; building it on 23 December showed the
premise was wrong twice over, and [`LAYER3_WIRING.md`](LAYER3_WIRING.md) records both
corrections. Layer 3 attaches to Layer 4, which is not a pipeline stage, so there was never a
plugin to register. And what was actually missing was a *shape*: `EpidemiologySchema` carries
one `resistance_fraction` per region-year, while a therapy's components are exposed to
different genes, so one scalar cannot answer for both. `MarkerFrequencySchema` is that shape
and `dse.decision.assemble` is the join.

Two things remain, and they are separate from each other. **No frequency rows exist** — they
need the WHO Malaria Threats Map download, whose personal-details and terms steps are the
project owner's, and whose column layout is unseen, so no parser is written. And
`environment.py` needs a region-code-to-geography mapping that does not exist here; the
session that built it refused to invent coordinates, and the verified route is the Malaria
Atlas Project's open admin-0 WFS service.

### Layer 4 — Decision

| | |
|---|---|
| **Takes** | a therapy's components, each with genotype classes carrying a local frequency and a failure probability `φ` |
| **Returns** | a probability that the therapy works, a refusal, or a withheld verdict — and in every case, the evidence it rests on |
| **Where** | `src/dse/decision/combine.py` |
| **State** | **built**, and the only layer that produces the framework's actual answer |

The arithmetic is the genotype-mixture form recovered from Nguyen et al.'s S2 Text:

```
q_c = Σ_k π_ck · φ_ck        failure probability of component c, mixing over genotypes
F   = Π_c q_c                components fail independently (Bliss)
P(works) = 1 − F
```

Frequencies mix **linearly within** a component; components multiply **across** the
therapy. That second part is not decoration — it is what preserves the artemisinin ×
partner-drug interaction, and an earlier version of this layer destroyed it by collapsing
all mechanisms into one weighted sum. On the worked example the two forms differ by
46 percentage points.

---

## 2. What joins, and what does not

```
  Layer 2  mechanism table ──────┐   markers per drug component
                                 ├──► Layer 4  decision ──► P(works) | refusal | withheld
  Layer 3  local frequencies ────┘

  Layer 1  chemistry ─ ─ ─ ─ ─ ─ ─ ─► (provenance field only; takes no part in the arithmetic)
```

The dashed line is the whole point of this document. `DecisionInputs.chemistry_score` is
carried, validated as a probability, and reported — and it is never multiplied by anything.
`tests/boundary/test_decision_layer.py` asserts that no module under `src/dse/` produces a
`PhiSource.PREDICTED` value, and that test pins a finding rather than waiting for one.

### Why Layer 1 cannot join

Four obstacles, any one of which is sufficient, in the order in which they bite:

1. **There is nothing to convert.** Layer 1 emits a binary label. A potency regression does
   not exist in this repository, so a potency-to-`φ` conversion would have had nothing to
   consume.
2. **The published model's `EC50` is not a concentration.** Nguyen et al. set `C₀ = 1.0`
   for every one of seven drugs whatever their doses, and the authors' own simulator
   hard-codes it. Normalising laboratory IC50s by each drug's `C_max` — the only route onto
   that scale — spreads the values **164-fold** where the fitted values span **1.67-fold**,
   in close to reversed rank order. No shared factor reconciles them.
3. **Substituting real potencies collapses the answer.** A reimplementation written here
   from the published parameter table alone reproduces the authors' `φ` values to **1.37
   percentage points mean error with nothing tuned**, which establishes that `EC50` is the
   only free parameter and licenses the substitution test. Substituted, every drug returns
   `φ = 0.0009–0.0035` — better than 99.6% effective everywhere, including against
   genotypes that fail 54–81% of the time in the field.
4. **`φ` is too sensitive to tolerate a prediction.** With a Hill slope of 15–25, a 25%
   error in `EC50` moves artemisinin's `φ` by **20 points**.

The relative fallback — Layer 1 supplies fold-shifts while the absolute anchor stays
clinical — fails on data rather than on units. `pfkelch13` C580Y shifts the artemisinin
IC50 by **1.00 (95% CI 0.62–1.61)** while shifting ring-stage survival 19.6-fold, and the
table needs 1.6×. Artemisinin resistance is not an IC50 phenotype, which is why the
ring-stage survival assay had to be invented.

`docs/EC50_CALIBRATION.md` carries the full argument, the sources, and an explicit list of
what could *not* be read — Nguyen et al. 2015's appendix and Bopp et al. 2018 — rather than
an inference around them.

### Why Layer 3 cannot join Layer 1 either

A different argument, from `docs/EPIDEMIOLOGY_JOIN.md`, and the one the layer wall was
built to enforce:

> Epidemiological context is only informative if the thing being predicted itself varies by
> place and time. Attach it to a label that does not, and it is decoration at best and
> leakage at worst.

In-vitro activity does not vary by region. Joining ~10³ compounds against ~110 region-years
inflates the row count about a hundredfold without adding independent information, which
makes every bootstrap interval roughly **ten times too narrow**; and because every splitter
in `dse.splits` works on row positions, one compound would occupy ~110 rows and land in
train and test at once.

### The wall

`src/dse/contracts/layers.py` gives each layer a column-name namespace and refuses a column
named as another layer's, checked when a `FeatureMatrix` is constructed. Its own docstring
states its limit plainly: a caller who renames `epi_prevalence` to `desc_prevalence`
defeats it. The rule exists so the mistake has to be made **on purpose** rather than by
assembling a table and not thinking about it.

---

## 3. What a number from this framework is allowed to mean

This is the part that matters for the write-up and the viva, and it is short.

**Layer 1's number answers:** *is this molecule likely to be potent against the parasite in
a dish?* That is real, benchmarked under four split protocols, and useful as a triage
filter over a chemical library. It is also, on its own, not novel — screening molecules
against a disease is solved work.

**Layer 4's number answers:** *given this therapy's known resistance mechanisms and their
measured local frequencies, what is the probability it fails here?* That is the
contribution, and it rests on Layers 2 and 3.

**No number here answers both.** Wherever a Layer 1 number appears in a report, a figure or
a paper, the framework must say which of those two questions it is answering.

Three hard rules follow, and they are rules rather than guidance:

1. **No Layer 4 output may be reported as a predicted treatment-failure rate** until the
   identity-hidden back-test runs. It is a probability computed from stated inputs under a
   stated model, and that is all it is.
2. **No pooled figure may be called "antimalarial efficacy."** There is no such single
   quantity in this design.
3. **A `φ` must say where it came from.** `PhiSource` has no default; an unlabelled `φ` is
   refused at construction. `PhiSource.PREDICTED` exists only because such a value may
   arrive from someone else's model, and must be labelled when it does — not because
   anything here produces one.
4. **A number may not wear a therapy's name when only part of the therapy was modelled.**
   `TherapyScope` carries the declared components, the modelled ones and a reason per
   refusal, and `modelled` plus `refused` must partition `declared` exactly. Its
   `therapy_name` is `None` while anything is refused: the name is not withheld by
   convention, it does not exist. `Decision` carries the scope, so there is no rendering
   step a caller can skip and no shorter field they can print instead.

Rule 4 is the one that was learned rather than designed. A regulatory assessment asked this
framework about artemether-lumefantrine in Pakistan in 2019 and was returned 31.1%
predicted treatment failure, against **0.000 measured in every Pakistani
artemether-lumefantrine arm of 2017 and 2019** in this repository's own `data/who/` — 341
patients over four arms. Lumefantrine's markers are graded `yet_to_be_validated`, so
`assemble_component` had refused that half and the arithmetic ran on artemether alone;
Pakistan's accepted `pfk13` alleles are at zero there, so the component's expected failure
was `1.0 × φ_wt` and `φ_wt` was the assumed 0.311 handed straight back. The arithmetic was
right, the inputs were as supplied, and the label was the defect.

Reproduce both halves with:

```bash
python -I scripts/analysis/pakistan_regulator_check.py
dse "Artemether-lumefantrine" PK 2019 --phi-wild-type 0.311 --phi-marker 0.759 --phi-source predicted
```

---

## 4. Where the framework claim itself stands

The supervisor asked for a framework rather than a malaria predictor, and the claim is
machine-checked in one place and open in another.

**Checked.** `tests/boundary/test_pipeline_config.py` greps every file under
`src/dse/pipeline/` for `falciparum`, `Potency`, `pchembl` and the literal `6.0`, and fails
the build on any hit. The count is zero. The malaria study is 66 lines of settings in
`src/dse/studies/malaria_falciparum.py` with no `def`, no `if` and no `for`.

**Open, and worth saying so.** That test proves Layer 1's engine is disease-free. Layers 2,
3 and 4 are not plugin-shaped in the same way: the mechanism knowledge base is a malaria
file with a malaria schema, and `decide()` takes therapy components whose vocabulary is
antimalarial. Whether those layers generalise is an empirical question that a second
disease would answer, and no second disease has been attempted. Claiming the framework
property for all four layers on the strength of a test that covers one would be the same
kind of overstatement this document exists to remove.

[`SCOPE.md`](SCOPE.md) §1 puts a number on it: 15 of the 41 files under `src/dse/` carry
malaria's vocabulary, and 0 of the 4 under `src/dse/pipeline/` do.

---

## 5. What is not built, stated as plainly as what is

| Gap | Status |
|---|---|
| ~~**Layer 3 is unwired**~~ | **Addressed 23 December 2026 — and the premise was wrong.** Layer 3 attaches to Layer 4, not to the pipeline, so there was never a plugin to register. What was missing was a *shape*: `EpidemiologySchema`'s single `resistance_fraction` cannot answer for two genes at once. `MarkerFrequencySchema` and `dse.decision.assemble` close it. See [`LAYER3_WIRING.md`](LAYER3_WIRING.md). |
| ~~**No marker-frequency rows exist**~~ | **Closed 26 December 2026.** The WHO Malaria Threats Map downloads arrived and `dse.ingest.who_threats_map` turns them into 12 664 rows over 438 region-years. What they reach, and the four marker types that bound it, are in [`WHO_THREATS_MAP.md`](WHO_THREATS_MAP.md). |
| **Only two drugs reach a measured frequency** | The source publishes `pfk13`, `pfcrt` K76T and two amplifications, and nothing else. So artemisinin and mefloquine assemble on real data; sulfadoxine, pyrimethamine, lumefantrine and atovaquone have no published marker here at all. This is a gap in the source, unlike the row below. |
| **The mutant-class `phi` is still assumed** | `phi_wild_type` is now clinical (0.0162 for artemether-lumefantrine, 13 973 patients). The resistant end needs an allele near fixation *and* the therapy tested *and* enough patients, which this source does not supply, so `require_clinical_phi` still refuses an assembled therapy. See D-25. |
| **No partner drug assembles** | WHO grades lumefantrine's and amodiaquine's markers `yet_to_be_validated`, and chloroquine and piperaquine are exposed to two genes each. So an ACT cannot be assembled as a pair from curated evidence; artemisinin's half can. Sulfadoxine–pyrimethamine is the one real combination that assembles whole. |
| **Region-code → geography mapping** | Absent. Blocks `environment.py`, separately from the above. Route verified: MAP's open admin-0 WFS. |
| **No serving layer** | `PredictionResponse` is declared in `contracts/schemas.py` and exercised by two test modules, and **nothing in `src/` constructs it**. `src/dse/cli.py` is not it: the `dse` command renders a `Decision` and its `TherapyScope` directly, and deliberately constructs no `PredictionResponse`, whose shape the row below finds wrong. |
| ~~**The `dse` command does not exist**~~ | **Closed 29 December 2026.** `pyproject.toml` had declared `dse = "dse.cli:app"` against a missing module since before the package was first installed, so the command raised `ModuleNotFoundError`. `src/dse/cli.py` now answers for a therapy, region code and year, through `declare_unobserved_absent` → `build_marker_frequencies` → `assemble_therapy` → `decide`. It mostly refuses, and says why. |
| **`PredictionResponse`'s shape is now wrong** | It promises one `efficacy_probability` with `epidemiological_attributions` beside `chemical_attributions` — a single blended number of exactly the kind this document finds the framework cannot compute. It predates the layer wall and needs redesigning around Layer 4's three outcomes, not filling in. |
| **`src/dse/explain/` is empty** | No applicability domain in production, no per-prediction uncertainty. |
| **The identity-hidden back-test** | Not run. Per `docs/PRIOR_ART_GEOSPATIAL.md`, still the only honest validation of the contribution. |
| **Phase 3 re-run with corrected grouping** | Blocked on compute quota until 27 December 2026. `screen` is expected to come back infeasible. |

---

## 6. How to check every claim in this document

| Claim | Check |
|---|---|
| Layer 1 is a classifier | `grep -n 'activity_label' src/dse/contracts/schemas.py` |
| ICC(1) = 0.466 | `artifacts/phase2/remeasured.json` |
| Layer 1 takes no part in Layer 4's arithmetic | `pytest tests/boundary/test_decision_layer.py -k chemistry` |
| Nothing produces a predicted `φ` | `pytest tests/boundary/test_decision_layer.py -k ill_posed` |
| The engine contains no disease | `pytest tests/boundary/test_pipeline_config.py` |
| Layer 3 still does not touch the pipeline | `grep -rn 'who_gho\|environment' src/dse/pipeline/` returns nothing |
| Layer 3 reaches Layer 4 | `pytest tests/boundary/test_decision_assembly.py` — 27 tests against the real knowledge base |
| Layer 3 has real contents | `pytest tests/boundary/test_who_threats_map.py` — 62 tests; the last three read WHO's own files |
| Nothing constructs `PredictionResponse` | `grep -rn 'PredictionResponse(' --include=*.py src/` returns only its definition |
| The `EC50` verdict | `docs/EC50_CALIBRATION.md`, including its list of sources that could not be read |
| The decision arithmetic | `docs/FAILURE_RESPONSE_CURVE.md` §3 |
