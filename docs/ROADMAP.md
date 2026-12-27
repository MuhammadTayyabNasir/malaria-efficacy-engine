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

## Layer 3 has measured contents — 26 December 2026

The WHO Malaria Threats Map downloads arrived and are read by
`dse.ingest.who_threats_map`. This closes the blocker that
[`ARCHITECTURE_LAYERS.md`](ARCHITECTURE_LAYERS.md) §5 recorded as "no marker-frequency rows
exist", and it changes one number that every earlier worked example depended on.

**Now true.** 6 236 marker-frequency rows over 441 region-years once absence is declared for
the four genes' graded alleles, 1 545 rows over 294 region-years from what the surveys
reported. 1 714 efficacy arms. `phi_wild_type` **measured** at 0.0162 for
artemether-lumefantrine across 13 973 patients, replacing the invented 0.311 — about
nineteen times smaller. Sorting region-years by validated `pfk13` frequency returns the
Greater Mekong Subregion unprompted.

> The figure was published as 0.0198, then 0.0195, before two review passes settled it at
> 0.0162; `WHO_THREATS_MAP.md` §5 records what moved each time and why, and a test now
> recomputes it from `data/who/` so the next such drift fails rather than persists.

**Still not true.** The mutant-class `phi` is still assumed, so a decision assembled from
this data is still refused by `require_clinical_phi`, correctly. Only the artemisinins and
mefloquine reach a measured frequency at all — the source publishes four marker types, and
`pfdhfr`, `pfdhps`, `pfcytb` and `pfmdr1` point mutations are not among them. ~~And whether
the failure rates are PCR-corrected **is not stated by the source**, which changes what
every number above means.~~ **Settled:** they **are** PCR-corrected, so `phi_wild_type`
needs no adjustment and the back-test target is the day-28 PCR-corrected recrudescence that
`combine.py` already defines `phi` as — [`PCR_CORRECTION.md`](PCR_CORRECTION.md) has the
evidence and the four limits that survive it.

**What this unblocks next.** Phase 5's back-test now has both halves in one place: **254
country-years** carry a marker survey *and* an efficacy study, which is the join the code
performs. That is the pairing the contribution rests on, and it is pinned by a test so a
future change cannot quietly lose it.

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

---

## Hard constraints discovered on 23 December 2026

Three numbers that bound what the later phases can be, found by work done that day rather
than assumed. Each is recorded here because it changes a plan, not because it is
interesting.

**Layer 2's training set is about 118 compounds.** The prior-art search
(`docs/PRIOR_ART_GEOSPATIAL.md`) identified Luth et al., *Science* 2024, as the best
available compound-to-resistance-mechanism ground truth: 724 clones selected against **118
compounds**. That is the real size of the structure-to-mechanism problem, and it is small.

The consequences are immediate and should not be discovered later by a failed run:
- A high-capacity learned model over 118 examples is not defensible. Similarity to curated
  reference compounds is the right method here rather than a fallback, which is what
  `src/dse/mechanism/` is built around.
- D-15's identifiability floor applies with force. Five clusters are needed before a 95%
  interval exists at all; 118 compounds grouped by scaffold may not clear it by much, and
  that must be checked before any Layer 2 number is quoted with an interval rather than
  after.
- Layer 2 is the component with no counterpart in the nearest published work, so it is both
  the project's distinctive part and its most data-starved one. That tension is the honest
  headline of phase 4.

**The claim is open, but the useful half is occupied.** No published work predicts
region-and-year failure from chemical structure, so the novelty claim survives in its exact
form. But Watson et al. 2024 already predict region-and-year treatment failure for the
drugs actually deployed. The unoccupied part is therefore precisely the part with no
deployment record to validate against — which makes the back-test in phase 5 (hide the
drug's identity, predict known drugs' recorded failure from structure and earlier context)
not merely a good idea but the only honest validation available.

**Layer 4's response curve was unread literature, and reading it cost a component.**
`docs/FAILURE_RESPONSE_CURVE.md` landed the same day and found the reasoned form
`survival = 1 - pressure` wrong three ways; it is replaced by the genotype-mixture product
recovered from Nguyen et al.'s published table, and the correction is recorded in D-18.

The expensive finding is not the arithmetic. It is that **Layer 1 does not currently reach
Layer 4 at all.** Layer 1 predicts potency, potency implies an `EC50`, and an `EC50` implies
the monotherapy failure probability the new form needs — and that PK/PD conversion has never
been built. The old multiplication of potency by survival made the two layers look joined
while being a category error. So a new phase-4 item, ahead of anything else in that phase:

> **Build the `EC50`-to-`φ_wt` calibration, or state in the write-up that Layer 1 is
> benchmarked but disconnected.** Until one or the other, `φ` is supplied from outside and
> the framework's chemistry half is decoration on its decision half. This is also the most
> testable of the six falsification conditions in `FAILURE_RESPONSE_CURVE.md` section 7,
> since Layer 1 is the layer that already has numbers.

**Resolved the same day, in the negative — see [`EC50_CALIBRATION.md`](EC50_CALIBRATION.md).**
The calibration cannot be built, and the reason is not difficulty. The `EC50` in the
published model is **dimensionless**: every drug is dosed at `C_0 = 1.0` whatever its
milligrams, so there is no concentration scale for a laboratory IC50 to enter on. Normalising
the in-vitro values by each drug's own `C_max` — the only operation that reaches the model's
scale at all — leaves a discrepancy spanning **164-fold** across four drugs whose fitted
values span **1.67-fold**, in close to reversed rank order, so no shared correction can
reconcile them. Fed through the model those values return `φ` of 0.001 to 0.004 for every
drug, including genotypes that fail 54–81% of the time in the field.

Two further obstacles are each independently sufficient: **Layer 1 is a binary classifier**,
so there is no predicted `EC50` for a conversion to consume even in principle; and with a Hill
slope of 15–25 a 25% error in `EC50` moves artemisinin's `φ` by 20 points, which no predictor
of ours could survive. The relative fallback fails too, on data rather than units: `pfkelch13`
C580Y shifts the artemisinin IC50 by 1.00 × (95% CI 0.62–1.61) while the table needs 1.6×.

So the second branch of the item above is the one taken. The write-up must say that **Layer 1
is benchmarked but does not reach the answer**, and must stop describing this as a gap
awaiting a calculation. The replacement phase-4 item is a potency regression, which is
worthwhile on its own terms (Layer 1 currently predicts only a yes/no at 1 µM) but is
explicitly *not* a route around this verdict: a perfectly calibrated pIC50 regression would
still be a laboratory IC50.

**Done, 23 December 2026 — [`ARCHITECTURE_LAYERS.md`](ARCHITECTURE_LAYERS.md) and D-21.** The
write-up required above exists: four layers, three of them joining, Layer 1 answering the
upstream question and reported separately, with each claim carrying the command that checks
it. Writing it turned up one thing that was not in the brief, and it is recorded as a
decision rather than a note: `PredictionResponse` promises the single blended number the
framework has now twice established it cannot compute, so it is marked superseded instead of
being filled in by a serving layer. `README.md`, `FRAMEWORK.md`, `contracts/layers.py` and
§6.3 of `FAILURE_RESPONSE_CURVE.md` each said otherwise and were corrected in place.

**The next item in this phase is therefore Layer 3's wiring, not the regression.**

**Done the same day, and the item was misstated — see [`LAYER3_WIRING.md`](LAYER3_WIRING.md)
and D-22.** "Wiring" was the wrong word twice. Layer 3 attaches to Layer 4, not to the
pipeline, so there was no plugin to register and `pipeline/registry.py` is untouched; and what
was actually missing was a shape, because `EpidemiologySchema`'s single `resistance_fraction`
cannot answer for the two different genes a therapy's two components are exposed to.
`MarkerFrequencySchema` is that shape and `dse.decision.assemble` is the join, under one stated
assumption — alleles at one locus are mutually exclusive, so their frequencies add — which
holds within a gene and makes the module refuse across genes.

**What it showed is the item that replaces it.** Against the real knowledge base no partner
drug assembles: lumefantrine and amodiaquine have no validated marker, chloroquine and
piperaquine are exposed to two genes each. So an ACT cannot be assembled as a pair from
curated evidence, and the framework's headline case needs the partner's numbers supplied by
hand and labelled. Sulfadoxine–pyrimethamine runs end to end and is the only real combination
that does.

**Two blockers remain, and neither is code.** No marker-frequency rows exist: they need the
WHO Malaria Threats Map's molecular-marker download, whose personal-details and
terms-acceptance steps are the project owner's and whose column layout is unseen, so no parser
is written against a guess. And `environment.py` is still blocked on a
region-code-to-geography mapping — the verified route being the Malaria Atlas Project's open
admin-0 WFS — which is independent of everything above, since mosquito-pressure covariates do
not enter the decision arithmetic at all.

Still binding: no phase may quote a Layer 4 output as a predicted treatment-failure rate
until the identity-hidden back-test has been run, and every number it does produce must
carry the two limits in D-18 — that for artemisinin markers in Africa the marker-to-failure
link is not established, and that the `φ` values need re-fitting against current data.

### What this does to the completeness estimate

It does not move it much, and it moves it in both directions. Layers 2, 3 and 4 now have
contracts, tests and enforced boundaries where last week they had prose, which is real
progress. But the 118-compound ceiling means Layer 2 will never be a large model, and the
validation path is narrower than the design assumed. The project is better specified and
more constrained than it was, and both halves of that belong in the write-up.
