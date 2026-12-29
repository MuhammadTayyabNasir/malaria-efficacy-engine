# Decision log

*Every decision that would be expensive to reverse, why it was made, and what would
change it. Newest last. Written to disk so the reasoning survives any one conversation.*

Cross-references: `docs/EVALUATION_PROTOCOL.md` (binding rules), `docs/PRIOR_ART.md`
(what the literature says), `docs/FRAMEWORK.md` (how the code is shaped),
`docs/adr/ADR-001-model-architecture.md` (the model choice in full),
`docs/FINDINGS_PHASE2.md` (the measurements behind several of these).

---

## D-01 · Malaria first, framework underneath

**Decided** at project start; **re-scoped** 16 Dec 2026 by the supervisor, who asked for
a framework rather than a medicine-specific tool.

The package was already named `dse` — "data science engine" — and `pipeline/`, `models/`
and `explain/` existed as empty stubs with a skipped test reading *"dse.pipeline is a
stub pending PipelineState"*. The generic shape was always intended and never built. The
supervisor's instruction made it the priority rather than a nice-to-have.

**Reversal cost:** low at the time, high now. Built.

---

## D-02 · The dataset is two datasets, and they are reported separately

**Decided** phase 2c, on measurement.

Of 410,250 ChEMBL activity records, **302,506 came from four assays sharing one
document**, `CHEMBL1201862` — *"Primary qHTS for delayed death inhibitors of the malarial
parasite plastid"*. "Delayed death" is an apicoplast-targeting phenotype, not general
antimalarial potency. The remaining 107,744 records span 6,359 assays of curated
literature.

Verified exactly: `standard_type == "Potency"` and the four campaign assays are **the
same 302,506 records**, zero in either asymmetric difference.

Phase 3 then showed *why this mattered more than bookkeeping*: the curated task reaches
**0.827 AUROC** on a scaffold split and the screening task reaches **0.592**. One is
learnable; the other is nearly not. Pooling them would have produced a weighted average
dominated by the 79% of molecules carrying almost no learnable signal — and the mediocre
result would have looked like a modelling failure rather than a property of the data. We
would have spent the project tuning models against noise.

**Reversal cost:** high. It shapes every reported number.
**What would change it:** evidence that the two regimes measure the same quantity. The
agreement statistics say otherwise (binary agreement 73.1%, |difference| > 1.0 in 14.5%).

---

## D-03 · Random splits are never a result

**Decided** in `docs/EVALUATION_PROTOCOL.md`; **enforced in code** in `Evaluation.rank()`.

A random split lets a model train on a chemical family and then tests it on close
cousins. We report scaffold and assay-grouped splits. Random is computed and published
as a *leakage reference* only.

We can now quote our own inflation figure rather than borrowing one: random **0.872** vs
scaffold **0.827** is **0.045 AUROC** on this data.

The rule is enforced rather than documented: `rank()` raises on a non-reported protocol.

**Reversal cost:** would invalidate every comparison we have made.

---

## D-04 · Fingerprints and trees, not deep learning — for now

**Decided** in ADR-001, on nine prior sources plus one in-domain.

ECFP4 **count** fingerprints (2,048) plus 217 RDKit 2D descriptors = 2,265 features,
into tree ensembles. Sieben & Zimmermann found XGBoost on exactly this representation
"dominated on virtually all" of 64 scaffold-CV sets; Praski found ECFP counts beat 24 of
25 pretrained embeddings; WelQrate found the graph-network advantage "largely
disappeared" under scaffold splits.

Phase 3 **confirmed the prediction**: Random Forest, XGBoost and LightGBM are
statistically indistinguishable — AP intervals [0.653, 0.825], [0.651, 0.829] and
[0.664, 0.832]. No model-ranking claim is made, because none is available.

**What this implies for next steps:** the next gain must come from a better
*representation*, not a different tree library. That is D-09.

---

## D-05 · Uncertainty is computed by resampling whole experiments

**Decided** phase 2, after finding the row-level bootstrap was wrong.

Molecules from one assay are not independent; measured ICC(1) = 0.466. A molecule-level
bootstrap gives intervals that are far too narrow. Verified on a controlled fixture:
clustering widened the interval **7.22×** (row-level width 0.069 → clustered 0.498).

This is why the screening task's intervals are honest and embarrassing at once: the
bootstrap reports `n_clusters = 2`, because the campaign is four assays. An interval of
[0.255, 0.525] around a point estimate of 0.405 is the truth about what two clusters can
tell you.

---

## D-06 · Recover the potencies ChEMBL left blank

**Decided** phase 2a.

ChEMBL ships `pchembl_value` as null for records it did not convert. We recover
**306,889** exact values from units and relations, and convert mass-concentration bounds
using molecular weight. Row accounting is checked: `rows_unaccounted == 0`.

---

## D-07 · MalariaFlow is not a target to chase

**Decided** 18 Dec 2026, after reading the SSRN preprint.

Their 0.900 AUROC comes from **10-fold cross-validation with the dataset "randomly
divided"** (lines 354–357). It is a random-split number. It compares to our 0.872, not
our 0.827 — and our 0.872 is a figure we decline to report.

Three further differences: their headline aggregates 15 small per-strain datasets rather
than one pooled task; models were "optimized and selected based on the AUROC" with no
separate selection fold; their applicability domain is tuned on the test set. No public
repository exists, so 0.900 cannot be independently reproduced.

**Consequence:** MalariaFlow becomes the *motivation* — the largest resource in the field
reports an easy-split headline — rather than a score to beat.

---

## D-08 · Geography is not a validation signal

**Decided** 18 Dec 2026, when the question was raised directly.

The model predicts whether a molecule kills the parasite in a dish. National malaria
case counts depend on mosquitoes, rainfall, bed nets, clinic access, poverty and
reporting. Agreement between the two would be coincidence, and a model that appeared to
predict case counts would most likely have learned *which research groups study which
diseases*.

The literature search found **no paper** using epidemiology as a feature in a
molecule-activity model, in either direction. The confound is the probable reason.

WHO data still has a job — **prioritisation**, a layer above predictions (D-13) — but it
is not a test of them. The real external check is the known-drugs holdout (D-12).

---

## D-09 · The next modelling gain must come from representation

**Open; decided in principle, not yet executed.**

Given D-04, better scores will not come from another tree library. The candidates, in
order of evidence: a graph/fingerprint hybrid such as FP-GNN (MalariaFlow's own best
model); explicit modelling of assay heterogeneity; and treating the censored records as
intervals rather than discarding them (Svensson: helps mainly above ~35% censoring, and
ours is 3.4%, so this is the weakest of the three).

This is the one place the GPU grant pays off. Featurisation is CPU-bound; tree training
is CPU-bound; graph networks are not.

---

## D-10 · Static-analyser findings are investigated, never obeyed

**Decided** 18 Dec 2026, the hard way.

SonarQube reported two "reliability bugs" in the metrics code. Both were false
positives — it cannot evaluate `np.finfo` and misreads Python's chained comparison.

Rewriting `not 0 < alpha < 1` as the obvious `alpha <= 0 or alpha >= 1` **silently lets
NaN through**, because both halves are false for NaN. A test caught it; review did not.
The guard now checks finiteness explicitly and says in a comment that the check is
load-bearing.

**The rule:** a finding gets evidence, and the code changes only if the evidence says
the code is wrong. One finding was cleared by a refactor defensible on its own merits;
the other was marked False Positive in SonarCloud with the evidence attached.

---

## D-11 · Gates run locally before every push

**Decided** 18 Dec 2026, after breaking the build twice in one day.

Both breakages came from pushing with a partial gate run — `mypy src` instead of
`mypy src scripts/quality`, and skipping the data-flow analyser entirely. Once with a
careless `git add -A` that swept up a collaborator's unfinished work.

The full set, all of which must pass:

```
ruff check .
black --check src tests scripts/quality kaggle
mypy src scripts/quality
python scripts/quality/dfg_coverage.py
pytest -q
python scripts/smoke.py
```

A clean local `mypy` does **not** prove a clean CI `mypy` when numpy is in the
signature: `float ** ndarray` types precisely under numpy 2.1.3 and as `Any` under the
newer numpy CI resolves.

---

## D-12 — The contribution is the epidemiological join, not the activity model

**Decided 20 December 2026.** Predicting whether a molecule kills a parasite in a dish
is a solved and crowded problem, and it is not what this project is for. The question
the framework answers is **"will this drug work here, now?"** The activity model is an
input to that, not the deliverable.

**What this changed.** Two things were found while checking the claim, both verified by
inspection rather than assumed.

The WHO ingester and both join schemas exist, but `src/dse/pipeline/` contains **zero**
references to any of them and `StudyConfig` has no epidemiological field. Only
`scripts/smoke.py` imports `who_gho`. The novel half of the project was built and never
connected, which means the completeness estimate in `ROADMAP.md` was counting the
commodity half.

And `JoinedDatasetSchema`, which specifies one row per compound-disease-region triple
carrying `activity_label`, **cannot work as written**. Dish activity does not vary by
region, so joining a compound across fifty regions yields fifty identical labels beside
fifty different epidemiology values. The epidemiological columns carry no information
about the label, and region frequency becomes an exploitable artefact — D-08 arriving
by a different door.

**The rule that follows, and it governs the architecture:** epidemiological context is
informative only when the predicted outcome itself varies by place and time. Dish
activity does not. Treatment outcome does. So the goal as stated is not a change of
subject from the proposal — it is what makes the proposal's own join mean anything.

**Consequence for the design.** Four layers: chemistry (built), mechanism (not built,
and the real hinge, since resistance is mechanism-specific and structure is evidence
about mechanism), epidemiology (ingester built, unconnected), decision (not built).
Layer 3 must never reach Layer 1's feature matrix; epidemiology enters only after a
molecule has been scored on chemistry alone. Concatenating region statistics onto
fingerprint bits is the exact mistake above.

**Not yet established, and nothing is built until they are:** whether recorded
treatment-failure data is openly obtainable by region and year, whether resistance
marker frequencies are available at that granularity, and whether the literature
already covers geographically-resolved drug prioritisation. The novelty claim is
**unverified** and is not to be asserted before it is checked.

Full design in [`EPIDEMIOLOGY_JOIN.md`](EPIDEMIOLOGY_JOIN.md).

## D-13 — Group on the assay footprint; never on a modal identifier

**22 December 2026.** The clean table keeps `assay_ids`, the complete set of assays each
compound was seen in, and every grouped split and cluster bootstrap is defined on that
column's connected components. `primary_assay_id` is retained for reporting and is never a
grouping key.

**Why.** Collapsing a footprint to its mode is not a weaker grouping, it is a wrong one:
compounds sharing an assay that is modal for none of them look unrelated and are placed in
different folds, so that assay straddles the boundary and the leak the grouped split exists
to prevent happens anyway. It invalidated the phase-3 `assay_group` and `scaffold_assay_group`
figures and narrowed every interval clustered on it.

**Why it was invisible.** `group_overlap` compares component labels, and whole components
are placed atomically by construction, so it returns zero regardless of what the labels
mean. The smoke gate's fixture gave every compound one assay, so it passed either way.
Both now check the assays themselves, and `assay_split` re-verifies every partition it
returns against the raw identifiers — the check `scaffold_assay_split` always did for
scaffolds and nothing did for assays. The lesson generalises: *an invariant verified in the
units the code produced, rather than the units the claim is about, verifies nothing.*

**Correction, same day.** This entry first ended "Nothing groups on them", which was false:
`registry.py` guards the library splitters, but `kaggle/baselines/malaria-baselines.py` and
`scripts/analysis/remeasure.py` bypass the registry and both still read the modal column.
The first is the script that produced every published figure, and it pinned the library to
a pre-fix commit. Both are fixed. The rule the episode leaves behind: **a guard placed on
the library is not a guard on the project** — the sweep must cover every caller, including
the notebooks, or the claim must name the scope it actually checked.

Where shape cannot prove a column was collapsed, the count can: `registry.py` now refuses a
footprint column whose values hold one identifier each while `n_assays` reports compounds
seen in several. That is provable rather than heuristic, so it is an error, and it stays
silent on data where every compound genuinely has one assay.

**Cost, accepted.** Real footprints connect more of the graph than modal identifiers do, so
`InfeasibleGroupingError` is now reachable where it was previously masked. That error is the
correct answer when the data cannot support an assay-disjoint split, and is to be reported
rather than worked around. No fallback to the modal column exists; the splitter raises when
`assay_ids` is absent.

## D-14 — A configuration flag that changes nothing is a defect, not a no-op

**22 December 2026.** `accept_approximate` sat in the stage hash while selecting between
two identical datasets, because every `~` record was dropped by an earlier rule before the
flag was read. Flipping it recomputed the whole pipeline to reproduce the same answer.

The harm is not the wasted compute. A sensitivity analysis over such a flag reports *"this
choice does not matter"* when the truth is *"this choice was never applied"*, and that
reads as evidence. Every flag that enters a stage hash must therefore be able to change the
stage's output, and a test that asserts the two settings differ is part of adding one.

**Carve-out, added the same day after review.** The rule as first written was too absolute
and would have deleted a deliberate mechanism. `SourceConfig.snapshot` also enters the
ingest hash and is read nowhere else — on purpose: it is a **cache key** for a mutable
upstream, letting a caller force a fresh pull of data that is not reproducible by
configuration alone. `cleaner_version` is the same pattern. So the rule is: a field in a
stage hash either changes that stage's output, *or* is declared a cache key and documented
as one. What is forbidden is the third case — a field that reads as a behavioural choice,
is offered to users as one, and silently is not.

## D-15 — An interval that is not identified is withheld, never printed narrow

**22 December 2026.** When a cluster bootstrap resamples fewer clusters than the
requested quantile needs, `bootstrap_ci` returns the point estimate, no bounds, and an
`interval_suppressed` string saying why. It does not return a narrow interval.

**The floor is derived, not chosen.** A cluster bootstrap over *k* clusters draws
multisets of size *k* from *k*, of which there are exactly `C(2k-1, k)`. The finest tail
probability such a draw distribution can express is `1 / C(2k-1, k)`, so an `alpha/2`
quantile is not identified unless `C(2k-1, k) >= 2/alpha`. At alpha = 0.05 that needs 40
distinct resamples, and the counts run 1, 3, 10, 35, 126 for k = 1 to 5. **Five clusters
is the floor; four is not a near miss but a quantile that does not exist.**

**Why it was needed.** Correcting the assay grouping collapses the screen regime's four
assays into one component. With one cluster every bootstrap draw is the identical row
set, so both bounds equal the point estimate: an interval of **zero width**, which prints
as `[0.83, 0.83]` and reads as an extraordinarily precise result. The corrected
clustering does not repair screen's intervals — screen was already at two clusters — it
removes them, and that has to be visible rather than cosmetic.

**What this is not.** The floor is a *necessary* condition and nothing more. Interval
coverage under clustering needs far more than five clusters; the literature works in the
tens. Above the floor a narrow interval from few clusters is still weak evidence, which
is why `n_clusters` is reported beside every interval. Below it the interval is
undefined, and that is a stronger statement than "unreliable" — which is why it is
enforced in code rather than noted in prose.

**Scope.** Enforced in `dse.eval.metrics.bootstrap_ci` and, because it has its own
resampling loop, separately in `paired_leakage_gap` in the Kaggle baseline script, which
cross-checks its locally computed floor against the library's at import. Row resampling
is exempt: all-singleton clusters fall back to row draws, which has its own documented
weakness and is not a degenerate cluster bootstrap. `min_clusters=1` opts out, for tests
of resampling mechanics only.

---

## D-16 — A skipped protocol must be acknowledged in code, not inferred from an absence

*23 December 2026.*

**Context.** Correcting the assay grouping (D-13) makes `InfeasibleGroupingError` the
expected answer for the screen regime rather than an unlikely one: four assays over 73,237
multi-assay compounds form a single component, so an assay-disjoint split does not exist.
The runner already handles this correctly — it records the reason in `Evaluation.skipped`,
logs a warning and continues, because refusing to split is a finding and not a crash.

**The defect.** `Evaluation.scores` is a plain mapping. A caller that iterates it to build
a results table omits whatever was skipped: the table simply comes out shorter, with no row
saying a protocol was attempted and could not be scored. A reader would have to count rows
against the configuration to notice, and nobody does. `rank()` reports the reason, but only
if you already suspect a particular protocol and ask for it by name — which is precisely the
state of knowledge the absent row would have given you.

An earlier statement of this finding in `AUDIT_FINDINGS.md` claimed nothing read
`Evaluation.skipped` at all. That was wrong — `runner.py` reads it and the tuberculosis
script publishes it — and the correction is recorded there rather than here, beside the
sentence that was wrong.

**Decision.** `Evaluation` gains three members:

- `complete` — true when every attempted partition produced scores.
- `require_complete(*, allow=())` — raises `IncompleteEvaluationError` naming every skipped
  partition and its reason, unless that partition is listed in `allow`.
- `summary()` — scores and skips in one object, so a report cannot carry the first without
  the second.

Skipping stays legal. What changes is that accepting it becomes an explicit act: a
publisher either calls `require_complete()` and acknowledges each skip by naming it, or
gets an exception instead of a quietly shorter table.

**Why `allow` takes the whole `(regime, protocol)` pair rather than a protocol name.**
Feasibility is a property of the data in a regime, not of the protocol. `assay_group` is
feasible on the curated set and infeasible on the screen set, so allowing it by name alone
would excuse a skip in a regime nobody had looked at. A test pins this.

**What this does not do.** It does not make the runner stop, and it does not decide what a
report should say about a skipped protocol — only that it must say something. The phase-3
Kaggle script already records `status: infeasible` in its own results, so it was never the
offender here; the gap was in the library path that the tuberculosis script and any future
caller use.

---

## D-17 — Layer separation is enforced at construction, not by convention

*23 December 2026.*

**Context.** `docs/EPIDEMIOLOGY_JOIN.md` establishes the rule the whole four-layer design
rests on: *epidemiological context is only informative if the thing being predicted itself
varies by place and time.* In-vitro activity does not vary by region, so region statistics
in Layer 1's feature matrix teach a model nothing and cause two measured harms — about a
hundredfold row inflation that makes every bootstrap interval roughly ten times too narrow,
and one compound occupying about 110 rows and so landing in train and test at once, which no
existing splitter would catch because they all work on row positions.

That document also said the architecture "should make it awkward rather than rely on
remembering not to". It did not, until now: the rule existed only in prose.

**Decision.** `src/dse/contracts/layers.py` gives each layer a column-name namespace —
`fp_` and `desc_` for chemistry, `mech_` for mechanism, `epi_` for epidemiology — and
`require_layer` refuses a column named as another layer's. `FeatureMatrix.__post_init__`
calls it, so the check runs when the matrix is built rather than where it is used. A check
further downstream would be a reminder; this is a wall.

`namespace_columns` applies a prefix at the point a table becomes features, leaving join
keys such as `region_code` and `year` alone. Tables keep readable contract names —
`prevalence_per_1000` is clearer than `epi_prevalence_per_1000` in
`EpidemiologySchema` — and acquire the namespace only where crossing a boundary would
matter.

**An unclassified column is allowed through.** Featuriser plugins may name their outputs
anything, and the integration suite has one that emits `input`. The check refuses columns
that belong to *another* namespace; it does not police every name. Rejecting unknown names
would make the registry's own extension point unusable to buy nothing, since an
epidemiology column that is going to be caught is caught by its prefix.

**The honest limit, recorded as a test rather than only as prose.** Renaming
`epi_prevalence` to `desc_prevalence` defeats this, and nothing here can tell that apart
from a real descriptor. That is the intended boundary: the rule exists so the mistake has
to be made deliberately rather than by assembling a table and not thinking about it. The
test `test_renaming_around_the_wall_is_not_prevented_and_that_is_documented` pins the limit
so a later report cannot overstate the guarantee.

**Layer 4 owns no namespace.** It consumes the other layers' outputs and produces a
decision, not a feature matrix. Crucially it consumes Layer 1's *score* — one scalar per
compound — and never Layer 1's features, which is what keeps the row-inflation problem from
reappearing one layer up.

---

## D-18 — Layer 4 withholds rather than letting ignorance read as good news

*23 December 2026.*

**Context.** Layers 1 to 3 each answer a piece of "will this drug work here, now?" and none
answers it alone. Layer 4 is the join they were built for, and it is the only place in the
codebase where chemistry and epidemiology meet.

**What Layer 4 receives from Layer 1 is a single score per compound, never a feature
matrix.** That is the same rule as D-17, applied one layer up, and it is what stops the
hundredfold row inflation from reappearing: `DecisionInputs.chemistry_score` is a `float`,
so a 2048-column fingerprint block cannot be passed to it even by accident.

**The distinction this layer exists to protect.** Two states look alike under naive
arithmetic and are not:

| State | Naive result | What is true |
|---|---|---|
| No resistance mechanism is known for this drug | low pressure, cheerful number | **we do not know** |
| Mechanisms are known and locally rare | low pressure, cheerful number | genuinely encouraging |

The first is ignorance wearing the clothes of good news, and it is the dangerous one: a new
scaffold nobody has characterised would score like a drug we have checked. So a compound
with no characterised mechanism gets **no probability at all**, and a reason instead.

**Returning Layer 1's score when context is missing would be worse than refusing.** A
reader who asked "will it work *here*" would receive an answer to "is it potent
*anywhere*", with nothing marking the substitution. `probability` and `withheld` are
mutually exclusive and a caller that reads the first without checking the second gets
`None`, which is the intended failure mode.

**Withholding conditions, each with its reason in the message:** no mechanism known at all;
no local resistance figure for any mechanism the drug depends on; more of the drug's
mechanism weight unexplained than the policy allows; and, under a strict policy, resistance
figures that are imputed rather than measured.

**`allow`-style thresholds are policy, not constants.** `max_unexplained_exposure` defaults
to 0.25 and bounds a real assumption: covered mechanisms are renormalised over the weight
that remains, which silently supposes the missing mechanisms behave like the present ones.
The default is a starting point to be set from the validation run, not a tuned value.

**An absent figure may not carry a number.** `LocalResistance` with `Provenance.ABSENT`
must be constructed with `nan`; a `0.0` there would be indistinguishable from a measured
zero, and those are opposite findings.

### The arithmetic is the weakest part, and it is marked as such

    pressure = sum(exposure weight * local frequency) / sum(weights)   # covered mechanisms
    P(works) = P(potent) * survival(pressure)

`survival` is named on the policy as a `ResponseCurve` with a single member, `LINEAR`
(`1 - pressure`). **This shape was reasoned, not read.** It was written before the
literature on how marker prevalence maps to clinical failure had been checked, which is a
departure from this project's own standard and is recorded here rather than glossed over. A
linear curve asserts that a 10% marker frequency causes a tenth of the harm that 100%
would; partner-drug protection, host immunity and parasite fitness costs could all bend it,
and WHO's 10% treatment-failure policy threshold hints at a shape rather than a line.
Multiplying potency by survival separately assumes the two act independently.

`ResponseCurve` exists so that replacing the shape is a configuration change rather than a
rewrite. A new member is added only with a citation in `docs/FAILURE_RESPONSE_CURVE.md`,
which a literature review is producing, never because a different curve fits better.

**The structural guarantees above do not depend on the arithmetic.** Withholding,
provenance propagation and the ignorance-versus-good-news distinction stand whatever shape
the curve turns out to have, which is why they were built first and tested separately.

### What this is not

No output of this module may be reported as a predicted treatment-failure rate until the
back-test in `docs/EPIDEMIOLOGY_JOIN.md` has been run: hold out region-years of known
drugs' recorded failure, hide the drug's identity, and predict from structure and earlier
context alone. The prior-art search (`docs/PRIOR_ART_GEOSPATIAL.md`) notes why that
back-test is the only honest validation available — a compound never deployed has, by
definition, no recorded failure anywhere, so the novel predictions are precisely the ones
that cannot be scored.

### D-18 superseded in part, 23 December 2026 — the arithmetic was wrong three ways

D-18 above marked its own formula as "reasoned, not read" and said a literature review was
running. The review landed the same day (`docs/FAILURE_RESPONSE_CURVE.md`, 809 lines) and
found the form wrong in three separate ways. The original text is left above; this is what
replaced it.

**What the literature actually implies.** For a therapy with components *c* (one for a
monotherapy, two for an ACT), each having genotype classes *k* with local frequency `π` and
monotherapy failure probability `φ`:

```
q_c = Σ_k π_ck · φ_ck          # this component's expected failure
F   = Π_c q_c                  # the therapy fails only if every part does
P(works) = 1 − F
```

Failures **multiply across components**; frequencies **mix linearly within** one. This was
recovered from the 64-genotype day-28 PCR-corrected efficacy table of Nguyen et al. (S2 Text
to PLOS Glob Public Health 2023), which is the shared parameterisation behind all three
independent individual-based models in the Lancet Microbe 2022 consensus study and behind
the Nature Communications 2026 Uganda paper. Reproducing that table from this form agrees
to within about one percentage point; multiplying *efficacies* instead of failures is wrong
by roughly 52 points.

**The three errors, each a distinct lesson.**

1. **It assumed a resistant parasite always defeats the drug.** With every tracked marker at
   100%, artemether-lumefantrine still fails only 43% of the time, artesunate-amodiaquine
   26.5%, dihydroartemisinin-piperaquine 58.5%. `1 − pressure` is the special case
   `φ_wt = 0, φ_res = 1`, and **neither endpoint is supported**. `φ_res` is never 1.
2. **It collapsed the drug components into one number.** A renormalised weighted sum over
   mechanisms destroys the artemisinin × partner-drug interaction — the single most
   consequential thing about ACT resistance. Under the new form the interaction appears on
   its own: adding `pfkelch13` 580Y costs about 4.5 points on a piperaquine-sensitive
   background and about 35 on a resistant one, matching the empirical contrast. An additive
   pressure term cannot produce that at all. A test pins both figures.
3. **It multiplied a probability of potency by a probability of survival**, which is a
   category error. See the next heading, because this one has a consequence beyond the
   formula.

On the worked example the old form returns 58.2% failure where the new one returns 11.6%,
about 5× — and the 11.6% sits just above WHO's 10% action threshold, consistent with Uganda
being the country the published modelling singles out. `ResponseCurve.LINEAR_SURVIVAL`
retains the old form **solely** so that this comparison is reproducible in code rather than
only in prose, and a test asserts the gap.

### The consequence that is not about arithmetic: Layer 1 does not reach Layer 4

Layer 1 predicts potency; potency implies an `EC50`; an `EC50` implies a monotherapy failure
probability — and that last quantity is `φ_wt`. **The conversion is a PK/PD calibration step
this project has never built.** Until it exists, `φ` must be supplied from outside, and
`chemistry_score` is carried on `DecisionInputs` for provenance while taking no part in the
arithmetic. A test asserts that changing it does not move the answer.

This is worth stating as plainly as the formula correction, because it is easy to miss:
the project's one benchmarked, published layer is currently **not connected** to the layer
that answers the project's question. The old multiplication made it look connected. That is
the practical cost of reasoning a formula instead of reading one — not a wrong number, but
a missing component that a wrong number concealed.

### What the withholding contract gains

The refusals in D-18 are unchanged in spirit and stronger in kind: the equation makes them
structural rather than policy. There is **no value of `π` that means "unknown"**, so a
component with no validated marker, or with no local genotype data, cannot be evaluated at
all — the tempting move of setting `q_c = φ_c^wt`, i.e. assuming no local resistance, is
exactly the failure mode this layer exists to refuse. A new refusal was added: genotype
frequencies that do not sum to 1 within tolerance mean Layer 3 did not account for every
parasite, and renormalising the remainder would assume the unaccounted parasites resemble
the accounted ones.

### What this form does not settle

**No single functional form is established in the literature** — no paper writes
`P(failure) = g(marker prevalence)` and fits `g`. This is the arithmetic the field's shared
parameterisation implies, made explicit, and it is adopted on the ground of being least
likely to mislead rather than of being proven.

Two limits must travel with every number it produces:

- **For artemisinin markers in Africa, the link from marker to *treatment failure* is not
  established** — only to parasite clearance rate. Uwimana et al. 2021 found `pfkelch13`
  R561H at 13% prevalence in Rwanda with PCR-corrected AL efficacy still 93.8–97.0%. That is
  the project's flagship mechanism, and the evidence chain stops one link short.
- **The `φ` values need re-fitting.** Nguyen et al. note that AL efficacy studies from 2005
  to 2015 were largely run while the 76T allele was circulating at high frequency, so they
  are not studies on wild-type falciparum. The worked example's 11.6% is above the ~5%
  currently observed in Ugandan therapeutic efficacy studies, and that gap is calibration,
  not structure.

`docs/FAILURE_RESPONSE_CURVE.md` section 7 lists six conditions that would make the form
wrong, most serious first; the first is that markers co-select rather than being in linkage
equilibrium, in which case `Π q_c` **under**estimates failure and haplotype-level
frequencies should replace the factorisation.

---

## D-19 — A failure probability must say where it came from, and there is no default

**23 December 2026.** `φ` is the only input to Layer 4 that is not local. `π` comes from
Layer 3 and already carries a `Provenance` recording whether it was measured for this
region and year or imputed. `φ` carried nothing: it was a bare float, and a report had no
way to distinguish a value observed in a trial from one a model produced or one copied
across from a related compound.

That matters more than it would for an ordinary field, because of what D-18's correction
established: **the `EC50`-to-`φ` conversion does not exist.** Layer 1 predicts potency,
potency is an `EC50`, and an `EC50` is meant to determine `φ`. Until that conversion is
built, every `φ` reaching Layer 4 is supplied from outside the framework. A field recording
that fact is the difference between a framework that is honest about being half-connected
and one that merely looks finished.

`GenotypeClass.phi_source` is now required and has **no default**, which is the whole point:

- A default of `CLINICAL` would let an assumed number be reported as an observed one. That
  is the failure mode this layer exists to prevent, in its most damaging direction.
- A default of `ASSUMED` is safe but false: it would mislabel the published values the
  layer is tested against, and a label nobody trusts is a label nobody reads.

So omitting it is a `TypeError` at construction, in the same spirit as D-17 — a wall rather
than a reminder. Forty-eight tests construct these objects and every one of them now states
where its `φ` came from.

`DecisionPolicy.require_clinical_phi` refuses to answer on a `φ` that was predicted or
assumed. It is **off by default**, and that is a deliberate concession rather than an
oversight: the published drug-by-genotype table this layer reproduces is itself partly
inferred from a PK/PD model and partly adjusted by hand after consulting clinicians, so a
policy demanding purely observed values would refuse the reference case. Turn it on for a
number that will be reported.

`Decision` gained `rests_on_predicted_phi` and `weakest_phi_source`, mirroring
`rests_on_imputed` and `weakest_basis`. A withheld decision still reports them, so a caller
can tell *why* it has no answer without reconstructing the inputs.

One test, `test_nothing_in_the_framework_yet_produces_a_predicted_phi`, scans `src/` and
asserts that nothing constructs `PhiSource.PREDICTED`. It passes today. It is there so that
the day the calibration lands, the test fails and forces the write-up's claim that the
chemistry layer is disconnected to be revised in the same change, rather than quietly
surviving the thing that made it untrue.

---

## D-20 — Layer 1 does not reach the answer, and that is a finding, not a gap

**23 December 2026.** D-18's correction left an open item: build the `EC50`-to-`φ`
calibration, or state in the write-up that Layer 1 is benchmarked but disconnected. The
literature was read. **The second branch is the one taken, and the reason is stronger than
"not yet done": the conversion is ill-posed.**

`docs/EC50_CALIBRATION.md` has the full case. Three findings, each independently sufficient:

1. **The model's `EC50` is not a concentration.** Nguyen et al.'s own text sets `C_0 = 1.0`
   for a patient of average absorption, identically for all seven drugs whatever their
   doses, and their simulator hard-codes it. There is no milligram and no nanomolar anywhere
   in the dosing model, so a laboratory IC50 has no scale on which to enter. Normalising by
   each drug's own `C_max` — the only operation that reaches the model's scale — leaves a
   discrepancy spanning **164-fold** across four drugs whose fitted values span **1.67-fold**,
   in close to reversed rank order. No shared correction can reconcile that. Substituted into
   the model, those values return `φ` of **0.001 to 0.004 for every drug**, including
   genotypes that fail 54–81% of the time.
2. **Layer 1 does not predict an `EC50` in the first place.** `activity_label` is
   `isin=[0, 1]` at a pChEMBL threshold of 6.0, scored by ROC AUC. There is no potency
   regression in this repository. The conversion, had it existed, would have had nothing to
   consume.
3. **`φ` is too sensitive to `EC50` to tolerate a prediction.** With a Hill slope of 15–25,
   a 25% error in `EC50` moves artemisinin's `φ` by 20 points.

The relative fallback — using Layer 1 for fold-shifts while the absolute anchor stays
clinical — fails on data rather than units: `pfkelch13` C580Y shifts the artemisinin IC50 by
**1.00 (95% CI 0.62–1.61)** while shifting ring-stage survival 19.6-fold, and the table needs
1.6×. Artemisinin resistance is not an IC50 phenotype, which is why the ring-stage survival
assay exists at all.

**Verified before adopting.** A reimplementation written here from the parameter table alone
reproduces the published `φ` values to 1.37 pp mean error with nothing tuned, and returns
0.0009–0.0035 on the substituted values. The claim about Layer 1 was checked against this
repository's own schema rather than against a report of it.

**What changes.** Nothing in the code: `chemistry_score` already takes no part in the
arithmetic and a test already asserts so. What changes is the description. That test now
pins a finding rather than a pending state, and `PhiSource.PREDICTED` is documented as
something only an external model can supply. The write-up must say that **four layers exist,
three of them join, and Layer 1 does not reach the answer** — and must stop calling this a
gap awaiting a calculation.

Layer 1's honest role is upstream: it answers "is this molecule likely to be potent against
the parasite in a dish", which is real, benchmarked and useful as a triage filter. It does
not answer "how often will this drug fail in this district". Wherever a Layer 1 number is
reported, the framework must say which of those two questions it is answering.

## D-21 — The architecture is stated as four layers of which three join, and the proposal's single-output schema is retired rather than filled in

**Date:** 23 December 2026
**Status:** accepted
**Supersedes in part:** the output contract described in the proposal and in `README.md`

**Context.** D-20 required the write-up to say that four layers exist, three of them join,
and Layer 1 does not reach the answer. Writing that down surfaced a second thing, which is
why this is a decision and not just a document: the project's declared output shape
contradicts the finding.

`PredictionResponse` in `contracts/schemas.py` promises one `efficacy_probability` with
`epidemiological_attributions` sitting beside `chemical_attributions` — that is, a single
blended number attributed across both kinds of evidence. That is exactly the quantity the
framework cannot compute, for two independent reasons already recorded here: Layer 1's
output cannot be converted into a failure probability (D-20), and epidemiological values
cannot enter Layer 1's feature matrix (D-12, D-17). The schema predates the layer wall.

It is also **not produced by anything**. `grep -rn 'PredictionResponse(' --include=*.py src/`
returns only its own definition; the only other references are two test modules exercising
its validators. So nothing breaks by changing it, and nothing is being served by keeping it.

**Decision.**

1. `docs/ARCHITECTURE_LAYERS.md` is the standing architecture statement. It records what each
   layer takes and returns, which layers join, why Layer 1 cannot, what a number from each
   layer is allowed to mean, and what is not built — each claim with the command or artifact
   that checks it.
2. **`PredictionResponse` is marked as superseded, not filled in.** Any serving layer is to
   be designed around Layer 4's three outcomes — a probability, a refusal, or a withheld
   verdict, each carrying its evidence — and around Layer 1's score as a separately labelled
   triage figure. Building an endpoint that fills the current schema would require inventing
   the blended number, which is the failure mode this layer exists to prevent.
3. **The framework claim is stated as checked for Layer 1 and open for the rest.**
   `tests/boundary/test_pipeline_config.py` proves Layer 1's engine is disease-free; the
   mechanism knowledge base is a malaria file with a malaria schema, and `decide()` speaks an
   antimalarial vocabulary. Claiming the property for four layers on a test that covers one
   would be the overstatement the architecture document exists to remove.

**What changes.** `README.md`'s pipeline diagram and output paragraph, which showed
epidemiology joining the feature matrix before the split and promised SHAP attributions
across both families; `docs/FRAMEWORK.md`, which described Layer 1's engine as though it were
the framework; `contracts/layers.py`, whose docstring said Layer 4 combines epidemiology with
Layer 1's output; and `docs/FAILURE_RESPONSE_CURVE.md` §6.3, whose item 3 proposed the
conversion D-20 found ill-posed. No source behaviour changes.

**What would reverse it.** A potency regression that is externally validated against
genotype-stratified clinical outcomes, not against held-out IC50s. That would reopen D-20
first; this decision follows it. Note that a perfectly calibrated pIC50 regression would
still be a laboratory IC50 and would not by itself suffice.

## D-22 — Layer 3 attaches to Layer 4 by a marker-frequency contract, and the assembly refuses rather than defaults

**Date:** 23 December 2026
**Status:** accepted
**Builds on:** D-12, D-17, D-18, D-20, D-21

**Context.** `ARCHITECTURE_LAYERS.md` named Layer 3's disconnection as the largest piece of
unfinished work. Building it showed the premise was wrong in two ways, and both are worth
recording because both were plausible.

First, **"wire Layer 3 in" cannot mean registering an epidemiology plugin.** That is precisely
what D-12 and D-17 forbid, and the pipeline is Layer 1's. Layer 3 attaches to Layer 4, and
Layer 4 is not a pipeline stage. `pipeline/registry.py` is therefore untouched, and a
`StudyConfig` still cannot name an epidemiology source. The grep in
`test_pipeline_config.py` keeps it that way.

Second, **the missing piece was a shape, not a cable.** `EpidemiologySchema` carries one
`resistance_fraction` per `(disease, region, year)`. Layer 4 needs `π` per *drug component*,
and a therapy's components are exposed to different genes — artemisinin to `pfk13`, the
partner to `pfmdr1` or `pfcrt`. One scalar cannot answer for two genes, so no wiring would
have joined them.

**Decision.**

1. **`MarkerFrequencySchema`** is Layer 3's output in the shape Layer 4 reads: one row per
   `(region, year, gene, allele)`, carrying the frequency, an imputed flag, a source, and a
   **required `denominator` of at least one**. A frequency without the isolates it was
   measured in is not a measurement, and `minimum_denominator` lets a caller act on that.
   `EpidemiologySchema` is not replaced; incidence and trend answer a different question.
2. **`dse.decision.assemble` is the join**, and it lives in Layer 4 because Layer 4 is the
   only layer permitted to see Layer 3's values with Layer 2's beside them.
3. **Alleles at one locus are summed, not multiplied.** A parasite carries one `pfk13` allele,
   so the marker-carrying fraction is the sum over accepted alleles of that gene. This is the
   assumption that makes the module possible from marker frequencies, it holds only within a
   gene, and a test pins it against the independent-probability alternative, which is smaller
   and would understate resistance.
4. **Across genes the module refuses.** Chloroquine and piperaquine are each exposed to two
   genes, whose joint distribution marker frequencies do not carry. Assuming linkage
   equilibrium is the first thing `FAILURE_RESPONSE_CURVE.md` §7.1 identifies as breaking the
   factorisation. Haplotype frequencies would remove the problem and remain an open question.
5. **`mutation_kind` decides which allele carries the elevated `φ`, and is read rather than
   assumed.** Lumefantrine selects *towards* wild-type `pfmdr1` N86, so for that drug the
   wild-type class is the tolerant one. Counting mutations would have inverted it. A test
   asserts the data fact as well as the behaviour, so the branch cannot become quietly dead.
   `allele_selection` is excluded outright, because the knowledge base marks it a frequency
   shift rather than a failure marker.
6. **Every failure is an `AssemblyError`, never a default.** A missing allele frequency in
   particular is refused rather than read as zero: letting a survey gap read as the absence of
   resistance is the failure mode D-18 built this layer to prevent. A caller whose survey
   genuinely found none supplies an explicit zero with its denominator. Frequencies summing
   above one are a data defect and are not clipped.

**What this immediately showed, and what it costs.** Against the real knowledge base,
artemisinin, mefloquine, sulfadoxine, pyrimethamine and atovaquone assemble; lumefantrine and
amodiaquine refuse for want of a validated marker, and chloroquine and piperaquine for having
two genes. **So an artemisinin-based combination cannot be assembled as a pair from curated
evidence** — the partner's `π` and `φ` must be supplied by hand and labelled. That is WHO's
position rather than this module's, and it is the sharpest available argument for a decision
layer that refuses: the common case is the incomplete one. Sulfadoxine–pyrimethamine is the
one real combination whose components are both single-gene, and it runs end to end.

**What this does not do.** No frequency rows exist in the repository. The shape is defined and
tested; the rows need the WHO Malaria Threats Map's molecular-marker dataset, whose download
requires personal details and acceptance of terms — the project owner's steps, not Claude's —
and whose column layout is unseen, so no parser is written against a guess.

**What would reverse it.** Haplotype frequencies at the resolution Layer 4 decides at would
make §4's refusal unnecessary and would let `F = Σ_g π_g ∏_c (1 − E_{c,g})` replace the
factorisation. Foo & Flegg 2024 model haplotypes for that reason; whether their surfaces are
obtainable has not been checked.

## D-23 — Two unfixable advisories are accepted by id, with a check that refuses to let the exemption go stale

**Date:** 25 December 2026
**Status:** accepted
**Builds on:** D-10 (static-analyser findings are investigated, never obeyed), D-11

**Context.** The pull request's `security` job failed on both Python versions. `pip-audit` found
two advisories in **runtime** dependencies — the blocking audit, correctly, because these are
packages the engine ships with:

| Package | Advisory | What it is |
|---|---|---|
| `lightgbm` 4.7.0 | `CVE-2026-92786` | Out-of-bounds write parsing a crafted LightGBM **text model file**; child and split arrays unvalidated, written past the end during SHAP prediction. |
| `pillow` 13.0.0 | `CVE-2026-137940` | Integer overflow in **ImageMath**. |

Neither was caused by this branch. Both arrived as newly published advisories against pins that
were already there.

**Neither can be fixed by upgrading, and this was reproduced rather than read.** Running the
job's exact audit locally returns both with an **empty "Fix Versions" column**, which is
`pip-audit`'s own statement that no fixed release exists. 4.7.0 is lightgbm's newest release
outright; Debian's tracker reports the Pillow flaw present through 13.1.0 and names no patched
version. Pillow cannot be dropped either — it is transitive via RDKit and is pinned in
`pyproject.toml` as a security floor, not a feature requirement.

**Neither is reachable in this repository, and that is the part that justifies acceptance.**
"No fix exists" only explains why upgrading is not the answer; it is not on its own a reason to
accept anything.

- **lightgbm:** the flaw needs a model file this project did not produce. There is no
  `Booster(`, no `model_file=` and no `load_model(` anywhere in `src/` or `scripts/`; models are
  trained by the pipeline and cached with joblib. `shap` is a declared dependency but
  `dse/explain/` is an empty stub and **no module imports shap**.
- **pillow:** nothing in `src/`, `scripts/` or `tests/` imports `PIL` at all, let alone
  `ImageMath`.

**Decision.**

1. **Exempt the two advisories by id**, with `--ignore-vuln CVE-2026-92786` and
   `--ignore-vuln CVE-2026-137940`. Never by package, never wholesale, and never by making the
   runtime audit non-blocking. A future advisory in either package still fails the build.
2. **Add `scripts/quality/accepted_advisories.py`, which refuses to let the exemption go
   stale.** This is the substance of the decision, not the ignore flags. A bare
   `--ignore-vuln` is a promise with nobody to keep it: once silenced, nothing notices when the
   fix ships, when the dependency is dropped, or when the advisory is withdrawn, and the entry
   outlives its reason. A second CI step re-runs the audit with **nothing** ignored and fails
   when an accepted advisory has gained a fix version, or has stopped firing at all and left a
   dead entry a later advisory could inherit. Each entry carries its reachability argument in
   prose, and an entry with an empty justification also fails.
3. **The reachability claim is the reviewable artefact.** It is written out so a reviewer can
   check it against the code rather than trust it, and it is dated.

**Why not simply leave CI red.** The workflow's own comment on the *development* audit already
states the reason: failing the build on advisories we can neither fix nor ship "would make a red
CI the normal state, which is how real findings get ignored". A permanently red `security` job
trains everyone to skip past it, and the next genuine advisory arrives into a job nobody reads.
An ignore that cannot expire is the same failure wearing the opposite mask, which is what step 2
exists to prevent.

**Verification.** The gate now reports `No known vulnerabilities found, 2 ignored`. The
staleness check was exercised against three mutated reports and failed correctly on each: a fix
version appearing for lightgbm, the Pillow advisory ceasing to fire, and both ceasing to fire.
Alias handling is in place because an advisory can arrive under its `GHSA-` or `PYSEC-` id with
the `CVE-` one only as an alias — today both report `CVE-` as the primary id with a `GHSA-`
alias.

**What would reverse it.** A fixed release for either package, which the staleness check will
itself demand. Or any change that makes the paths reachable: loading a LightGBM model this
project did not train, or importing `PIL`. Both are worth treating as reasons to revisit this
entry rather than as ordinary changes.

## D-24 — Absence is a claim, so only a survey that resolved may make it

**Date:** 26 December 2026
**Status:** accepted
**Builds on:** D-18 (Layer 4 withholds rather than letting ignorance read as good news), D-22

**Context.** The WHO marker download gives genotype proportions per survey.
`assemble_component` refuses when an accepted allele has no frequency row, and says what
would fix it: *"Supply an explicit zero with its denominator if that is what the survey
found."* For most surveys that is exactly what happened — a `pfk13` survey reporting `WT`
95.8 % and `Y493C` 4.2 % has accounted for all 24 isolates, so `C580Y` was looked for and
was not there. Without those zeros, almost nothing assembles. With them applied
indiscriminately, the refusal that Layer 4 exists for is defeated in a single line.

**Decision.** Filling an unreported allele with zero is a **separate, opt-in function**
(`declare_unobserved_absent`), never part of reading, and it applies only to a survey that
**resolved**: no `unspecified`/`others` label, no genotype class naming more than one
allele, no allele reported twice, and proportions closing to 100 % within 0.6 percentage
points. **2 789 of 2 983 survey-genes qualify** (amended 26 December 2026, second pass; the
figure was 2 829 when only `/` was read as a compound separator). The other 194 contribute
only what they reported, and the refusal downstream stands.

Three sub-decisions follow from the same principle:

1. **`unspecified` and `others` are not alleles.** They are the survey declining to name
   the rest. Treating them as a genotype class would let a row that exists *because* the
   genotype was undetermined license claims of absence for every allele it never named.
2. **A compound genotype such as `A675V/C469Y` unresolves its survey.** Splitting it across
   both alleles double-counts the same parasites; dropping it loses resistant mass and
   makes the drug look better than the survey found it. Neither is safe, so the survey
   stops supporting absence.

   **Amended 26 December 2026, second pass: detection is on the shape of a single codon,
   not on a list of separators.** Testing for `/` alone missed the 39 labels the download
   joins with `&`, so all 37 surveys carrying one were called resolved, and five of them
   declared a validated allele absent while reporting that allele inside the undetected
   compound — surveys 1449 and 1498 declared `C580Y` absent from Indonesia 2015 while
   reporting `E461G&C580Y` in 0.9 % of 106 isolates. A separator list is a guess about the
   next download; `^[A-Z]\d+[A-Z]$` is not, and it also catches the truncations `581D` and
   `K479`, which name no codon and so can license nothing.
3. **A denominator is pooled only across surveys that could have reported the allele.** A
   survey that resolved and found nothing *does* dilute the frequency; one that never
   looked does not. Both directions are pinned by tests with hand-computed numbers,
   because the second is the one that silently shrinks a real frequency towards zero.

**Why not simply require every survey to be complete.** That would discard 154 real
surveys including some of the largest, and would be a different kind of dishonesty — using
only the data that suits the method. They are read; they just cannot speak to absence.

4. **A repeated allele is read as a marginal total where closure says so, and refused
   otherwise.** Added 26 December 2026, second pass. 43 surveys report one allele twice;
   in 43 of 43 the survey's proportions close to 1.000 once the larger row is removed and
   in 42 of 43 that larger row equals the smaller plus the compound classes containing the
   allele, so it is a published marginal total and not a second observation.
   `resolve_marginal_totals` drops it only where that closure appears, which makes the
   source's own arithmetic the test rather than this project's reading of it. Summing the
   pair instead published Uganda 2023 `A675V` at 0.2222 where the partition gives 0.0984.
   A repeat closure cannot explain is left in place, keeps its survey unresolved, and has
   its allele withheld from the frequency table for that survey.

**Verification.** `tests/boundary/test_who_threats_map.py`, 104 tests. The behaviour that
matters most is `test_an_unresolved_survey_declares_nothing_absent` and
`test_an_allele_only_one_survey_could_report_keeps_only_that_surveys_isolates`.

## D-25 — Half of `phi` is now measured, and the other half is still assumed and says so

**Date:** 26 December 2026
**Status:** accepted
**Builds on:** D-19 (a failure probability must say where it came from), D-20

**Context.** D-19 made `phi` carry a `PhiSource` with no default, so an unlabelled failure
probability is refused at construction. Until today every `phi` in the project was
`ASSUMED`, because D-20 established that Layer 1's in-vitro output cannot reach one and
`EC50_CALIBRATION.md` showed the conversion cannot be built. The therapeutic efficacy
download is the first clinical outcome data the project has held.

**The trap it arrives with.** `phi` is failure probability *given a genotype class*. An
efficacy study measures failure in a mixed population, which is `sum_k pi_k * phi_k`.
Reading `TREATMENT_FAILURE_PP` into `phi_marker` would assume every patient carried the
resistant allele, and would have been an easy, invisible error producing plausible numbers.

**Decision.** One inference is drawn from efficacy data and no other: **where an accepted
allele's frequency is near zero, the observed population failure rate is the wild-type
`phi`**, because the mixture has one component. `anchor_phi_from_efficacy` implements only
that, reports the residual resistance it tolerated, the patients and the region-years, and
returns `None` rather than a number it cannot qualify.

Measured — day-28 PCR-corrected per-protocol failure (settled below; the caption here
originally read "PCR-correction status unresolved"):

| Therapy | `phi_wild_type` | Patients | Arms | Mean mutant fraction |
|---|---|---|---|---|
| Artemether-lumefantrine | **0.0162** | 13 973 | 200 | 0.0045 |
| Artesunate-amodiaquine | **0.0149** | 6 176 | 78 | 0.0049 |

**Amended 26 December 2026, second pass.** The figures above replace 0.0195 / 15 315 / 215
and 0.0146 / 7 088 / 81. Three things were wrong with the guard, not with the arithmetic:
the wild-type fraction was pooled only over rows *labelled* `WT`, so the 281 surveys that
account for all their isolates across mutant classes alone were dropped and Thailand 2017
published a wild-type fraction of 1.000 on 51 isolates of which 36 carried a mutation; each
arm was matched to its **start year** although 785 of 1 714 arms span more than one calendar
year, and the 17 artemether-lumefantrine arms whose region stopped being quiet mid-span fail
at 5.74 % against the pool's 1.96 %; and the anchor reported the *maximum* mixture admitted
rather than the patient-weighted mean, which is the only one of the two that bounds the
bias. `WHO_THREATS_MAP.md` §5 holds the arithmetic and the ceiling-sensitivity table, and
`test_the_published_phi_figures_recompute_from_the_committed_workbooks` recomputes every
figure in it from `data/who/`.

**The resistant end is deliberately not measured.** It would need an allele near fixation,
the therapy tested there, and enough patients followed; in this source the combination is
thin enough that any number would be an anecdote. So an assembled decision still carries
`phi_source = assumed` for its mutant class and `require_clinical_phi` still refuses it.
Measuring one end and announcing both would be the failure D-19 was written against.

**This retires an invented number.** Worked examples used `phi_wild_type = 0.311`; the
measured value is **0.0162**, about nineteen times smaller. Every illustrative failure
probability computed before today was wrong in that direction.

**Settled, 26 December 2026 — the rates are PCR-corrected.** ~~Neither WHO's glossary nor
the download states whether these rates are **PCR-corrected**. Uncorrected rates count new
infections as failures and run high — 50.6–98.7 % against 93.5–100 % for the same Niger
patients. Until it is settled, no figure from this column may be reported as a PCR-corrected
failure rate, and the back-test must state which it assumed.~~ WHO's methods text for the
database this download extracts states that the studies carry PCR-correction "to
distinguish between treatment failures caused by reinfection from those caused by
recrudescence" and that rates are "calculated using the per-protocol method"; Annex 2 of
the 2020 *Report on antimalarial drug efficacy, resistance and response* repeats that
paragraph over the published rates; and ten arms checked against four open-access source
papers match the papers' corrected figures and denominators, not their uncorrected ones.
`PCR_CORRECTION.md` is the evidence and its four limits.

So the two numbers in the table above are day-28 PCR-corrected per-protocol failure rates,
which is the quantity `combine.py` already defines `phi` as, and the "PCR-correction status
unresolved" caption on that table is withdrawn. Nothing stated elsewhere has to be
re-stated. The limit that remains is per row, not per indicator: the download carries no
flag for an individual study that departed from the method, and the one country WHO names
as uncorrected — Haiti — is not in this download, which a test pins.

---

## D-26 — The reviewer writes the fix, and this session verifies it against the data

**26 December 2026.** Standing instruction, extending D-00's working rules: *"ab theek bhi
opus 5.6 say hi theek karwana hai"*, after *"koshish karo har chhez opus 5.6 say review
karwao or banwao wo zayada acha hai"*.

Until now the loop was: an independent session reviews, this session fixes. From here the
reviewing session also **writes the fix**, and this session's job is to brief it and then
**check the result against the data** rather than accept the report.

**Why this is not merely a preference.** The first round proved both halves of it. The
review found three defects that the author of the code had not seen in two days of working
on it, two of which had published wrong numbers (D-25's `phi` justification, and a
3.96x overstatement of VN 2019 `pfmdr1`). And when this session verified those findings
instead of trusting them, two of the review's own figures turned out slightly off — the
graded-allele share was 63.375%, not the 62.3% this document had claimed, but the
reviewer's own count of 2 767 mutant rows included sentinels it had elsewhere excluded.
Neither side was reliable alone. The check in both directions is the method.

**How this is applied.** A reviewing session gets: the branch, the files, the claim to
test, and an instruction to fix what it confirms and commit on the branch under review. It
does not open a pull request and it does not merge — the user merges (D-00). This session
then reproduces the finding and the fix against `data/who/` before reporting either as
true. A report is a claim about the data, not evidence from it.

**The practical constraint, recorded because it already caused a mistake.** Two sessions
sharing one checkout cannot both write. On 26 December the PCR session committed, branched
and pushed against instruction because the correction reached it after it had acted; the
work was sound and was re-applied, but the branch had to be reset. A session asked to
commit on a shared branch must be told so explicitly, and the briefing session must then
stay out of those files until it reports.

---

## D-27 — A fix for a null-key collision is not done until the null keys are gone from every function

**26 December 2026, second review pass.** D-26's loop ran once more: Opus 5.6 reviewed and
wrote the fixes, this session briefed it and the previous one wrote `d3bef40`. Of
`d3bef40`'s three fixes, **one was substantially undone by another in the same commit**, and
the reason is worth a decision rather than a commit message.

**What happened.** Fix 1 removed a collision in `declare_unobserved_absent`: a wild-type row
and a copy-number amplification both carry a null `mutation`, so keying "already reported"
on the mutation alone let the `WT` row occupy the key the amplification zero needed. Fix 2,
twelve lines earlier in the same file, added a `repeated` flag computed as
`muts.astype(str).duplicated()` — which turns `None` into the string `"None"` and so makes
the *same two rows* collide again. 455 survey-genes were flagged as repeating an allele they
had reported once, 400 of them were marked unresolved, and `pfmdr1` fell from 475 resolved
surveys to 305 and `pfplasmepsin2-3` from 446 to 216. Fix 1's own headline case still
worked, which is why it was not noticed: Uganda 2018 does get its zero row. The other 400
surveys do not.

**Decision.** Where a null is a meaningful key value — as `mutation` is here, because the
knowledge base grades an amplification with a null codon — every function that keys on it
states how it treats the null, and `astype(str)` on a key column is treated as a defect on
sight. `survey_resolution` now computes repeats over `muts.dropna()`, and the two
regression tests that pin it are `test_a_wild_type_row_and_an_amplification_are_not_the_same_allele_twice`
and `test_the_real_copy_number_surveys_can_declare_an_amplification_absent`, the second of
which asserts a floor on the resolved count of both copy-number genes so the collision
cannot come back quietly a third time.

**And the wider rule this round earned.** Three of the four defects found this pass —
the null collision, `build_wild_type_fractions` dropping surveys with no `WT` row, and the
anchor matching an arm to its start year — are the same mistake in different clothes:
**treating the absence of a row as the absence of the fact it would have recorded.** That is
precisely what D-24 was written against for alleles, and it recurred for wild-type rows, for
null keys and for calendar years because D-24's principle was stated about one function
instead of about the module. It is now stated about the module: a missing row is unknown
until something in the data says otherwise, and what says otherwise has to be named.

**Verification is a recomputation, not a test of a fixture.** The first review's closing
sentence was that the PR lacked "a test that recomputes its own headline numbers from the
committed workbooks, which would have caught findings 1, 2, 3 and 4 at once." It was right,
and the absence of that test is also why `d3bef40`'s own corrections could publish new
numbers that nothing checked.
`test_the_published_phi_figures_recompute_from_the_committed_workbooks` now derives every
figure in `WHO_THREATS_MAP.md` §5 from `data/who/`, with the allele set, the follow-up and
both ceilings spelled out in the test because the result moves with all of them and no
document had named any of them.

---

## D-28 — The back-test reports that Layer 3 is undecided, and that is published as it stands

**Date:** 2026-12-27
**Status:** accepted
**Revised:** 2026-12-27, after the review in `docs/REVIEW_PR8.md`. The first version of this
decision accepted a *negative* result. The review showed that result came from a component
the architecture refuses, so the decision below is about the corrected one. The original
wording is in the branch history; it is not restated here, because the thing worth keeping
from it is the rule, not the number.

### The decision

The held-out back-test is published with its result intact, whichever direction that result
points. No reparameterisation, therapy subset, fold count, patient floor or band edge is to
be searched for one that moves the sign, in either direction. The corrected result is that
the test **could not decide**: on `pfk13` alone, the only marker the knowledge base lets
either therapy be read from, the model is indistinguishable from the pooled failure rate.

- Artemether-lumefantrine, 400 arms, 49 countries: −0.00179 [−0.00728, +0.00143]
- Artesunate-amodiaquine, 167 arms, 30 countries: +0.00057 [−0.00106, +0.00287]

Both intervals contain zero; the model is ahead under two of eight fold assignments for each
therapy. That is the finding.

### Why

The design was written in `docs/BACKTEST_DESIGN.md` section 6 before the test ran, and
commitment 5 said in advance: if adding epidemiology does not beat the pooled mean, that is
the finding. It does not beat it. What the first version of this decision then did was
report that it *loses*, which the evidence did not support either — and the number it quoted
was produced by reading mefloquine's marker as lumefantrine's.

So the rule has two halves now, and the second was learned the hard way:

1. **Do not change the design to flatter the answer.** That was the original decision and it
   stands.
2. **Do not accept an unflattering answer more readily than a flattering one.** A negative
   result feels like integrity and is therefore the one that gets published without being
   checked. This one went out with no uncertainty interval, one arbitrary fold assignment,
   a parameter resting on its ceiling printed as an estimate, and a component the project's
   own `assemble_component` had always refused. Every one of those would have been caught by
   the scrutiny a *positive* result would have received.

### What follows

- `docs/BACKTEST_DESIGN.md` section 8.5 is the list of claims this project may make about
  efficacy. Nothing outside it goes in the report, the paper or a slide. In particular,
  neither "Layer 3 beats the pooled rate" nor "Layer 3 loses to it" is on that list.
- Every score this test reports carries a country-clustered interval, and a difference whose
  interval contains zero is reported as **undecided** rather than by its sign. A difference
  in the fifth decimal place with no interval is not a result.
- The next change is still to give Layer 3 the covariates it has never had — transmission
  intensity, standing water, vector abundance, seasonality, prior drug pressure — and re-run
  **this same test against this same baseline**, unchanged. Alongside it, a source that
  measures `pfmdr1` N86/N86Y and `pfcrt` codons would make the partner component readable at
  all, which this download does not.
- Supersedes nothing. Extends [D-25](#d-25): half of `phi` was measured and half assumed,
  and this is what the measured half can and cannot support.

---

## D-29 — A layer boundary is only enforced where it is checked, so the back-test asks Layer 2

**Date:** 2026-12-27
**Status:** accepted

### The decision

Nothing outside `dse.decision.assemble` may write down which gene stands for which drug. The
back-test resolves its components through
`dse.decision.assemble.resolve_component_marker`, and a source that supplies frequencies
must also declare what kind of change it measured, so the resolver can refuse a gene symbol
that matches for the wrong reason.

### Why

Twice now a back-test anomaly has turned out to be a question the architecture was built to
reject, and twice the architecture was bypassed by a dictionary in a script:

- `pfk13` applied to atovaquone-proguanil, which does not act through the artemisinin
  pathway (`BACKTEST_DESIGN.md` section 4).
- `pfmdr1` **copy number** applied to lumefantrine, which the knowledge base grades for
  mefloquine, while grading lumefantrine against a point mutation the download does not
  carry (`REVIEW_PR8.md` F1).

`assemble_component` refuses both. Its docstring says so in as many words: *"the partner
drugs' markers are graded `yet_to_be_validated`, so the partner component refuses."* The
refusal was there, was correct, was documented, and was simply not asked. A rule that lives
in one function protects one call site; the DFG check exists because the Layer 3 to Layer 1
boundary needed the same treatment, and this is the Layer 2 to Layer 3 form of it.

The measured-kind check is the part the knowledge base could not do alone. The same gene is
graded for different drugs by different kinds of change — `pfmdr1` copy number for
mefloquine, `pfmdr1` codons for the partner drugs — and a frequency table keyed by gene
carries no way to tell them apart. Without it, the symbol matches, the join succeeds, and one
drug's marker answers for another's with nothing raised anywhere.

### What follows

- `who_threats_map.MEASURED_MUTATION_KIND` is derived from `MM_TYPE_TO_GENE` and
  `AMPLIFICATION_TYPES`, so a download that starts carrying `pfmdr1` codons updates it by
  updating those, rather than by someone remembering.
- A new Layer 3 source declares its measured kinds in the same shape or it is not joined.
- Refusals are printed, with WHO's own reason, rather than being a silent empty result. "No
  readable marker" is an output of this framework, not a failure of it.

## D-30 — Sampling geography is derived from fetched polygons, refuses what it cannot defend, and says what averaging costs

**Date:** 2026-12-29
**Status:** accepted

### The decision

`src/dse/ingest/environment.py` requires the caller to supply sampling points per region and
refuses unknown region codes. That requirement stands. What is added is the mapping it was
waiting for, and three rules about how a coordinate may get into this repository:

1. **Every coordinate is derived from a polygon that was fetched, and the request is
   recorded.** `data/geography/region_sampling_points.json` carries the WFS request URL, the
   SHA-256 of the 36 968 658-byte payload, the feature count and the derivation rule in
   words. No coordinate is written by hand, from memory, or from a model's recollection of
   where a country is. `src/dse/ingest/geography.py` loads it and nothing else.
2. **The primitive is a POWER grid cell the polygon contains, never a centroid.** POWER
   resolves any request to its own 0.5° × 0.625° cell, so the sample is snapped to that
   lattice; a finer coordinate would claim precision the source does not have. Where no
   cell centre falls inside a country at all — Comoros, São Tomé and Príncipe — the point is
   an interior node found on a finer lattice over the polygon's own bounding box, and it is
   flagged as sub-cell, not quietly substituted.
3. **A region that cannot have a defensible geography is refused, as data, with its
   reason.** `GLOBAL` and the six WHO region codes get no points.
   `geography.points_for("GLOBAL")` raises `NonCountryRegionError` — a subclass of the
   existing `UnknownRegionError` — carrying the reason.

Eight points per country, chosen by deterministic farthest-point sampling from the
in-country cells. 52 countries, 394 points, both ISO3 and alpha-2 keys from one polygon
each.

### Why

**The centroid is wrong, and measurably so.** For **6 of the 52** countries the Layer 3
back-test draws arms from — Comoros, Indonesia, the Philippines, Solomon Islands, Somalia,
São Tomé and Príncipe — the area centroid falls **outside its own country**. Five are
archipelagos whose centre of area is open sea; Somalia is a crescent whose centroid sits in
Ethiopia. POWER would have answered a request for the Indian Ocean with a well-formed year
of marine weather inside an HTTP 200, `EnvironmentSchema` would have accepted the frame, and
Layer 3 would have been fitted on it. 11.5% of the sample, silently.

**Eight is where more points stop helping, and that is a measurement.** Every in-country
cell of Nigeria (240) and the Democratic Republic of the Congo (609) was fetched for 2020 and
the `k`-point country mean scored against the all-cell mean. At `k = 1` the error is 74% of
Nigeria's seasonal rainfall signal and 198% of the DRC's soil-wetness signal. At `k = 8` the
error in the country mean is between a quarter and a third of the **within-country** spread
it is averaging over; doubling to 16 roughly halves that error and changes the within-country
spread by nothing at all. More points buy precision in a quantity that is already the wrong
quantity, at twice the POWER requests.

**The refusal of WHO regions is the architecture, not laziness.** A rainfall mean over Africa
averages together every climate the framework is trying to tell apart, and would then appear
in the same columns, under the same schema, as a country figure. `environment.py` was written
to refuse a region it has no points for; this decision makes "we have not built that country"
and "that region cannot have points" different answers, with the second carrying its reason.

**`region_code` is two vocabularies, not one.** `docs/ENVIRONMENTAL_DATA.md` and
`environment.py` both say ISO3. True of `who_gho.py`, whose codes come from GHO's
`SpatialDim`; **not** true of the Layer 3 back-test, whose `region_code` is the WHO Malaria
Threats Map download's alpha-2 — which `docs/WHO_THREATS_MAP.md` §7 had already flagged. The
MAP admin-0 layer publishes `iso` and `iso2` on the same feature, so both keys are served
from one polygon and cannot disagree. Nothing rewrites a region code.

### What follows

- **A verification artefact must agree with what it verifies.** `region_boundaries_simplified.json`
  exists so an offline test can answer "is this point inside the country it names?". A fixed
  0.01° simplification was tried and **pushed one point each in Comoros, the Philippines,
  Sudan, Sierra Leone and Yemen outside its own country**; the build refused to publish it.
  The tolerance is now per country — the coarsest that still contains all of that country's
  own points — and is published per country. A test built on a file that disagrees with the
  mapping is a false green, which is the failure `REVIEW_PR8.md` already records once.
- **Containment is not trusted to one implementation.** A Hypothesis property checks the
  ray-casting against an independent winding-number oracle written only for the test.
  Inverting the ray-cast parity kills thirteen tests including that property; sixteen
  leakage tests once passed against a model fitted on its own test set, and one algorithm
  agreeing with itself is how that happens.
- **Environment workarounds stay out of the library.** POWER resolves to eight AAAA records
  before any A record and `urllib3` has no Happy Eyeballs fallback: one point request took
  **169.62 s** on this machine and **1.41 s** with the address family pinned to IPv4. A
  `curl` probe answers in 1.70 s and hides it entirely, which is why the 23 December probes
  did not find it. The pin lives in `scripts/analysis/build_region_geography.power_session`,
  because `build_environment_table` already accepts a caller-supplied `session` so that a
  fact about one network need not become a fact about the ingester.
- **A defect is recorded and not fixed here.** `POWER_TIMEOUT = 120.0` does not bound a
  POWER call's wall time: `requests`' timeout is per socket operation, so the 169.62 s call
  ran past it without the timeout firing, and `tenacity` would have retried it four times.
  Bounding total elapsed time changes the fetch layer's retry contract and belongs in its
  own change.
- **The aggregation still loses what it always lost, and now there is a number.** The eight
  points are spread by area, not by population and not by where transmission happens. For
  the DRC the within-country spread of mean temperature (1.619 °C) **exceeds** its
  between-month spread (2.1 °C over the year), so for an equatorial country the country mean
  is not a seasonal covariate at any `k`. Worst of all for `GWETTOP`, surface soil wetness,
  which is both the most local of the five variables and the one closest to the mechanism —
  the stand-in for standing water a mosquito actually breeds in. The honest next step is
  admin-1 region codes, which `Explorer:mapadmin_1_2022` serves on the same open WFS with no
  account, not more points per country.

## D-31 — A geometric guard is a validity check, not a tolerance, and a digest that cannot be recomputed is not provenance

*2026-12-29 — accepted. Follows D-30.*

### The decision

Three things, all found while fixing one Sonar finding (`python:S1244`) on PR #10:

1. `ring_centroid` validates its result against the ring's **own bounding box** instead of
   comparing an area to zero or to an epsilon. Slack is a fraction of the ring's own extent,
   so no absolute threshold in square degrees has to be justified across countries that
   differ by three orders of magnitude in size.
2. `--points-per-region` defaults to **8**, the value the convergence measurement chose and
   the value the committed mapping was built at.
3. Provenance publishes **two** digests: `payload_sha256`, which records what arrived, and
   `content_sha256`, computed over the response with GeoServer's `timeStamp` removed, which
   is the one a reviewer can recompute.

### Why

An exact comparison with `0.0` is the wrong test for "is this division safe", and it was
not a theoretical wrong: on real fetched boundaries it produced 17 centroids outside their
own bounding box, one of them at latitude 409. But a tolerance would have been the wrong
answer too — a tolerance needs a scale, and an area in square degrees has no scale that is
right for both São Tomé and the DRC. The bounding box is not a threshold at all: the area
centroid of a simple ring lies inside its convex hull as a matter of geometry, so testing
containment tests validity, and the fallback (the vertex mean) is inside the hull by
construction. Prefer an invariant to an epsilon wherever one exists.

The other two are the same mistake in a different place: a claim in the artefact that the
code did not support. A default that disagrees with the committed file means the file cannot
be rebuilt from its own script; a digest that changes on every fetch of unchanged data means
the field cannot answer the question it exists to answer. Both were found by *actually
re-running the build* rather than by reading it, which is the general lesson — a build script
that has only ever been run with arguments has never been tested.

### What follows

- Five tests were added, each shown failing against the pre-fix code before the fix was
  restored, two of them driven by rings quoted verbatim from the payload rather than
  constructed. The suite is 1 273 passed / 3 skipped / 2 xfailed at 91.85 %.
- The rebuilt mapping is identical to the committed one in every published field. The fix
  changed no coordinate; that was predicted from the weights and then verified.
- `payload_bytes` reported the re-serialised length (41 052 731) rather than the wire
  length (36 968 658). I first recorded this as cosmetic and left it; that judgement was
  wrong and a review of the branch was right to press it. It sits immediately beside
  `payload_sha256`, which *is* the digest of the literal bytes, so the two fields described
  different objects and a reviewer had no way to tell which to trust — the same defect as
  the one above, one field to the left, which I had just diagnosed without recognising.
  Fixed structurally: `payload_record(raw: bytes)` in `src/dse/ingest/geography.py` derives
  the size and both digests from one `bytes` object, so they cannot disagree. It lives in
  the library rather than the build script so that `mypy --strict`, `bandit` and the
  data-flow check cover it and the tests can import it.
- The exact-zero guard is **gone**, not merely bypassed. Keeping `if area == 0.0` in front
  of the division was the first attempt and the gate flagged it again on the same rule,
  correctly: an exactly-zero area divides to nan with a zero numerator and to ±inf without
  one — both occur among real rings — the numerator is always a `numpy.float64` so nothing
  raises, and over the 9 626 rings the 36 that reach that division are unaffected by the
  guard's removal. A float equality that decides nothing is worse than none, because it
  reads as though the scale question had been answered.
- One claim made in passing was wrong and is corrected in `ENVIRONMENTAL_DATA.md`: the
  finiteness check is redundant with the bounding box, which is two-sided and rejects
  ±inf and nan on its own. Deleting `isfinite` fails no test. The box is the load-bearing
  check; `isfinite` is kept for clarity. Worth recording because the opposite
  simplification — keeping `isfinite` and dropping the box — would be a serious regression.
- **The same pattern exists elsewhere and is recorded here as a follow-up, not fixed.**
  Grepping for exact float-zero comparisons in front of a division found three that guard a
  *p-value*: `evaluation/statistics.py:204` and `:344`, and `eval/metrics.py:528`, each
  `if se == 0.0:` standing in front of `z = diff / se` or `t = mean_diff / se`, where `se`
  comes from a variance built by cancellation (`cov[0,0] + cov[1,1] - 2*cov[0,1]`). A
  variance that is tiny rather than exactly zero does not trip the guard and yields an
  enormous `z` and a p-value of effectively 0 — a *fabricated significant result* comparing
  two models, which is a worse outcome than a misplaced centroid and is not detectable by
  looking at the number. These were not touched: they are Layer 4 statistics, unrelated to
  this change, and they need their own measurement of whether the cancellation is reachable
  on real fold data before anyone decides what the right guard is.
- Worth noting how this was found: a **static gate**, not a test. `ruff`, `mypy --strict`
  and `bandit`, which this project already runs on every change, do not look for it.
