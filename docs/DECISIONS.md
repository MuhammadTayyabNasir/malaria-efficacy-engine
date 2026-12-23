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
