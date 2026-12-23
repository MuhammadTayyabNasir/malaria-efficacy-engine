# Audit findings, 22 December 2026

An independent session re-checked seven claimed defects without being told the answers.
Four were confirmed, three were wrong or overstated, and **two defects nobody had named
were found** — both more serious than anything on the original list. Both were then
reproduced here independently before being written down.

## 1. The assay-grouped split does not hold assays out

**Status: confirmed, reproduced, and it affects reported numbers.**

`clean.py:431` reduces each compound's assay set to a single **modal** value:

```python
primary = assays.agg(lambda s: s.dropna().mode().iloc[0] if not s.dropna().empty else None)
n_assays = assays.nunique().clip(lower=1).astype(int)
```

The *count* of assays survives as `n_assays`. The *set* does not. `registry.py:168` then
passes that single column to the splitter.

The irony is in the docstring four lines above the defect, which states the requirement
exactly: *"the modelling table has to remember which assays each compound was seen in."*
It remembers how many, and one of them.

**Reproduced here.** Three compounds, each measured in its own assay plus a shared assay
`X` that is modal for none of them:

```
true assay membership : {'A': ['P','X'], 'B': ['Q','X'], 'C': ['R','X']}
components from modal id      : [0, 1, 2]   -> three separate groups
components from full assay set: [0, 0, 0]   -> correctly joined by X
```

Put A in train and B, C in test: assay `X` is on both sides of the split. That is
precisely the leakage the module exists to prevent.

**Why no diagnostic catches it.** `group_overlap()` compares *component labels*, and
whole components are placed atomically by construction, so it returns 0 **by
definition**. It cannot detect this failure. The scaffold re-check in
`scaffold_assay_split` verifies scaffolds, which are complete, not assays. Every
diagnostic reads clean while the stated invariant is violated. Our own reproduction
confirms `group_overlap()` returns 0 on the leaking split above.

**Where the blame does not lie.** `assay_components` is documented as taking *"a single
assay identifier per compound"* and does exactly that; `grouped.py` is correct. The
information was discarded upstream, so there was never anything better to hand it. This
is a contract defect, not a wiring mistake.

**Consequence.** Any score reported under `assay_group` or `scaffold_assay_group` is not
the assay-disjoint number it is presented as. With the measured assay ICC of 0.466–0.57,
the gap is not likely to be negligible. `artifacts/phase3/baselines.json` also records
`bootstrap.cluster_id = primary_assay_id`, so the **cluster bootstrap inherits the same
flaw** — clusters that are not truly independent give intervals that are too narrow.

**The limitation was half-recorded already.** That same artifact states: *"The clean
table assigns one primary assay ID per molecule. Grouping, held-out assay counts and
bootstrap clustering use these IDs."* True, and published — but then described elsewhere
as an assay-disjoint protocol, which it is not.

**Scale — corrected 22 December 2026.** This section originally said the scale "cannot be
computed here because the cleaned table lives on Kaggle". That was wrong, and it was
repeated twice more in this document. The count was already committed, in
`artifacts/phase3/baselines.json`, published by this project's own Kaggle run:

| task | compounds with `n_assays > 1` | of | share |
|---|---|---|---|
| curated | 18,429 | 48,932 | **37.7%** |
| screen | 73,237 | 203,090 | **36.1%** |

So the defect touches **more than a third of every dataset**, not a corner of it. The
figure is valid despite coming from the pre-fix pipeline, because `n_assays` is precisely
the field that survived the collapse. The lesson is the smaller one and the more
embarrassing: the answer was in a file in this repository, and the claim that it could not
be known was never checked.

## 2. `accept_approximate` is a no-op that still invalidates the cache

**Status: confirmed, traced line by line.**

Approximate relations (`~`) are parsed at `censoring.py:210` into
`CensoredLabel(APPROXIMATE, None, None, None)` — **no bound**. At `clean.py:523`:

```python
is_censored_row = frame["censored_outcome"] != str(CensoredOutcome.NOT_CENSORED)
```

`APPROXIMATE` is not `NOT_CENSORED`, so approximate rows *are* censored rows, and
having no bound they fall into `drop_unusable` and are removed at **line 534** — before
line 544 ever consults `config.accept_approximate`.

So the flag cannot do anything. Both settings produce identical output. But it *is*
included in the stage hash (`runner.py:165`), so flipping it discards every cached stage
and recomputes the pipeline to arrive at the same answer.

The quieter risk: a "with and without approximate measurements" sensitivity analysis
would show no difference, and the natural reading of that is *"approximate values do not
matter"* when the truth is *"they were never included."*

## What the audit got wrong

Recorded because an audit that is never wrong is not being read carefully.

- **The "region frequency artefact"** argued in `EPIDEMIOLOGY_JOIN.md` does not hold. In
  a complete cross product every compound appears in the same number of region-years, so
  there is no per-compound frequency to exploit. The conclusion there stands on other
  grounds, but that particular argument should be dropped. The audit also pointed out two
  genuinely fatal consequences the document missed: joining ~10³ compounds against ~110
  region-years would make every bootstrap interval roughly 10× too narrow, and since every
  splitter works on row positions, one compound would occupy ~110 rows and land in both
  train and test.
- **"`PredictionRequest` appears only in tests"** was wrong: `scripts/smoke.py:110` uses
  it too. The conclusion — no serving layer in `src/` — stands.
- **"Nothing imports the tuberculosis study"** was wrong: the Kaggle runner imports it,
  and `STUDY = StudyConfig.model_validate(...)` executes at import, so the configuration
  is known-valid. It is simply not validated in CI.

## What the audit checked and found sound

Worth recording, so these are not re-litigated: the unit arithmetic in `censoring.py`,
including the log-space mass-concentration fallback and all four strict and non-strict
bound rules — in particular the inequality direction whose reversal would silently flip
every inactive compound to active. And no fit-before-split leakage anywhere:
featurisation is per-molecule, there is no global imputation, and thresholds are fixed.

---

# Fixes, 22 December 2026

Both defects are fixed. What follows is what changed and what is still outstanding,
including the numbers that these fixes invalidate.

## 1. The assay footprint is now preserved and grouped on

The clean table carries a new column, **`assay_ids`**: every assay the compound was seen
in, sorted and `|`-joined. `dse/contracts/assays.py` owns the encoding and refuses an
identifier containing the separator rather than escaping it, because a mangled identifier
reintroduces precisely the leak the column exists to prevent.

`primary_assay_id` survives, demoted in its own schema docstring to *reporting only*, and
`n_assays` with it.

> **Correction, 22 December 2026.** This paragraph originally ended "Nothing groups on
> them." That was false when written. `registry.py` guards only the two library
> splitters, and neither script that produces this project's published numbers goes
> through the registry: `kaggle/baselines/malaria-baselines.py` and
> `scripts/analysis/remeasure.py` both still read `primary_assay_id` and fed it to
> `assay_components`. The Kaggle script additionally pinned `REVISION` to a commit
> predating the fix, so re-running it would have reinstalled the pre-fix library and
> reproduced the leak exactly. Both are fixed in the follow-up commit; the original claim
> was a `src/`-only sweep presented as a repository-wide one.

- `splits/grouped.py::assay_components` now takes the footprint, documents why a single
  identifier is a *different and wrong* grouping rather than a weaker one, and accepts a
  bare identifier so existing callers still work.
- `pipeline/registry.py` passes `assay_ids` to both assay splitters and **raises** when
  the column is absent. There is deliberately no fallback to `primary_assay_id`: a silent
  fallback is the defect.
- `pipeline/runner.py::_bootstrap_clusters` takes the connected components of the
  footprint for the cluster bootstrap. Factorising the column would resample two compounds
  sharing one assay as independent clusters, which the assay ICC of 0.466 rules out. Both
  study configurations now set `group_column: assay_ids`.
- `scripts/smoke.py` now bridges two assays in its fixture. With one assay per compound —
  as it was — the gate passes on the broken grouping, which is how the defect survived.

### What this invalidates

The phase-3 `assay_group` (AUROC 0.816) and `scaffold_assay_group` (0.771) figures were
produced by the modal grouping and are **not** the assay-disjoint numbers they were
presented as. Their confidence intervals used `primary_assay_id` as the cluster id and are
narrower than the data supports. `artifacts/phase3/baselines.json` states as much in its
own provenance field.

**No corrected figure is recorded here**, because the corrected grouping has not been
run. The *scale* is known and is large: 37.7% of curated and 36.1% of screen compounds
have `n_assays > 1` (table above).

**Correction: "scaffold-only and random splits are unaffected" is true only of the point
estimates.** `BootstrapConfig.group_column` is one study-level setting and
`runner._evaluate` applies it to every protocol, so every published interval was clustered
on the modal identifier:

| task | protocol | `n_clusters` over ~4,894 test rows |
|---|---|---|
| curated | scaffold | **926** |
| curated | random | **1,227** |
| curated | assay_group | 714 |
| curated | scaffold_assay_group | 487 |

926 and 1,227 clusters is assay clustering, not row resampling. The scaffold split's own
partition never touches `primary_assay_id`, so 0.827 and 0.872 stand as point estimates —
but the scaffold AP intervals quoted in `FINDINGS_PHASE2.md` carry the withdrawn defect.
The conclusion they support (no model ranking is justified) survives, because wider
intervals overlap more; the evidence cited for it does not.

No statistical test is contaminated: `delong_test` exists but appears nowhere in
`artifacts/phase3/baselines.json`, so no published comparison used it.

### The risk that was already named and is now live

`grouped.py`'s module docstring warns that transitive closure over a large public dataset
tends to produce one giant component, and `InfeasibleGroupingError` names the size rather
than falling back to a leaking split.

**Footprint components are provably coarser than modal ones**, so this can only become
more likely, never less. `clean.py` computes the modal identifier as `mode()` of the
footprint, so it is a member of it; every edge of the modal graph is therefore an edge of
the footprint graph, and transitive closure is monotone in the edge set. The two groupings
cannot be incomparable: modal components refine footprint components.

Saying this "makes that outcome possible" understated it. For the **screen** regime it is
forced: `regime_summary.screen.assays = 4` — the whole regime is four assays — with 73,237
multi-assay compounds, so those four nodes are one component and the largest group is
~100%. Both screen assay protocols become infeasible (`scaffold_assay_group` already is).
For **curated `scaffold_assay_group`** the modal grouping already sits at 75.1% against an
80% bound, so the corrected figure is at least 75.1% and very likely over it. Only curated
`assay_group` (26.1% under modal grouping) is genuinely open, and a random-graph estimate
over ≥18,429 bridging edges on ≤6,359 assay nodes points to collapse there too — that last
step is a heuristic, not a measurement, and is labelled as one.

Two things about how that failure actually surfaces, which the first draft of this section
got wrong:

- **The run does not stop.** `runner.py` catches `InfeasibleGroupingError`, records the
  message in `SplitData.skipped`, logs a warning and continues. `Pipeline.run()` returns
  normally. Only `Evaluation.rank` raises.
- **A caller that reads `evaluation.scores` alone sees a protocol silently absent.** The
  honest "infeasible" status in the phase-3 artifact came from the Kaggle script recording
  it itself.

  > **Correction, 23 December 2026.** This bullet first said *"Nothing in `src/` or
  > `scripts/` reads `Evaluation.skipped`."* That was wrong, and checking it took one
  > grep. `runner.py:130` reads it to build `rank`'s error message, and
  > `kaggle/tuberculosis/tuberculosis-framework.py:175` publishes the whole mapping
  > beside the scores. The defect is narrower than the sentence claimed, and stating it
  > too broadly made it sound like nobody had thought about it, which is not true and is
  > unfair to the code. What is genuinely true is the sentence that remains: a caller who
  > *iterates* `scores` to build a table omits whatever was skipped, the table comes out
  > shorter, and nothing in it says why. `rank` surfaces the reason only if you already
  > suspect a specific protocol and ask for it by name.

A further consequence worth deciding in advance: screen's intervals already rest on 2
clusters, and with one component they degenerate to **zero width** — every bootstrap draw
becomes the identical row set. The corrected clustering does not repair screen's
intervals; it removes them.

## 2. `accept_approximate` now decides something

Rule C3's policy step moved into `clean.py::_apply_censored_policy`. An approximate row
that carries a point `pchembl_value` is now exempt from the "censored but no usable bound"
drop when the flag is on, so the flag reaches a frame that still contains the rows it
governs. With the flag off, behaviour is unchanged: the default dataset is identical.

An approximate row with no point value is still dropped — `~` bounds nothing, so there is
nothing to admit. `tests/boundary/test_approximate_relations.py` asserts the two settings
produce different tables, which is the property the flag's existence rests on.

## Regression tests

`tests/boundary/test_assay_footprint.py` (22 tests) and
`tests/boundary/test_approximate_relations.py` (4). The decisive one is
`test_a_shared_assay_joins_compounds_whose_modal_assays_differ`, which fails on the old
grouping. `test_group_overlap_cannot_see_the_defect_so_the_footprint_must_be_checked`
records why no existing diagnostic caught this: `group_overlap` compares component labels,
whole components are placed atomically, so it returns zero whatever the labels mean.

Suite: 827 passed, 2 skipped, 2 xfailed. Coverage 90.9%. Ruff, black, mypy and the
data-flow gate pass. Smoke passes.

## Still outstanding

1. ~~Measure the scale.~~ **Done** — it was already in the repository: 37.7% curated,
   36.1% screen.
2. **Re-run phase 3** with the corrected grouping, and publish the comparison rather than
   quietly replacing the old figures. Expect `screen` to come back infeasible and decide
   beforehand what is reported in its place.
3. ~~Decide what a zero-width interval prints as.~~ **Decided and implemented** — D-15.
   Below the identifiability floor (five clusters at alpha = 0.05, derived from the
   `C(2k-1, k)` resample count) the point estimate is reported and the interval is
   withheld with a stated reason. Screen will therefore return point estimates and no
   intervals, which is the honest form of that result rather than a cosmetic one.
4. ~~Make `Evaluation.skipped` readable.~~ **Done** — D-16. `Evaluation` gained
   `complete`, `require_complete(allow=...)` and `summary()`. Skipping is still permitted,
   because an infeasible grouping is often the correct answer, but it now has to be
   acknowledged in code rather than inferred from an absence. See the correction above for
   what the original wording of this item got wrong.
5. The epidemiology layer, the serving layer, and the rest of the review list.
