# Review of PR #8 — the Layer 3 back-test

**27 December 2026.** Reviewed at commit `fa5074a` on `feat/layer3-backtest`, against
`data/who/` directly rather than against what the code looks like it does. Every number
below was recomputed in this review; none is quoted from the pull request.

**The headline finding is that the published negative result does not survive.** It was
produced by fitting a component the architecture refuses, read from a marker the knowledge
base grades for a *different drug*, on a sample that requirement cut by three quarters.
With that component removed the model neither beats the pooled rate nor loses to it: the
difference is inside its own interval for both therapies. That is a weaker claim than
"Layer 3 loses" and a weaker claim than "Layer 3 works", and it is the one the evidence
supports.

What did **not** change: the baseline is honest, the split does not leak, the optimiser is
not the problem, the rounding is harmless, and the 87.1% signal figure is right. Four of
the seven things the review was asked to suspect were refuted by measurement, and they are
written up below beside the ones that were confirmed.

---

## F1 — `pfmdr1` copy number stood for lumefantrine, and it is mefloquine's marker

**Severity: decisive. This is the finding that moves the result.**

The runner wrote the pairing down by hand:

```python
"genes": {"artemisinin": "pfk13", "lumefantrine": "pfmdr1"},
"inverted": ("lumefantrine",),
```

Three separate things are wrong with the second entry, and each alone is enough.

**The download contains no `pfmdr1` point mutation at all.** Measured against the committed
workbook, the whole of its `pfmdr1` vocabulary is two labels:

| gene | `MM_TYPE` | rows | genotype labels |
|---|---|---:|---|
| `pfk13` | Pfkelch13 | 4 432 | codons |
| `pfmdr1` | **Pfmdr1 amplifications** | 649 | `MC` (173), `WT` (476) |
| `pfcrt` | Pfcrt K76T | 271 | `Pfcrt` (205), `WT` (66) |
| `pfplasmepsin2-3` | amplifications | 692 | `MC`, `WT` |

So `pi_lumefantrine` was the fraction of isolates carrying extra *copies* of `pfmdr1`. The
module's own reader says so in its docstring — "there are no `pfmdr1` *point* mutations, so
lumefantrine's `N86` wild-type selection gets none either" — and the back-test joined to it
anyway.

**The knowledge base grades `pfmdr1` copy number for mefloquine, and for no other drug.**
Read back from `data/knowledge/antimalarial_resistance.yaml`:

| drug | gene | mutation | kind | strength |
|---|---|---|---|---|
| mefloquine | `pfmdr1` | — | **copy_number_amplification** | listed_molecular_marker |
| lumefantrine | `pfmdr1` | N86 | wild_type_allele_selection | yet_to_be_validated |
| lumefantrine | `pfmdr1` | — | allele_selection | yet_to_be_validated |
| amodiaquine | `pfmdr1` | N86Y | point_mutation | yet_to_be_validated |
| amodiaquine | `pfmdr1` | — | allele_selection | yet_to_be_validated |

A frequency table keyed by *gene* cannot tell copy number from a codon, so the gene symbol
matched and the join succeeded. This is `BACKTEST_DESIGN.md` section 4's error — `pfk13`
applied to atovaquone-proguanil — one layer further in and harder to see, because this time
the gene really is one the drug is exposed to; it is the *kind of change* that belongs to
another drug.

**Neither partner drug has a marker the architecture will read.** Both are graded only
`yet_to_be_validated`, which is outside `ACCEPTED_STRENGTHS`, and `assemble_component`'s own
docstring already states the consequence: *"Those conditions exclude today's
artemisinin-based combinations as a pair: the partner drugs' markers are graded
`yet_to_be_validated`, so the partner component refuses."* The back-test bypassed a refusal
the codebase documents, and cited `_direction_is_inverted` as its authority for doing so —
a function that is never reached for lumefantrine, because `_accepted_markers` raises three
lines earlier.

### What it cost

Requiring a `pfmdr1` survey inside each arm's span is what shrank the sample, and the arms
it kept are not a random subset:

| artemether-lumefantrine arms | arms | patients | pooled failure | mean `pfk13` mutant fraction |
|---|---:|---:|---:|---:|
| with a `pfk13` survey | 400 | 28 694 | 2.38% | 0.075 |
| …of those, also `pfmdr1`-surveyed | 165 | 11 533 | 2.77% | **0.121** |
| …`pfk13` only, no `pfmdr1` | 235 | 17 161 | 2.13% | **0.042** |

Countries that run amplification surveys are the high-`pfk13` ones. So the published test
ran on 28 of 49 countries, selected towards resistance, with a predictor that was the
*complement* of a marker belonging to a drug not in the therapy. Both reported figures —
152 arms for AL, 34 for ASAQ — are that subset.

### The fix

`dse.decision.assemble.resolve_component_marker` now exposes the three checks
`assemble_component` already made, plus one it could not make alone: a `measured_kinds` map
saying what kind of change a source actually counted. `who_threats_map.MEASURED_MUTATION_KIND`
supplies it, derived from `MM_TYPE_TO_GENE` and `AMPLIFICATION_TYPES` so a future download
carrying `pfmdr1` codons changes it by changing those. `backtest.readable_components` resolves
a list of **drugs** to genes and orientation; the runner no longer names a gene anywhere.
Both partner drugs are now refused out loud, with WHO's reason printed.

---

## F2 — `inverted` is a change of coordinates, and was reported as a correction to a score

**Severity: high. It is the sentence the pull request rests its credibility on.**

Section 8.4 says the first run pooled both therapies and mis-read the direction, that
`inverted` is the correction, and that **"The negative result above is from the corrected
run."** For a single therapy fitted on its own — which is what the code now does —
orientation cannot change any number. From the model's own algebra:

```
P · (1 + (r − 1)(1 − π))  =  (P·r) · (1 + (1/r − 1)·π)
```

so `π → 1 − π` maps onto `P → P·r`, `r → 1/r`, with the same likelihood, the same
predictions and the same scores. Measured, not argued:

| artemether-lumefantrine | log score | Brier | fold ratios |
|---|---:|---:|---|
| as committed (`inverted`) | −0.14084 | 0.004266 | 0.25, 0.20, **50.00**, 0.21, 0.07 |
| orientation removed | −0.14089 | 0.004274 | 4.07, 4.97, **0.00**, 4.75, 13.58 |

Identical to four decimal places, and `0.1027 × 0.246 = 0.0253 ≈ 0.0252`, `1/0.246 = 4.07` —
the stated transform exactly. The residual difference in the fifth decimal is the
optimiser stopping in slightly different places on the same surface.

Two consequences follow, and the second is worse than the first.

1. Section 8.4's "the negative result is from the corrected run" is true only in the sense
   that the run came after the change. The change could not have altered it. Pooling the
   therapies was a real error; the orientation flip that was presented as its remedy did no
   work, and the "protective ratio of 0.20" cited as "the inversion showing through the
   error" is the same fit written in the other coordinates.
2. **Section 8.2's evidence of non-identification is largely an artefact of the printing.**
   "A parameter that moves between 0.07 and 50" is the inverted coordinates. In the upright
   ones the same five folds give 4.07, 4.97, 4.75, 13.58 and one failure — four values
   within 20% of each other. The likelihood is not nearly as flat as the pull request says.
   Why the inverted coordinates look worse is itself measurable: `pi_lumefantrine` as
   committed has median **0.998** and mean 0.939, so `P` and `r` enter almost only as their
   product and are nearly aliased, which is a property of the parameterisation and not of
   the data.

**Fix:** the invariance is derived in the module docstring, and
`test_reading_a_component_backwards_cannot_change_the_fit` asserts the likelihood, the
predictions and the parameter transform, so the claim cannot be made again.

---

## F3 — a fit resting on its bound was printed as an estimate

**Severity: medium.** One of five AL folds returned `lumefantrine x50.00`, which is exactly
`RATIO_CEILING`; ASAQ fold 5 returned `artemisinin x0.00`, exactly the lower bound. L-BFGS-B
reports `success` at a boundary optimum, so `PhiFit.converged` was `True` and nothing
distinguished those two numbers from the interior fits beside them. A boundary solution is
where the likelihood was still rising when the bound stopped it: it is the bound, not a
measurement.

**Fix:** `PhiFit.at_bound` names every parameter on a bound, `describe()` prints
`[AT BOUND: …]`, and the fit logs a warning. The two folds above now say so.

---

## F4 — the split tests pass by construction; the leak they guard was untested

**Severity: medium.** `region_folds` builds `train` as `~isin(held)` and `test` as
`isin(held)`, so

```python
assert set(train["region_code"]).isdisjoint(set(test["region_code"]))
```

is a property of `pandas.Series.isin` and no bug in this module could falsify it. The same
goes for `test_every_arm_of_a_held_out_country_is_held_out_together`. They pin the contract
but are not evidence.

The leak would live in `run_backtest`, which decides what each fit is trained on and what it
is scored on, and nothing tested that. Verified by mutation on the committed code:

| mutation | tests failing, before | after |
|---|---:|---|
| `fit_failure_model(test, …)` instead of `train` | **0 of 16** | `test_each_fold_is_fitted_without_the_countries_it_is_scored_on` |
| predict and score on `train` instead of `test` | **0 of 16** | two tests |
| baseline pooled over `frame` instead of `train` | **0 of 16** | `test_the_baseline_run_backtest_reports_is_the_training_pooled_rate` |

`test_the_baseline_never_sees_the_test_side` missed the third because it recomputed the
pooled rate itself and asserted only that its own number differed from the whole-data rate —
true of any subset of a split like that, and it never called `run_backtest` at all. The
reviewer's own worry was exactly right: it passed for an incidental reason.

**Fix:** four tests added that fail on each of the three mutations. The originals are kept,
with a comment saying what they do and do not prove.

---

## F5 — the result was one arbitrary fold assignment, reported to five decimal places

**Severity: medium.** `seed=42` is one of many equally arbitrary splits, and the difference
it reports is not stable across them. For the committed AL configuration the model-minus-
baseline log score runs −0.00443, −0.00452, −0.00724, −0.00798, −0.00914, −0.00920, −0.01172,
−0.01173 across eight seeds: a factor of 2.6, all negative. For the corrected configuration
it changes **sign**: −0.00189 to +0.00057, ahead under 2 of 8. The patient floor moves the
sign too (floor 1: +0.00038; floor 20: −0.00179; floor 50: +0.00060), every interval
straddling zero.

**Fix:** `BacktestResult.difference` is a `ScoreDifference` carrying a **country-clustered**
bootstrap interval — countries, not arms, because arms of one country share its resistance,
policy, season and surveillance effort, and resampling arms would narrow the interval by
exactly the correlation the region split exists to keep out. `describe()` now says
`IS INDISTINGUISHABLE FROM` where the interval contains zero, and the runner prints the eight
seeds.

---

## F6 — calibration and Brier reported different observations

**Severity: low.** `calibration_table` read the rounded `failures`; `_brier` read the
published `failure_rate`. The disagreement is 298 against 297.10 cases, 0.3%, below any
reported precision — but two numbers answering one question differently. `_observed_failures`
now supplies the published rate to both and to the log score; only the likelihood, which
wants a count, still uses the rounded one.

---

## Considered and refuted

A finding that was wrong is worth as much as one that was right, so these are the things
suspected and cleared, with what cleared them.

**The optimiser and the parameterisation are not the problem.** `L-BFGS-B` from a fixed
start was checked against `differential_evolution` over the full box, per fold. All five AL
folds agree to within `1e-6` in negative log-likelihood, including the fold at the ceiling:

| fold | L-BFGS-B nll | global nll | gain |
|---:|---:|---:|---:|
| 1 | 1131.327924 | 1131.327924 | 0 |
| 2 | 1186.434184 | 1186.434184 | 0 |
| 3 | 895.997301 | 895.997301 | 0 |
| 4 | 1178.923148 | 1178.923148 | 0 |
| 5 | 944.994608 | 944.994607 | 1e-6 |

The fits are the global maxima of the stated likelihood. The fold-to-fold swing is not the
optimiser wandering a flat surface; it is F2's coordinates plus one genuine boundary fold.

**The identifiability derivation is correct.** `q_c = a_c·[1 + (r_c − 1)π_c]` and
`F = (Π a_c)·Π[1 + (r_c − 1)π_c]` check out, and `F` depends on the individual `a_c` only
through their product, so `(product_wild_type, r_1…r_C)` is exactly the identified set and
`PhiFit` exposes exactly it. One wording correction: the docstring said the degeneracy holds
"where every `pi_c` is zero"; it holds **everywhere**, which is a stronger statement and the
right reason for the parameterisation. Corrected in place.

**The baseline never touches the test side.** `pooled` is computed from `train` only, and
`test_the_baseline_run_backtest_reports_is_the_training_pooled_rate` now reproduces the
reported number from the training sides alone and shows the whole-data version would differ.
A per-therapy pooled rate was considered as a fairer intermediate baseline and is not one:
each run is already a single therapy, so a per-therapy rate **is** the pooled rate here. The
baseline is also nested inside the model — all ratios at 1 gives `F = P`, whose MLE is the
training pooled rate — so the model cannot lose on the *training* side by construction, and
every loss reported is genuinely out-of-sample.

**The rounding of `failures` is harmless.** Across the 152 arms the largest error is 0.44 of
a case; no arm has a positive published rate that rounds to zero failures; the total is 298
against 297.10 exact. The smallest arm has 21 patients, so no arm is small enough for one
rounded case to matter. The worst relative case is Sudan 2016: 82 patients, 1.0% published,
0.82 cases rounded to 1, a 22% overstatement **of that arm's count**, contributing 0.82 of
10 668 patient-outcomes.

**The 87.1% signal figure is right**, and it is patient-weighted — which the document did not
say. Recomputed on the published rates over the 152 arms: patient-weighted between-arm
variance **0.002998**, binomial noise `Σ nᵢ·p̄(1−p̄)/nᵢ / Σ nᵢ` = **0.000386**, so
**87.13%**. Pooled failure **2.78%** (patient-weighted) and **13 of 152** arms at or above
10% both check out exactly. Unweighted the figure is 85.7%, so the conclusion does not
depend on the weighting. On the corrected samples it is 81.7% (AL, 400 arms) and 67.6%
(ASAQ, 167 arms) — lower, still far above noise. The easy excuse that there is nothing to
predict does not survive in either version.

**Section 5 and the drop counts check out.** 202 arms / 13 498 patients / 33 countries is
AL+ASAQ with both genes surveyed in span and **no** patient floor, reproduced exactly; the
floor then leaves 186 = 152 + 34, matching section 8.5. The brief's 612 and 70 dropped are
the two runs summed: 419 + 193 and 56 + 14.

**The span match, the zero-denominator refusal and the patient floor are sound.** Matching
the whole span rather than the start year is right and is tested. A floor of 20 patients is
arbitrary but not load-bearing: at floors of 1, 10, 20, 30 and 50 the corrected AL difference
is +0.00038, +0.00038, −0.00179, −0.00233, +0.00060, every interval containing zero. It is
reported as a choice, not defended as the right one.

**`1 − wild_type_fraction` includes ungraded codons, and it barely matters.** The back-test's
`pi_artemisinin` is the survey's whole mutant mass, where `assemble_component` would sum only
the graded alleles. Measured: 90.2% of the isolate-weighted `pfk13` mutant mass is an allele
the knowledge base accepts, and `A578S` — graded `not_associated` — is 1.1% of it. Including
it shifts `pi` by about 0.001 against a mean of 0.121. Noted, not changed: using the survey's
own `WT` row needs no knowledge base and cannot double-count, which `build_wild_type_fractions`
argues at length, and the alternative buys 1% at the cost of that property.

---

## The corrected result

Both therapies, artemisinin component only, five region-held-out folds, fitted on training
countries. `lumefantrine` and `amodiaquine` are refused by the knowledge base and the refusal
is printed.

| therapy | arms | patients | countries | model | baseline | difference (95% CI, country-clustered) | ahead under |
|---|---:|---:|---:|---:|---:|---|---:|
| Artemether-lumefantrine | 400 | 28 694 | 49 | −0.11546 | −0.11367 | **−0.00179 [−0.00728, +0.00143]** | 2 of 8 splits |
| Artesunate-amodiaquine | 167 | 13 410 | 30 | −0.08692 | −0.08750 | **+0.00057 [−0.00106, +0.00287]** | 2 of 8 splits |

Brier: 0.002077 against 0.001829 for AL, and 0.000638 against **0.000668** for ASAQ — the
model wins that one. Both log-score intervals contain zero and both sign flips happen between
fold assignments. **Neither therapy shows Layer 3 beating the pooled rate, and neither shows
it losing.**

PR #8's own configuration, re-scored with the interval it lacked, for comparison:

| configuration | arms | model | baseline | difference (95% CI) |
|---|---:|---:|---:|---|
| AL, `pfmdr1` partner (PR #8) | 152 | −0.14053 | −0.12882 | −0.01171 [−0.02363, +0.00022] |
| ASAQ, `pfmdr1` partner (PR #8) | 34 | −0.14643 | −0.11826 | −0.02817 [−0.06624, +0.00000] |

So the artefact is worth about 0.010 of log score in AL and 0.029 in ASAQ — between six and
fifty times the corrected difference, and in a consistent direction. Even at 152 and 34 arms
those intervals graze zero, so PR #8's published figures did not establish a loss either.

### Calibration

The inverted ordering was the pull request's sharpest diagnosis — "13% predicted where 2%
occurs" — and it does not hold up for the therapy where the sample is large enough to
check. Artesunate-amodiaquine, corrected:

| predicted band | predicted | observed | gap | arms | patients |
|---|---:|---:|---:|---:|---:|
| [0.00, 0.02) | 0.0156 | 0.0157 | +0.0001 | 148 | 11 783 |
| [0.02, 0.05) | 0.0291 | 0.0281 | −0.0010 | 19 | 1 627 |

That is well calibrated in both bands, over 13 410 patients. Artemether-lumefantrine still
over-predicts at the top, but far less:

| predicted band | predicted | observed | gap | arms | patients |
|---|---:|---:|---:|---:|---:|
| [0.00, 0.02) | 0.0191 | 0.0319 | +0.0128 | 107 | 8 998 |
| [0.02, 0.05) | 0.0235 | 0.0204 | −0.0031 | 264 | 17 999 |
| [0.05, 0.10) | 0.0772 | 0.0144 | −0.0628 | 21 | 1 318 |
| [0.10, 1.01) | 0.1090 | 0.0237 | −0.0852 | 8 | 379 |

The top band is 8 arms and 379 patients. The −0.0852 gap is real and worth saying, but
"the ordering is backwards" was a four-band pattern driven by the complement of mefloquine's
marker, and one of the two therapies no longer shows it at all.

## What may now be said

- The back-test runs end to end on real WHO data with a split that cannot leak a country,
  and now with a test that would catch it if it did.
- On what the knowledge base permits Layer 3 to read — `pfk13` alone, the partner drugs
  refused — marker frequency is **indistinguishable** from the pooled failure rate on
  held-out countries, for both therapies, in log score, with the sign unstable between
  fold assignments.
- Treatment failure varies between places far beyond sampling noise: 81.7% real signal on
  400 AL arms, 67.6% on 167 ASAQ arms.
- Nothing here establishes that marker frequency is unrelated to treatment failure, and
  nothing here establishes that it predicts it. The test could not decide, and the reason it
  could not is that the only partner-drug marker in the download belongs to a drug that is
  not in either therapy.

Not to be said: that Layer 3 was shown to lose. It was not, by this test or by PR #8's.

## Asked during review: is "artemether-lumefantrine" still the honest label?

Asked by the session that commissioned this review, once the corrected test turned out to be
artemisinin-only. **No, not as section 8 had it, and the wording is now fixed.** Recording the
reasoning rather than only the edit, because the question is a better one than it looks.

The therapy name still earns its place in one role and not in another. It selects **which
arms** — the outcome is the 28-day failure of patients who were given both drugs, and which
drugs those were is part of the datum, not a label on it. What it cannot do is describe
**what was modelled**, which is one component of two. "We tested these two ACTs" and "we
tested the artemisinin component of arms that received them" are different claims, and
section 8 was shaped so a reader would take the first: the result table's leading column was
headed `therapy`, with `Artemether-lumefantrine` under it, and 8.5 read "on 400
artemether-lumefantrine arms, `pfk13` frequency is indistinguishable from the pooled rate".
Each sentence was literally true and the table taught the wrong thing anyway.

The distinction is also sharper than "a component is missing", for two reasons.

**Absent is not weakly measured.** There is no `pi` for the partner half at any value. The
earlier version of the model at least had a number there, wrong though it was; the corrected
one has no term. A reader who takes the result as "the markers were tried and did not
predict" has it backwards for the partner drug, which was never tried.

**The missing half is the half this document measured as mattering.** Section 5 is explicit:
along its top row, where artemisinin is still effective, failure rises 6.5-fold with
partner-drug resistance across 6 957 patients, and the stated mechanism is that `pfk13`
produces delayed clearance while the partner drug produces treatment *failure* — which is the
outcome being predicted. So the model is missing the component the project's own evidence
names as the dominant driver of its own target, and a null result from it carries much less
than a null result would otherwise. That is not a hedge; it is the difference between "the
instrument read nothing" and "the instrument was pointed at the wrong half".

Changed as a result, in `docs/BACKTEST_DESIGN.md` section 8: the result table gained a
`component modelled` column saying **lumefantrine absent** / **amodiaquine absent** and its
first column is now `arms drawn from`; 8.1 opens by naming what is predicted and what from
before any figure; 8.5's claim is scoped to one component and now says outright that *"this
framework was tested on artemether-lumefantrine" must not be written*; and the
not-to-be-claimed list gains the reading this result least supports — "the markers do not
work" — with the reason.

Nothing in the measurements changed, and no figure moved.

## Changed in this review

| file | what |
|---|---|
| `src/dse/decision/assemble.py` | `ComponentMarker`, `resolve_component_marker` — the KB checks, plus the measured-kind check, made public |
| `src/dse/ingest/who_threats_map.py` | `MEASURED_MUTATION_KIND`, derived from the type map |
| `src/dse/evaluation/backtest.py` | `readable_components`; `PhiFit.at_bound`; `ScoreDifference` and `score_difference`; `_observed_failures`; the identifiability and orientation derivations |
| `scripts/analysis/run_backtest.py` | names drugs, not genes; prints refusals, bounds, the interval and eight fold assignments |
| `tests/boundary/test_backtest.py` | 8 tests added, three of them mutation-verified; the construction-true ones annotated; the two that read the real knowledge base guarded with `requires_knowledge_base` so the no-chemistry CI job skips them and keeps the other 22 |
| `docs/BACKTEST_DESIGN.md` | section 8 replaced with the corrected result |
| `docs/DECISIONS.md` | D-28 rewritten; D-29 added |

The pull request is **not** merged, and the branch is pushed for the author to read first.
