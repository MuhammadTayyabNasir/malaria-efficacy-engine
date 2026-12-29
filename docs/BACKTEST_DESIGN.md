# The back-test: what the data allows, measured before anything was built

**27 December 2026.** The back-test is the only honest validation of this project's claim.
Everything else measures whether the pipeline is internally consistent; this measures
whether it is *right*. Before writing it, I measured what the data permits, because a
design chosen first and checked afterwards is how a result gets fitted to a method.

Every figure below came from a command run against `data/who/`. Nothing here is assumed.

## 1. What the back-test has to do

Take a place and a date where WHO recorded what actually happened. Hide that outcome. Give
the framework only what was knowable **before** it. Ask: will this drug work here? Compare.

> **Corrected after review, 29 December 2026.** From PR #8 until this correction, that second sentence
> was **not true of the code**. `_mutant_mass` averaged molecular-marker surveys over each
> clinical arm's **own span** — every surveyed year from `year_start` to `year_end`
> inclusive — so an arm that ran 2020–2022 was scored against the 2020, 2021 and 2022
> surveys of its own country. At deployment, when someone asks "will this therapy work here
> in 2027?", the 2027 surveys do not exist. The contemporaneous join measures whether local
> genotype mixture and observed failure **move together**; it cannot measure whether one
> **predicts** the other, and every number this document published before section 8.6 is of
> the first kind. The lag now exists (`survey_years`, `window="prospective"`), the
> prospective run is the headline, and section 8.6 reports both.

The model is `q_c = Σ_k π_ck · φ_ck` per component, and `F = Π_c q_c` across components —
an ACT fails only if **both** halves fail. `π` comes from Layer 3; `φ` is the probability
that one component, alone, fails against one genotype class.

## 2. The blocker, stated plainly

`φ` is measured at the wild-type end only: **0.0162** for artemether-lumefantrine across
13 973 patients (D-25, corrected by PR #5). `φ` for the mutant classes is **assumed**, and
`require_clinical_phi` refuses to assemble a therapy without it rather than inventing one.

So the back-test cannot simply *run* the framework — the resistant end of its own model is
missing. The back-test must therefore **estimate `φ` from a training split and predict on
held-out regions**, which is a stronger test anyway: a fitted parameter that fails to
transfer is a finding, where an assumed one is only an opinion.

## 3. Which therapies can be tested, and which cannot

A therapy is testable only if **every** component has a gene the WHO download carries.

| | |
|---|---|
| Genes downloadable | `pfcrt`, `pfk13`, `pfmdr1`, `pfplasmepsin2-3` |
| Genes the knowledge base grades but WHO does not publish here | `pfcytb`, `pfdhfr`, `pfdhps` |
| Drugs the knowledge base names but grades **no** gene for | primaquine, pyronaridine, quinine, tafenoquine |

> **Added after review, 27 December 2026.** "Downloadable" in that first row is a gene
> symbol and nothing more, and reading it as a usable marker is what went wrong in section
> 8. The download measures `pfmdr1` **only as copy number** (173 `MC` rows against 476 `WT`,
> no codon anywhere) and `pfcrt` **only at K76T**. The knowledge base grades `pfmdr1` copy
> number for **mefloquine**; it grades lumefantrine against N86 and amodiaquine against
> N86Y, both point mutations, both absent from this download and both only
> `yet_to_be_validated`. A frequency keyed by gene cannot tell a codon from a copy number,
> so the symbol matches and the join succeeds. The check is now
> `MEASURED_MUTATION_KIND` passed to `resolve_component_marker`, and the honest row reads:
> **no partner drug of either testable ACT has a readable marker here.**

**Eligible: 881 arms, 60 771 patients.** Artemether-lumefantrine (627 arms, 42 229
patients) and artesunate-amodiaquine (241 arms, 17 903) carry essentially all of it.

**Excluded: 118 arms, 8 282 patients**, each for a stated reason — artesunate+SP and
amodiaquine+SP need `pfdhfr`/`pfdhps`; atovaquone-proguanil needs `pfcytb`/`pfdhfr`;
AL+primaquine and artesunate-pyronaridine contain a component whose resistance this project
grades nothing for.

A drug with no graded gene is **not** a drug with no resistance. It is a drug whose
resistance cannot be read, and admitting it would be answering from ignorance. My first
pass got this wrong — an empty gene set passed as "no genes needed" — and the error is
recorded here because it is the same error in a different coat as D-24's.

## 4. The mistake that proved the architecture

My first measurement applied `pfk13` to every therapy and found failure rising with
resistance across five bands and then **collapsing** in the sixth: 0.57 % failure where over
90 % of isolates carried a `pfk13` mutation.

Those four arms are **atovaquone-proguanil in Cambodia, 2014**. Atovaquone does not act
through the artemisinin pathway at all — the knowledge base grades it against `pfcytb`. A
`pfk13` frequency of 0.91 says nothing whatever about whether it works.

The anomaly was in the question, not the data. This is precisely what Layer 2 exists to
prevent, and the architecture caught an error made by the person using it.

## 5. What the evidence actually looks like

Requiring **both** components' markers inside each arm's own span leaves **202 arms,
13 498 patients, 33 countries**. Patient-weighted 28-day failure:

| | partner 0.00–0.02 | partner 0.02–0.20 | partner 0.20–1.00 |
|---|---|---|---|
| **artemisinin 0.00–0.02** | 0.0116 (n=4 811) | 0.0199 (n=1 159) | **0.0760** (n=987) |
| **artemisinin 0.02–0.20** | 0.0429 (n=2 689) | 0.0181 (n=1 267) | 0.0109 (n=643) |
| **artemisinin 0.20–1.00** | 0.0278 (n=864) | 0.0456 (n=679) | 0.0300 (n=399) |

Two things follow, and the second is the uncomfortable one.

**There is signal, and it sits where the literature says it should.** Along the top row —
artemisinin still effective — failure rises **6.5-fold** with partner-drug resistance,
0.0116 → 0.0199 → 0.0760. In an ACT the artemisinin clears the bulk of the parasites
quickly and the partner drug eliminates what remains, so partner-drug resistance is the
dominant driver of *treatment failure*, while `pfk13` shows up as delayed clearance. The
top row is that mechanism, visible in 6 957 patients.

**The table is not monotone in two dimensions.** The artemisinin-high rows wander, and
their cells hold 399 to 864 patients. At that size the wandering may be interaction, may be
confounding by country and era, or may be noise. **It is not yet possible to say which**, and
no figure in this document should be read as though it were.

## 6. The design this evidence permits

1. **Scope.** Artemether-lumefantrine and artesunate-amodiaquine, 28-day PCR-corrected, the
   202 arms with both genes surveyed inside their own span. The wider 881 arms are available
   for a single-component sensitivity check, not for the main test.
2. **Split by region, never at random.** The same country appearing on both sides would let
   the model memorise a place instead of learning a mechanism — the Layer 3 form of the
   leak that group-aware splitting already prevents in Layer 1.
3. **Fit `φ` per genotype class on training regions only**, then predict held-out regions.
4. **Report calibration, not accuracy.** The output is a probability. Predicted-versus-
   observed over bins, with cluster bootstrap intervals by region, is the result; a single
   score would hide exactly the failures that matter here.
5. **Compare against a baseline that ignores Layer 3**, namely the pooled failure rate. If
   adding epidemiology does not beat the pooled mean, *that is the finding*, and it is the
   one the project's whole contribution rests on.

> **Added after review, 27 December 2026.** Commitment 1 did not survive its own
> architecture and is left standing as written, because a pre-registered design that gets
> edited after the result is no longer one. What the review established is that the "202
> arms with both genes surveyed" cannot be assembled at all: the second gene is
> `pfmdr1` copy number, which belongs to mefloquine. The test as actually run therefore
> covers the artemisinin component alone — 400 artemether-lumefantrine arms and 167
> artesunate-amodiaquine arms, the wider sample commitment 1 reserved for a sensitivity
> check. Commitments 2 to 5 are unchanged and were all kept. Section 8 reports the
> consequence; `docs/REVIEW_PR8.md` reports the measurement.

## 7. What must not be said until it has run

No pooled number from this source is "antimalarial efficacy". `phi_wild_type = 0.0162` is a
measurement of one end of one model, not a validated prediction. Until section 6 runs and
section 4's class of error has been checked for again, the framework **speaks** but has not
been shown to be **right**.

---

## 8. The result, 27 December 2026 — corrected

> **Superseded in part, 29 December 2026.** Every figure in sections 8.1 to 8.5 was produced
> by the **contemporaneous** join, which section 1 now states is a measure of association
> rather than of prediction. They are kept unchanged, relabelled, because a result that is
> quietly restated after a correction is how the correction gets lost. **Section 8.6 carries
> the prospective result and it is the headline.**

**This section was rewritten after review.** The figures first published here were produced
by a configuration the architecture refuses, and they are not the result of this test. They
are kept in `docs/REVIEW_PR8.md`, beside the measurement that disqualified them, because
deleting a wrong number is how the next person repeats it.

What was wrong, in one paragraph. The runner paired lumefantrine and amodiaquine with
`pfmdr1` by hand. The WHO download measures `pfmdr1` **only** as copy number — 173 `MC` and
476 `WT` rows, no codon anywhere — and the knowledge base grades `pfmdr1` copy number for
**mefloquine**, grading lumefantrine against N86 and amodiaquine against N86Y, both point
mutations the download does not carry, and both only `yet_to_be_validated`, which is below
`ACCEPTED_STRENGTHS`. So `assemble_component` refuses both partner drugs and always did;
the back-test went round it. Requiring an amplification survey inside each arm's span also
cut the sample from 400 arms to 152, towards the high-`pfk13` countries that run those
surveys. Section 4's error, one layer in.

### 8.1 What the test says now

**What is being predicted and what from, said before any number.** The outcome is the
28-day failure of the **whole therapy**, in patients who received both of its drugs. The
model has **one** of its two components: `pfk13`, standing for the artemisinin. The partner
drug is not weakly measured here, it is **absent** — the knowledge base grades no readable
marker for lumefantrine or amodiaquine, so there is no `pi` for that half of the model at
any value. Every row below is therefore *the artemisinin component, scored against the
failure of a two-drug therapy*. Where a row says "artemether-lumefantrine" it names which
arms were drawn on, not what was modelled.

Five region-held-out folds, fitted on training countries. The refused component is printed
with WHO's reason each run. **Both rows below are contemporaneous: each arm was scored
against surveys inside its own span, which is association and not prediction.** Section 8.6
reports the same two therapies under a prospective join.

| arms drawn from | component modelled | arms | patients | countries | model log score | baseline log score | difference, 95% CI | model Brier | baseline Brier |
|---|---|---:|---:|---:|---:|---:|---|---:|---:|
| Artemether-lumefantrine | artemisinin (`pfk13`) — **lumefantrine absent** | 400 | 28 694 | 49 | −0.11546 | −0.11367 | −0.00179 [−0.00728, +0.00143] | 0.002077 | **0.001829** |
| Artesunate-amodiaquine | artemisinin (`pfk13`) — **amodiaquine absent** | 167 | 13 410 | 30 | −0.08692 | −0.08750 | +0.00057 [−0.00106, +0.00287] | **0.000638** | 0.000668 |

That asymmetry is not a detail, because section 5 of this document measured which half
matters for *this* outcome: along the top row of its table, where artemisinin is still
effective, failure rises 6.5-fold with partner-drug resistance, and the mechanism is that
the artemisinin clears the bulk of the parasites while the partner eliminates what remains,
so `pfk13` shows up as delayed clearance and the partner drug as treatment failure. The
model is missing the component this project's own evidence names as the dominant driver of
the thing it is predicting. Read section 8.5 with that in front of it.

The interval is a bootstrap over **countries**, not arms: arms of one country share its
resistance, its treatment policy, its season and its surveillance effort, so resampling arms
would narrow this by the very correlation the region split exists to keep out.

Both intervals contain zero. Under eight different fold assignments the model comes out
ahead under two, for each therapy, and the sign of the difference turns over between them.
Artesunate-amodiaquine wins on Brier; artemether-lumefantrine loses on it.

**The finding is that the test could not decide.** Commitment 5 of section 6 said that if
adding epidemiology does not beat the pooled mean, that is the finding. It does not beat it.
It also does not lose to it, and saying it loses would be the same kind of over-reading in
the other direction — which is what the first version of this section did.

### 8.2 The fits, and which numbers are not estimates

```
Artemether-lumefantrine          Artesunate-amodiaquine
  product 0.0192  x1.52            product 0.0159  x4.30
  product 0.0223  x2.94            product 0.0163  x4.28
  product 0.0180  x4.42            product 0.0131  x6.18
  product 0.0206  x8.27            product 0.0128  x7.44
  product 0.0212  x3.56            product 0.0134  x4.04
```

The wild-type product is stable to about 10% across folds in both therapies. The ratio is
not: 1.52 to 8.27 for AL, 4.04 to 7.44 for ASAQ. Every ratio is above 1, so the direction is
consistent — more `pfk13` mutant, more failure — and the magnitude is not pinned down.

The earlier version of this section reported ratios "between 0.07 and 50" as proof of a
near-flat likelihood. That range was an artefact of the coordinates. Reading a component in
the opposite direction is an **exact reparameterisation**:

```
P · (1 + (r − 1)(1 − π))  =  (P·r) · (1 + (1/r − 1)·π)
```

so `π → 1 − π` maps `P → P·r` and `r → 1/r` with the likelihood, every prediction and every
score unchanged. The `inverted` argument cannot make a single-therapy fit better or worse,
and `test_reading_a_component_backwards_cannot_change_the_fit` now holds that fixed. It is
still true that this evidence does not pin down the resistant end of the model; it is less
true than "0.07 to 50" made it look.

A fit may also rest on a bound. L-BFGS-B reports success at a boundary optimum, so
`PhiFit.at_bound` now names any parameter sitting on one and `describe()` prints
`[AT BOUND: …]`. Two of the first version's ten printed fits were boundary solutions — a
ratio of exactly 50.00 and one of exactly 0.00 — presented beside interior fits with nothing
to tell them apart. None of the five folds in either corrected run rests on a bound.

The optimiser itself was checked and is not the problem: `L-BFGS-B` from the fixed start
agrees with `differential_evolution` over the whole box to within `1e-6` in negative
log-likelihood in every fold, the boundary one included.

### 8.3 Calibration

Artesunate-amodiaquine, patient-weighted, held-out countries:

| predicted band | predicted | observed | gap | arms | patients |
|---|---:|---:|---:|---:|---:|
| [0.00, 0.02) | 0.0156 | 0.0157 | +0.0001 | 148 | 11 783 |
| [0.02, 0.05) | 0.0291 | 0.0281 | −0.0010 | 19 | 1 627 |

Artemether-lumefantrine:

| predicted band | predicted | observed | gap | arms | patients |
|---|---:|---:|---:|---:|---:|
| [0.00, 0.02) | 0.0191 | 0.0319 | +0.0128 | 107 | 8 998 |
| [0.02, 0.05) | 0.0235 | 0.0204 | −0.0031 | 264 | 17 999 |
| [0.05, 0.10) | 0.0772 | 0.0144 | −0.0628 | 21 | 1 318 |
| [0.10, 1.01) | 0.1090 | 0.0237 | −0.0852 | 8 | 379 |

ASAQ is well calibrated across 13 410 patients. AL over-predicts at the resistant end, and
that is worth saying plainly: where it calls 11% it sees 2%, which in a health setting is
the error that costs a drug its place in a policy for no reason. But the top band is 8 arms
and 379 patients, and the claim the first version made — that the *ordering* is backwards
across four bands — was the complement of mefloquine's marker doing the ordering. One of the
two therapies no longer shows it at all.

### 8.4 The excuse that still does not survive

ACTs work nearly everywhere, so perhaps there is nothing to predict. Still no. Recomputed on
the corrected samples, patient-weighted over the published rates:

| | artemether-lumefantrine | artesunate-amodiaquine |
|---|---:|---:|
| arms | 400 | 167 |
| pooled 28-day failure | 2.38% | 1.72% |
| between-arm variance | 0.001769 | 0.000651 |
| variance from binomial noise alone | 0.000323 | 0.000211 |
| **real signal** | **81.7%** | **67.6%** |
| arms at or above WHO's 10% threshold | 21 of 400 | 3 of 167 |

(On the 152 arms the first version used the figure was 87.1%, and that figure was right —
it was patient-weighted, which the first version did not say. Unweighted it is 85.7%. The
conclusion does not turn on the weighting.)

Treatment failure genuinely differs between places, by far more than chance, in every
version of the sample. `pfk13` frequency alone does not explain that difference — and it is
the only thing this framework is currently allowed to read.

### 8.5 What may be said, and what may not

Supported by this test:

- The framework runs end to end on real WHO data, with a region split that cannot leak a
  country and a test that would fail if it did. Three mutations of `run_backtest` — fitting
  on the test side, scoring on the training side, pooling the baseline over everything —
  were each caught, and each passed the original suite.
- On arms treated with artemether-lumefantrine (429 prospective, 400 contemporaneous) and
  artesunate-amodiaquine (170 prospective, 167 contemporaneous), `pfk13` frequency **alone**
  is **indistinguishable** from the pooled failure rate on held-out countries, under both
  joins. The claim is about one component, not about either therapy. "This framework was
  tested on artemether-lumefantrine" is **not** on this list and must not be written: half
  of that therapy was never in the model.
- **Prospectively**, with each arm scored only against surveys that closed before it began
  (5-year look-back): artemether-lumefantrine −0.00029 [−0.00088, +0.00021] over 429 arms,
  31 232 patients, 51 countries, ahead under **0 of 8** fold assignments;
  artesunate-amodiaquine −0.00151 [−0.00404, −0.00010] over 170 arms, 13 167 patients,
  29 countries, also 0 of 8. Section 8.6 has the detail and the look-back sensitivity.
- Treatment failure varies between places far beyond sampling noise (81.7% and 67.6%).
- The architecture's own refusal is load-bearing. `assemble_component` has always refused
  today's ACTs as a pair, and the one analysis that went round it produced a result six to
  fifty times larger than the corrected difference, in a consistent direction.

Not supported, and not to be claimed:

- Any accuracy, AUC or efficacy figure for "the framework".
- **That any number in sections 8.1 to 8.5 is a prediction.** Those were produced by the
  contemporaneous join and are measurements of association. Only section 8.6's figures were
  produced under a window that deployment could reproduce.
- **That the prospective run showed Layer 3 to lose**, on the strength of
  artesunate-amodiaquine's interval excluding zero. That verdict turns over with the
  look-back bound — undecided at two years and at forty, nominally decided at three, five and
  eight, by between 1 × 10⁻⁵ and 1 × 10⁻⁴ — and one of its five folds rests on a bound. A
  verdict that a choice of bound can flip is not a verdict.
- That marker frequency is unrelated to treatment failure. The test could not decide, and
  **undemonstrated** is not **refuted**. The commonest reading of a null result — "the
  markers do not work" — is the one this test least supports, because the marker that
  section 5 measured as mattering most for 28-day failure was not in it.
- **That Layer 3 was shown to lose.** It was not, by this test, by the first version of it,
  or by the prospective run.

### 8.6 The prospective result, 29 December 2026 — the headline

Sections 8.1 to 8.5 answered "do local genotype mixture and observed failure move together?"
This section answers the question section 1 actually asked: **"given only what was knowable
before this arm began, does Layer 3 beat the pooled rate?"**

#### The look-back bound, measured before it was chosen

A prospective join needs a bound, because the alternative is unbounded and the download's
oldest usable `pfk13` survey is from 1993 — an arm beginning in 2025 would otherwise be
scored against it. The bound was measured, not picked. Across the 417 region-years of
`pfk13` in `data/who/`, the mean absolute change in a region's isolate-weighted mutant mass
between two of its own surveys grows with the gap between them:

| gap, years | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 12 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| pairs | 270 | 246 | 207 | 189 | 154 | 124 | 88 | 72 | 49 | 36 | 20 |
| mean &#124;Δ mutant mass&#124; | 0.070 | 0.074 | 0.102 | 0.101 | 0.101 | 0.120 | 0.145 | 0.158 | 0.195 | 0.236 | 0.371 |

Two region-years drawn from **different countries at random** differ by **0.211** on average.
So by about a decade, a prior survey of the same place carries no more information about it
than a survey of somewhere else entirely. Five years is the last gap whose drift stays under
half of that no-information level (0.101 against 0.211; six years is 0.120, or 57% of it),
and `DEFAULT_LOOK_BACK_YEARS` is 5 for that reason and no other. The result is reported at
other bounds below so the choice can be seen rather than trusted.

#### What the lag costs — nothing, in sample size

This was the expected risk and it did not happen. **More arms survive the prospective join
than the contemporaneous one**, because a region surveyed in 2016 and 2017 but not in 2020
can score a 2020 arm prospectively and cannot score it contemporaneously:

| | contemporaneous | prospective, 5-year | prospective − contemporaneous |
|---|---:|---:|---:|
| **Artemether-lumefantrine** | | | |
| arms | 400 | **429** | +29 |
| patients | 28 694 | **31 232** | +2 538 |
| countries | 49 | **51** | +2 |
| dropped, no survey | 171 | 142 | −29 |
| **Artesunate-amodiaquine** | | | |
| arms | 167 | **170** | +3 |
| patients | 13 410 | **13 167** | −243 |
| countries | 30 | **29** | −1 |
| dropped, no survey | 60 | 57 | −3 |

The two samples are **not nested**: 371 of the 400 AL arms are in both, 29 are
contemporaneous-only and 58 prospective-only; for ASAQ, 142 in both, 25 and 28. The two
rows of any table here are therefore not a paired comparison, and the difference between
their scores is not a measurement of the lag.

**Identifiability clears the floor comfortably.** `dse.eval.metrics.minimum_clusters(0.05)`
is **5**. The country-clustered bootstrap runs over **51** countries (AL) and **29** (ASAQ);
each fold trains on 40–41 and 23–24 countries against `MINIMUM_TRAIN_REGIONS` of 5. No fold
was skipped in either run.

**The predictor itself does change.** On arms present in both joins, the prospective `π`
differs from the contemporaneous one by 0.048 on average for AL (median 0.028, above 0.10 in
45 of 371 arms; correlation 0.80) and by 0.060 for ASAQ (median 0.033, above 0.10 in 23 of
142; correlation **0.58**). Prospectively the mean `π` is lower — 0.067 against 0.075, and
0.057 against 0.062 — which is what a resistance frequency that is still rising looks like
when it is read a year or more late.

#### The result

Five region-held-out folds, 4 000 country resamples, the same baseline (the training
regions' pooled failure rate), the same seed. The artemisinin component alone; the partner
drug is still absent for both therapies and section 8.1's warning applies unchanged.

| arms drawn from | window | arms | patients | countries | model log score | baseline log score | difference, 95% CI | model Brier | baseline Brier | ahead under |
|---|---|---:|---:|---:|---:|---:|---|---:|---:|---:|
| Artemether-lumefantrine | contemporaneous | 400 | 28 694 | 49 | −0.11546 | −0.11367 | −0.00179 [−0.00728, +0.00143] | 0.002077 | **0.001829** | 2 of 8 |
| Artemether-lumefantrine | **prospective, 5 y** | 429 | 31 232 | 51 | −0.11681 | −0.11652 | **−0.00029 [−0.00088, +0.00021]** | 0.001784 | **0.001766** | **0 of 8** |
| Artesunate-amodiaquine | contemporaneous | 167 | 13 410 | 30 | −0.08692 | −0.08750 | +0.00057 [−0.00106, +0.00287] | **0.000638** | 0.000668 | 2 of 8 |
| Artesunate-amodiaquine | **prospective, 5 y** | 170 | 13 167 | 29 | −0.08066 | −0.07915 | **−0.00151 [−0.00404, −0.00010]** | 0.000714 | **0.000674** | **0 of 8** |

**The finding is the same finding, and it is cleaner.** Prospectively, `pfk13` frequency
alone is indistinguishable from the pooled failure rate for artemether-lumefantrine — the
interval contains zero — and it is now ahead under **none** of the eight fold assignments
rather than two. The sign no longer turns over: every seed returns a negative difference
(−0.00011 to −0.00246). Where the contemporaneous run's answer was "undecided, and the sign
is unstable", the prospective run's is "undecided, and consistently on the wrong side of
zero by an amount too small to call".

Artesunate-amodiaquine's interval excludes zero — and **that is not a decision**, for three
measured reasons:

| look-back | arms | patients | countries | difference, 95% CI | verdict |
|---|---:|---:|---:|---|---|
| 2 years | 138 | 10 915 | 27 | −0.00020 [−0.00099, +0.00072] | undecided |
| 3 years | 151 | 11 830 | 27 | −0.00245 [−0.00761, −0.00011] | decided |
| **5 years** | **170** | **13 167** | **29** | **−0.00151 [−0.00404, −0.00010]** | **decided** |
| 8 years | 174 | 13 520 | 29 | −0.00154 [−0.00430, −0.00002] | decided |
| 40 years (unbounded) | 174 | 13 520 | 29 | −0.00137 [−0.00366, +0.00000] | undecided |

First, the verdict flips with the bound: undecided at two years and at forty, decided
between. Second, where it is decided it is decided by 1 × 10⁻⁵ to 1 × 10⁻⁴ — the upper bound
at eight years is −0.00002. Third, one of the five folds rests on a bound (ratio 0.06), so
that fold's number is the bound and not an estimate. A verdict a choice of look-back can flip
is not a verdict, and section 8.5 keeps "Layer 3 was shown to lose" on the list of things
that must not be claimed.

Artemether-lumefantrine is undecided at **every** bound measured:

| look-back | arms | patients | countries | difference, 95% CI | verdict |
|---|---:|---:|---:|---|---|
| 2 years | 364 | 26 467 | 45 | −0.00057 [−0.00225, +0.00060] | undecided |
| 3 years | 387 | 27 923 | 47 | −0.00085 [−0.00306, +0.00048] | undecided |
| **5 years** | **429** | **31 232** | **51** | **−0.00029 [−0.00088, +0.00021]** | **undecided** |
| 8 years | 454 | 33 123 | 52 | −0.00035 [−0.00087, +0.00006] | undecided |
| 40 years (unbounded) | 455 | 33 216 | 52 | −0.00030 [−0.00074, +0.00004] | undecided |

#### The fits, and the one thing that got worse

```
Artemether-lumefantrine, prospective      Artesunate-amodiaquine, prospective
  product 0.0249  x2.37                     product 0.0149  x5.29
  product 0.0267  x0.75                     product 0.0137  x5.37
  product 0.0212  x2.21                     product 0.0117  x5.08
  product 0.0222  x2.10                     product 0.0122  x5.20
  product 0.0235  x1.80                     product 0.0150  x0.06  [AT BOUND]
```

For AL the fitted ratio collapses towards 1 — 1.80 to 2.37 against a contemporaneous 1.52 to
8.27 — and **one fold returns 0.75, below 1**, meaning that fold's training countries read
more `pfk13` as slightly *less* failure. Calibration degenerates with it: all 429 held-out
arms fall into a single predicted band, [0.02, 0.05), predicted 0.0253 against observed
0.0248. That is well calibrated and almost uninformative at the same time — the prospective
model barely distinguishes one place from another. The contemporaneous run's over-prediction
at the resistant end (section 8.3: predicting 11% where it saw 2%) disappears because there
is no longer a resistant end to over-predict.

ASAQ prospectively: 140 arms in [0.00, 0.02) predicting 0.0141 against 0.0156 observed, and
30 arms in [0.02, 0.05) predicting 0.0231 against 0.0134 — a −0.0097 gap where the
contemporaneous run had −0.0010.

#### Which claim each window supports

| | contemporaneous | prospective |
|---|---|---|
| answers | do marker frequency and failure move together, in the same place and years? | given only earlier surveys, does marker frequency predict failure? |
| may be called | an **association** | a **prediction** |
| AL | undecided, sign unstable across folds (2 of 8 ahead) | undecided, sign stable and negative (0 of 8 ahead) |
| ASAQ | undecided | nominally decided against the model at 3–8 years, undecided at 2 and 40 — **not a decision** |
| status | reported beside the headline | **the headline** |

#### How the lag is held in place

`survey_years(window, year_start, year_end, look_back=…)` is the only place the two windows
differ, and `range(year_start - look_back, year_start)` is the strictness. Eleven tests in
`tests/boundary/test_backtest.py` cover it. Because sixteen leakage tests once all passed
against a mutated `run_backtest`, the lag was broken seven ways on purpose and the suite
re-run each time:

| mutation | tests that failed |
|---|---:|
| prospective window includes `year_start` (`range(…, year_start + 1)`) | 5 |
| prospective window runs to `year_end` (the whole span leaks back in) | 6 |
| lag removed entirely (prospective returns the contemporaneous range) | 7 |
| look-back bound removed (`range(1900, year_start)`) | 2 |
| a missing survey silently defaults to `0.0` instead of dropping the arm | 4 |
| the zero-look-back guard removed | 1 |
| the table forgets which look-back produced it | 1 |

No mutation passed. `test_the_prospective_window_stops_before_the_arm_begins` fails under the
first three, which are the three that would turn this section back into section 8.1.

---

### 8.7 What this points at next

The premise is that *where and when* changes whether a drug works. This test says that the
one marker the knowledge base lets it read does not carry that information on its own, and
that the partner drug — which the mechanism literature says is the dominant driver of
28-day treatment *failure*, where `pfk13` drives delayed clearance — cannot be read at all
from this download. Two routes follow, and they are different:

1. **Find a source that measures `pfmdr1` N86/N86Y and `pfcrt` codons**, which would give the
   partner component a marker the knowledge base already grades. That is a data problem, not
   a modelling one, and it is the one that would make section 1's model testable as written.
2. **Give Layer 3 the covariates it has never had** — transmission intensity, standing water
   and vector abundance, seasonality, prior drug pressure — and re-run **this same test
   against this same baseline**, unchanged. Re-run it **prospectively**: any covariate added
   here must be read from before the arm began too, or the leak comes back in a new column.

Section 8.6 adds a third, which it also closes off as a dead end for this download:

3. **Shortening the lag will not rescue it.** The obvious hope — that the prospective result
   is weak because a survey one to five years old is stale — is testable and was tested. At a
   two-year look-back artemether-lumefantrine's difference is −0.00057 [−0.00225, +0.00060]
   on 364 arms; at five it is −0.00029 [−0.00088, +0.00021] on 429. Tightening the window
   costs sample and does not move the answer. What is missing is not recency.

The test is the instrument, and it is the part worth keeping whichever way the answer turns
out. It has now caught two errors in the project's own analysis that would have been
published as findings — the wrong marker standing for the partner drug, and a
contemporaneous join described as a prediction — which is the only evidence that it works.
