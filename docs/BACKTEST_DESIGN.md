# The back-test: what the data allows, measured before anything was built

**27 December 2026.** The back-test is the only honest validation of this project's claim.
Everything else measures whether the pipeline is internally consistent; this measures
whether it is *right*. Before writing it, I measured what the data permits, because a
design chosen first and checked afterwards is how a result gets fitted to a method.

Every figure below came from a command run against `data/who/`. Nothing here is assumed.

## 1. What the back-test has to do

Take a place and a date where WHO recorded what actually happened. Hide that outcome. Give
the framework only what was knowable **before** it. Ask: will this drug work here? Compare.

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
with WHO's reason each run.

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
- On arms treated with artemether-lumefantrine (400) and artesunate-amodiaquine (167),
  `pfk13` frequency **alone** is **indistinguishable** from the pooled failure rate on
  held-out countries: both 95% intervals contain zero and the sign turns over between fold
  assignments. The claim is about one component, not about either therapy. "This framework
  was tested on artemether-lumefantrine" is **not** on this list and must not be written:
  half of that therapy was never in the model.
- Treatment failure varies between places far beyond sampling noise (81.7% and 67.6%).
- The architecture's own refusal is load-bearing. `assemble_component` has always refused
  today's ACTs as a pair, and the one analysis that went round it produced a result six to
  fifty times larger than the corrected difference, in a consistent direction.

Not supported, and not to be claimed:

- Any accuracy, AUC or efficacy figure for "the framework".
- That marker frequency is unrelated to treatment failure. The test could not decide, and
  **undemonstrated** is not **refuted**. The commonest reading of a null result — "the
  markers do not work" — is the one this test least supports, because the marker that
  section 5 measured as mattering most for 28-day failure was not in it.
- **That Layer 3 was shown to lose.** It was not, by this test or by the first version of it.

### 8.6 What this points at next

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
   against this same baseline**, unchanged.

The test is the instrument, and it is the part worth keeping whichever way the answer turns
out. It has now caught one error in the project's own analysis that would have been
published as a finding, which is the only evidence that it works.
