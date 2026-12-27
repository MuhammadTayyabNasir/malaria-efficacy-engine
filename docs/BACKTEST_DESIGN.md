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

## 7. What must not be said until it has run

No pooled number from this source is "antimalarial efficacy". `phi_wild_type = 0.0162` is a
measurement of one end of one model, not a validated prediction. Until section 6 runs and
section 4's class of error has been checked for again, the framework **speaks** but has not
been shown to be **right**.

---

## 8. The result, 27 December 2026

The back-test ran. **Layer 3 did not beat the pooled failure rate on held-out countries.**
Both therapies, five region-held-out folds each, fitted on training regions only:

| therapy | arms | patients | regions | model log score | baseline log score | model Brier | baseline Brier |
|---|---:|---:|---:|---:|---:|---:|---:|
| Artemether-lumefantrine | 152 | 10,668 | 28 | −0.14084 | **−0.12910** | 0.004266 | **0.003083** |
| Artesunate-amodiaquine | 34 | 2,667 | 12 | −0.14516 | **−0.11704** | 0.004618 | **0.001396** |

Higher log score is better and lower Brier is better, so the baseline wins on both measures
for both therapies. The baseline is the pooled failure rate **of each fold's training
regions**, never the whole set, so it is not reading the answer.

Commitment 5 of section 6 said: *"If adding epidemiology does not beat the pooled mean,
that is the finding."* It did not. This is the finding.

### 8.1 Where it goes wrong

Calibration says the model is not merely weak but **confidently wrong at the top**:

| predicted band | predicted | observed | gap | arms | patients |
|---|---:|---:|---:|---:|---:|
| [0.00, 0.02) | 0.0168 | 0.0646 | **+0.0478** | 33 | 2,322 |
| [0.02, 0.05) | 0.0271 | 0.0174 | −0.0098 | 86 | 6,506 |
| [0.05, 0.10) | 0.0727 | 0.0187 | −0.0540 | 21 | 1,228 |
| [0.10, 1.01) | 0.1314 | 0.0196 | **−0.1118** | 12 | 612 |

*(artemether-lumefantrine, patient-weighted)*

Where it predicts 13% failure, 2% happens. Where it predicts 1.7%, 6.5% happens. The
ordering is **backwards**: the arms it calls safest fail most. In a health setting that is
the worst of the possible errors, which is why section 6 asked for calibration instead of a
single score -- an accuracy figure near 97% would have been true and useless.

### 8.2 The fits do not hold still

Each fold trains on 22--23 countries and returns a different model:

```
wild-type product 0.1027   artemisinin x1.16   lumefantrine x0.25
wild-type product 0.1288   artemisinin x0.93   lumefantrine x0.20
wild-type product 0.0003   artemisinin x13.07  lumefantrine x50.00   <- ratio ceiling
wild-type product 0.1168   artemisinin x0.55   lumefantrine x0.21
wild-type product 0.1973   artemisinin x0.94   lumefantrine x0.07
```

A parameter that moves between 0.07 and 50 depending on which countries were withheld is
not being estimated; the likelihood is close to flat and the optimiser is wandering it.
That is a measurement in its own right: **this evidence does not identify the resistant
end of the model.** It is the same conclusion `require_clinical_phi` reaches from the other
direction, now with a number attached.

### 8.3 The excuse that does not survive

The obvious defence is that ACTs still work nearly everywhere, so there is nothing to
predict. It does not hold:

- pooled 28-day failure: **2.78%**
- observed between-arm variance: **0.002998**
- variance expected from binomial sampling noise alone: **0.000386**
- **87.1% of the between-arm variation is real signal, not noise**
- **13 of 152 arms cross WHO's 10% treatment-failure threshold** for a policy change

Treatment failure genuinely differs between places, by far more than chance. The marker
frequencies this framework reads **do not explain that difference**. The signal exists and
Layer 3, as currently built, is not capturing it.

### 8.4 A defect this found in its own first run

The first run pooled both therapies and read "mutant fraction" as risk for both. The
knowledge base grades **lumefantrine against pfmdr1 N86 -- the wild-type allele**
(`mutation_kind = wild_type_allele_selection`) and **amodiaquine against N86Y, the
mutant**. The same gene points opposite ways for the two partner drugs. Pooled, one
therapy's risk was being read as the other's safety, and one fold returned a *protective*
ratio of 0.20 -- the inversion showing through the error.

`dse.decision.assemble._direction_is_inverted` already existed and already refuses exactly
this. Twice now a back-test anomaly has turned out to be a question the architecture was
built to reject: first atovaquone-proguanil against `pfk13` (section 4), now this. Both
times the layer boundary was right and the analysis was wrong.

Orientation is now a parameter of `assemble_arms`, and each therapy is fitted separately.
**The negative result above is from the corrected run.**

### 8.5 What may now be said, and what may not

Supported by this test:

- The framework runs end to end on real WHO data, with a split that cannot leak a country.
- On these 186 arms, marker frequency does not predict treatment failure better than the
  pooled rate, and the two-class multiplicative form over-predicts at the resistant end.
- Treatment failure varies between places far beyond sampling noise (87.1% real signal).

Not supported, and not to be claimed:

- Any accuracy, AUC or efficacy figure for "the framework".
- That marker frequency is *unrelated* to treatment failure. Non-identification is not
  refutation: 186 arms, a near-flat likelihood and a ratio hitting its ceiling describe a
  test that could not decide, and the right reading is **undemonstrated**, not **false**.

### 8.6 What this points at next

The project's premise is that *where and when* changes whether a drug works. This test says
the molecular marker alone does not carry that information. The covariates it has not yet
been given are the ones the supervisor's framing and the project's own notes named first:
transmission intensity, standing water and vector abundance, seasonality, prior drug
pressure. The honest next step is to add them and re-run **this same back-test**, unchanged,
against **this same baseline**. The test is now the instrument, and it is the part worth
keeping whichever way the answer turns out.
