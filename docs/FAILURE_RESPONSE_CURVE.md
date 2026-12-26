# The failure–response curve: how marker prevalence relates to treatment failure

*Searched and written 23 December 2026. This document exists to replace a guessed
formula in [`src/dse/decision/combine.py`](../src/dse/decision/combine.py) with one that
can be defended from the literature. It resolves the open question marked in that file as
`ResponseCurve.LINEAR` — "Provisional, and the only member until the literature says
otherwise."*

Everything below was retrieved this session. Nothing is stated from recollection. Where
only an abstract was read, that is marked in the source table. Where a source could not
be read at all, it is listed in the final section rather than described. The numerical
analysis in [§5](#5-what-the-numbers-say-analysis-run-this-session) was computed here
from a published table and is reproducible; it is labelled as this project's own
arithmetic, not as a finding of any paper.

---

## The question as asked

> Given that a fraction *f* of local parasites carry a validated resistance marker, what
> does the literature say the probability of treatment failure is?

Specifically: is the relationship linear, saturating, threshold-like, or something else;
what functional forms are actually used; how is partner-drug resistance combined with
artemisinin resistance; what is Watson et al. 2024's form; what is PCR-corrected
treatment failure and does it change what the outcome variable means; and where does the
literature *not* support a relationship at all.

## The short answer

No paper publishes "failure as a function of marker prevalence". That curve is not a
thing the field fits, and looking for it is the wrong search. What the field publishes
instead is a **per-genotype failure probability** — the chance that *one patient carrying
one genotype* fails treatment — and then obtains a population failure rate by **averaging
those per-genotype probabilities over the local genotype frequencies**.

That construction has a shape, and the shape is the answer:

- **Linear in marker prevalence**, because a frequency-weighted average is linear in the
  frequencies.
- **With a non-zero intercept**, because wild-type parasites already fail a few percent
  of the time.
- **With a ceiling far below 1**, because marker-carrying parasites are still usually
  cured. In the only published genotype-by-drug table the worst genotype fails 43% of the
  time for artemether–lumefantrine, 26.5% for artesunate–amodiaquine and 58.5% for
  dihydroartemisinin–piperaquine — not 100%.
- **Multiplicative across the drugs in a combination**, on the *failure* scale: the
  chance a two-drug ACT fails is the product of the chances each component fails alone.

The project's current `P(works) = P(potent) × (1 − pressure)` gets the multiplicative
instinct right and the rest wrong. Its `1 − pressure` term is the special case in which
marker-carrying parasites fail with *certainty*, which no source supports; on the one
dataset where this can be checked directly it overstates failure by a factor of about
2.2, and it crosses the WHO 10% action threshold at roughly half the marker prevalence
that the published data put it at.

---

## 1. Sources

Bucket: **A** = read in full and used to fix the functional form · **B** = read in full,
used for evidence on the strength or limits of the marker–failure link · **C** = abstract
only.

| Source | Venue, year | Read | Bucket | Form it uses |
|---|---|---|---|---|
| **Nguyen, Tran, Parker, White & Boni, *Construction of Drug-by-Genotype Table*** (S2 Text to "Antimalarial mass drug administration in large populations and the evolution of drug resistance") | PLOS Glob Public Health, 2023 | **full (38 pp.)** | **A** | **The source of the form.** A 64-genotype × 10-therapy table of day-28 PCR-corrected efficacy, built by calibrating a per-genotype `EC50` inside a one-compartment PK model with a Hill (Emax) PD function; combinations composed by multiplying daily parasite-survival fractions across co-present drugs. |
| Nguyen et al., *Antimalarial mass drug administration in large populations and the evolution of drug resistance* | PLOS Glob Public Health, 2023 | full | A | Parent paper of the above; individual-based model consuming the table. |
| Watson, Nguyen, Boni, Zupko, Penny, et al., *Pre-existing partner-drug resistance to ACTs facilitates the emergence and spread of artemisinin resistance: a consensus modelling study* | **Lancet Microbe, 2022** | **full** | **A** | Three independent individual-based models (Imperial, Penn State, MORU) **all driven by the same 3 × 64 drug-by-genotype efficacy table**. Treatment failure defined as PCR-corrected recrudescence at day 28. Selection coefficients via a sigmoidal fixation curve. |
| Nguyen, Zupko, Conrad, … Boni, *Slowing the spread of treatment failure to ACTs in Uganda* | **Nature Communications, 2026** | **full** | **A** | Same genotype→efficacy table (7 loci, 128 genotypes, "64 × 10 drug-by-genotype (DxG) table"); population failure emerges from simulated genotype frequencies. |
| **Witkowski, Duru, Khim, … Ménard, *A surrogate marker of piperaquine-resistant P. falciparum malaria: a phenotype–genotype association study*** | **Lancet Infect Dis, 2017** | **full** | **A/B** | **The strongest empirical marker→failure dataset found.** 725 patients, DHA-PPQ, 42-day follow-up. Cox proportional hazards at patient level; **linear regression of day-42 efficacy on the local proportion of multicopy-plasmepsin-2 parasites** at population level. |
| Amaratunga, Dhorda, … (WWARN K13 Study Group), *Association of mutations in the P. falciparum Kelch13 gene with parasite clearance rates after artemisinin-based treatments — a WWARN individual patient data meta-analysis* | BMC Medicine, 2019 | **full** | **B** | Linear mixed model: `log(parasite clearance half-life) ~ allele + age + initial parasitaemia + ACT + artesunate dose`, random effects for study site. **Outcome is clearance half-life, not treatment failure.** |
| Okell, Reiter, Ebbe, et al., *Emerging implications of policies on malaria treatment: genetic changes in the Pfmdr-1 gene affecting susceptibility to AL and AS-AQ in Africa* | BMJ Glob Health, 2018 | **full** | **B** | Selection coefficients by linear regression of `log(mutant/wild-type frequency ratio)` on time; multilevel model with random intercepts and slopes per location. Models **marker frequency over time**, not failure. |
| WHO, *Methods for surveillance of antimalarial drug efficacy* | WHO, 2009 (ISBN 9789241597531) | **full (90 pp.)** | **A/B** | The 10% threshold, the PCR-correction protocol, the ETF/LCF/LPF/ACPR outcome definitions, day 28 vs day 42. |
| Venkatesan, Gadalla, … Plowe (WWARN), *Polymorphisms in pfcrt and pfmdr1: parasite risk factors that affect treatment outcomes after AL and ASAQ* | Am J Trop Med Hyg, 2014 | abstract | C | **Adjusted hazard ratios** from pooled individual patient data, 31 trials, >7,000 patients. `pfmdr1` N86 aHR 4.74 (2.29–9.78); increased `pfmdr1` copy number aHR 6.52 (2.36–17.97) for recrudescence after AL. |
| Uwimana, Umulisa, … Menard, *Association of P. falciparum kelch13 R561H genotypes with delayed parasite clearance in Rwanda* | Lancet Infect Dis, 2021 | abstract | **B** | **The key negative.** R561H at 13% pre-treatment prevalence; PCR-corrected day-28 AL efficacy 93.8–97.0%. R561H associated with day-3 positivity, **not** with treatment failure. |
| Mihreteab, Platon, … Ménard, *Increasing prevalence of artemisinin-resistant HRP2-negative malaria in Eritrea* | N Engl J Med, 2023 | abstract | B | `Pfkelch13` R622I 8.6% (2016) → 21.0% (2019); odds of **day-3 positivity** ×6.2 (2.5–15.5) in R622I parasites. Outcome is day-3 positivity, not failure. |
| Fançony et al., *Artemether-lumefantrine treatment selects P. falciparum pfmdr1 increased copy number among African malaria infections* | J Infect Dis, 2025 | abstract | B | `pfmdr1` copy-number score ≥1.4 at baseline → day-42 efficacy **79% vs 97%** for single copy. |
| *Therapeutic efficacy of AL and molecular markers of antimalarial resistance in Niger, 2022* | Malar J, 2025 | abstract | B | PCR-**uncorrected** efficacy 50.6–98.7%; after PCR correction 93.5–100%. No validated or candidate `pfkelch13` mutations observed. |
| *Therapeutic efficacy of AL and molecular markers … in Benin, 2022* | Malar J, 2026 | abstract | B | Same pattern; WHO three-out-of-three genotyping algorithm with a two-out-of-three sensitivity analysis. |
| Nguyen, Olliaro, Dondorp, et al., *Optimum population-level use of artemisinin combination therapies: a modelling study* | Lancet Glob Health, 2015 | full | B | Source of the `p_max`, slope and half-life PK/PD parameters the DxG table calibrates against. Uses "the WHO threshold of 10% treatment failure" as a policy trigger. |
| Zupko et al., *Modeling policy interventions for slowing the spread of artemisinin-resistant pfkelch R561H mutations in Rwanda* | Nat Med, 2023 | full | B | Same modelling family; the Rwanda instance. (This is the paper [`PRIOR_ART_GEOSPATIAL.md`](PRIOR_ART_GEOSPATIAL.md) recorded as unreadable; it was read this session via Europe PMC.) |
| Watson, Muchiri, Ward, Meier-Sherling, … Okell, *Risk of selection and timelines for the continued spread of artemisinin and partner drug resistance in Africa* | medRxiv preprint, 2024 | **abstract only — full text unreachable** | C | See [§4](#4-watson-et-al-2024-specifically). |
| Hastings, Hardy, Kay & Sharma, *Incorporating genetic selection into individual-based models of malaria* | Evol Appl, 2020 | not read | — | Cited by the consensus study for the selection-coefficient definition. Listed for completeness. |

---

## 2. Plain language: what shape is this relationship, and why

*Written for a reader with no pharmacology. Skip to [§6](#6-recommendation) for the
equation.*

**What a marker is.** A resistance marker is a specific spelling change in the parasite's
DNA. `pfkelch13 C580Y` means: at position 580 of the *kelch13* gene, the parasite has a
Y where the ordinary parasite has a C. Parasites carrying that change survive artemisinin
better. When a survey says "k13 prevalence is 26% in northern Uganda", it means roughly a
quarter of the parasites sampled there had such a change.

**Why "10% of the markers means 10% of the failure" is the wrong intuition.** Think of it
as a room of 100 patients. The question is not "how resistant is the region" as a single
dial. It is: *each patient is infected by a parasite that either carries the marker or
does not*. Twenty-six of them have the marker, seventy-four do not. So:

- the 74 without the marker fail at the wild-type rate — call it 5%, so about 4 patients;
- the 26 with the marker fail at the marker-carrying rate — say 20%, so about 5 patients.

Total: about 9 failures out of 100. The relationship is a **weighted average**, and a
weighted average is a straight line in the fraction *f*. Double the marker prevalence and
you double the *extra* failures contributed by the marker — not the total.

**So it *is* linear. But not the linear the project assumed.** The project's `1 − f` says
that at `f = 0` nobody fails and at `f = 1` everybody fails. Both ends are wrong. At
`f = 0` about 3–8% of patients still fail, because drugs are not perfect: dose, vomiting,
body weight, how many parasites the patient started with, and how much immunity they have
all matter. And at `f = 1` — every parasite carrying the marker — most patients are
*still cured*, because the marker makes the parasite harder to kill, not impossible. A
resistance marker is a *handicap* for the drug, not an off switch. This is the single
biggest correction the project needs.

**Why "partial resistance" is the actual term.** Artemisinin resistance in *P. falciparum*
is officially called *partial* resistance, and the reason is exactly this. The marker
makes the parasite clear more slowly; it does not make the drug stop working. The WWARN
meta-analysis of 2019 measured it on the right scale: the time for the parasite count to
halve goes from about 2.7 hours to about 6.7 hours. The patient is still cured — just
later, and with more parasites surviving to meet the second drug.

**Which brings in the second drug.** An ACT is two drugs: a fast artemisinin that kills
most of the parasites in three days, and a slower partner drug that mops up what is left
over the following weeks. For the *patient* to fail, **both** drugs must fail. That is why
the failure probabilities multiply: `P(both fail) = P(artemisinin fails) ×
P(partner fails)`. Two drugs each failing 30% of the time alone give a combination that
fails about 9% of the time together — which is why combination therapy works at all.

**And why artemisinin resistance looks harmless until suddenly it isn't.** Multiplying has
a consequence that surprises people and is the most important thing in this document.
Suppose the partner drug is strong — it fails only 10% of the time. Adding artemisinin
resistance (artemisinin failure goes from 31% to 76%) moves the combination from 3% to 8%
failure: a 5-point change, easy to miss in a trial. Now suppose the partner drug has also
weakened — it fails 79% of the time. The *same* artemisinin resistance now moves the
combination from 25% to 60% failure: a 35-point change, catastrophic. Nothing about the
artemisinin changed. Only its partner did.

This is not a theory. Witkowski et al. measured it in Cambodia: adding the `580Y`
artemisinin marker to parasites with *one* copy of the piperaquine-resistance gene raised
the failure rate by about 1 percentage point; adding the same `580Y` to parasites with
*multiple* copies raised it by about 20. And it is not an extra assumption bolted onto
the model — multiplying probabilities *produces* this behaviour automatically. That is
the strongest argument for the multiplicative form: it is the only simple form that
explains why the same mutation can look negligible in one place and devastating in the
next.

**What this means for a decision layer.** A framework that reports "resistance pressure is
low here" for a region where the artemisinin marker is rare but the partner drug is
already compromised will be wrong in the direction that gets people killed. The two
resistances must be tracked, and combined, separately.

---

## 3. What functional forms are actually used

Four distinct families appear, operating at different levels. They are not competitors;
they answer different questions.

### 3.1 Per-genotype efficacy tables — the form the modelling literature actually uses

This is the field's working answer, and it is not a curve at all. Nguyen et al.'s S2 Text
constructs a table where "each cell represents the (PCR-corrected) day-28 efficacy of a
particular antimalarial monotherapy or combination therapy on an uncomplicated case of
*Plasmodium falciparum* with a particular genotype." Sixty-four genotypes (built from
`pfcrt` K76T, `pfmdr1` N86Y, `pfmdr1` Y184F, `pfmdr1` copy number, `pfkelch13` C580Y, and
a piperaquine-resistance genotype) × ten therapies = 640 entries.

The authors are explicit about why it is a table and not a regression:

> "There will be 640 entries to approximate (there is far too little data to attempt a
> statistical inference exercise for these values)."

and about why the data cannot support one:

> "the vast majority of trials do not report parasite genotypes, and indeed 'therapeutic
> efficacy studies are not powered to test for the association between parasite genotypes
> and treatment outcome' (Ljolje et al. 2018)."

Entries are assembled from trial data where genotype-stratified cure rates exist,
inferred via a stochastic PK/PD model where only the combination and one monotherapy are
known, and — for the cells where the literature was most variable — **adjusted by hand
after consulting two malaria clinicians independently**.

**This same table drives essentially all the published projections.** The Lancet Microbe
2022 consensus study used "the same parameterisation, of 192 (3 × 64) treatment
efficacies of three therapies on 64 genotypes … in all three models", specifically so
that "the post-emergence treatment failure patterns are similar across all models". The
Nature Communications 2026 Uganda paper uses the same "64 × 10 drug-by-genotype (DxG)
table". Three research groups, one table.

### 3.2 Within-host PK/PD — where the per-genotype numbers come from

Underneath the table is a one-compartment pharmacokinetic model with instantaneous
absorption and exponential decay,

```
C_t = C_0 · exp(−t · ln2 / T_half)
```

and a Hill (Emax) pharmacodynamic function for the fraction of parasites killed per day:

```
p(C_t) = p_max · C_t^n / (C_t^n + EC50^n)
P_t    = (1 − p(C_t)) · P_{t−1}
```

**Resistance enters as a shift in `EC50`, nothing else.** "The drug-by-genotype table is
constructed in order to help us calibrate `EC50` values of each antimalarial on each
genotype. Other parameters such as slope `n`, and `p_max` are kept unchanged."

This matters for the project because it is the natural join point for Layer 1: an
in-vitro potency model predicts something `EC50`-shaped, and a mechanism model predicts a
fold-shift in it. The chemistry layer does not have to predict clinical failure directly.

### 3.3 Patient-level survival regression — the form for empirical association

Where real per-patient data exist with both genotype and outcome, the published model is a
**Cox proportional-hazards regression on time to recrudescence**. Witkowski et al. 2017:
"The Cox proportional-hazards regression model was used to assess the association between
parasite genotypes (K13 mutations, plasmepsin 2, and mdr1 copy number), sampling
locations, and treatment responses." Venkatesan et al. 2014 report adjusted hazard
ratios from pooled individual patient data on the same design.

So the empirical literature is **log-linear in the hazard**, i.e. multiplicative in risk —
consistent with, but not identical to, a multiplicative form on the probability scale.

### 3.4 Population-level regression — the only direct prevalence→failure fit found

Witkowski et al. 2017 is the one paper found that regresses failure on *prevalence*: "A
linear regression analysis was used to assess the association between the efficacy of
dihydroartemisinin–piperaquine and the proportion of parasites with multicopy plasmepsin
2." The fit is strong (Spearman r = 0.89, 95% CI 0.77–0.95, p < 0.0001 for the
geographical and temporal correlation) and yields the headline:

> "Dihydroartemisinin–piperaquine efficacy at day 42 fell below 90% when the proportion
> of multicopy plasmepsin 2 parasites exceeded 22%."

**It is linear, and the paper chose linear.** That is the closest thing to a direct answer
to the project's question in the published literature.

### 3.5 The WHO 10% threshold

Quoted verbatim from the 2009 manual, §1.4, "Data interpretation and policy
considerations":

> "WHO guidelines for the treatment of malaria recommend that first-line treatment should
> be changed if the total failure rate exceeds 10%; however, efficacy and failure rates
> should be considered in the context of their 95% confidence intervals."

**No derivation is given.** The manual presents the figure as a cross-reference to the
*Guidelines for the treatment of malaria*, with no statistical or modelling basis stated,
and immediately qualifies it: results "will differ by site", investigators must decide
"how many sites can be allowed to have unacceptable treatment failure rates before
national policy or treatment guidelines are altered". It should be read as an
administrative action trigger, not as a point on a dose–response curve.

**What it implies about the curve** is nonetheless concrete: a threshold at 10% failure is
only a useful policy instrument if failure rises *gradually and monotonically* through
that region. A threshold is meaningless on a step function (you are never near it) and
meaningless on a curve that saturates below 10% (you never reach it). The threshold's
continued use is weak, indirect evidence for a smooth, roughly linear middle range — which
is what §5 finds.

---

## 4. Watson et al. 2024 specifically

**The functional form could not be recovered. This is reported as a failure, not inferred.**

Four routes were attempted:

| Route | Result |
|---|---|
| `pmc.ncbi.nlm.nih.gov/articles/PMC11383480/` | HTTP 200 but served a reCAPTCHA browser-check page, not the article. Not bypassed. |
| `medrxiv.org/content/10.1101/2024.08.28.24312699v1.full` | HTTP 403 via automated fetch; HTTP 403 and a Cloudflare "Just a moment…" interstitial in a real browser. Not bypassed, per this project's rules. |
| Europe PMC `PPR903004/fullTextXML` | HTTP 500. Europe PMC holds the abstract only (`inEPMC: N`, `hasPDF: N`). |
| Imperial College repository record | Blocked by this session's permission classifier before fetching. |

From the abstract alone, the paper "integrate[s] these estimates within a mathematical
modelling approach" and the search result describes "an established individual-based model
of malaria resistance", but **which** model, and how it maps genotypes to failure, is not
in the abstract and is not stated here.

**What can be said with confidence, from sources that were read in full:** the paper's
senior and first authors are the same group whose Imperial individual-based model is one
of the three in the Lancet Microbe 2022 consensus study — Watson is that study's first
author — and that study's Imperial model is driven by the 3 × 64 drug-by-genotype
efficacy table described in §3.1, with treatment failure defined as PCR-corrected
recrudescence at day 28. It is *likely* that the 2024 preprint's treatment-failure figures
(the "30.74% across Africa by 2060" headline) come from the same table. **This is an
inference from authorship and model lineage, not a reading of the 2024 paper, and the
project must not cite it as the 2024 paper's method.**

The practical consequence is small: the form this document recommends is recovered from
the shared table that Watson's own model consumes, read in full, rather than from the
preprint that consumes it.

---

## 5. What the numbers say (analysis run this session)

The published 64-genotype table makes the project's central question answerable
arithmetically rather than rhetorically. The table was extracted from Nguyen et al.'s S2
Text (all 64 rows, 10 therapy columns) and the following was computed. **This is the
project's own analysis of a published table, not a result reported by any paper.**

### 5.1 Do the two drugs in an ACT compose multiplicatively?

Testing `1 − E_combo = (1 − E_artemisinin) × (1 − E_partner)` against the table's own
combination columns, across all 64 genotypes:

| Combination | Mean abs. error | Max abs. error |
|---|---|---|
| Artemether–lumefantrine | **0.55 pp** | 0.98 pp |
| Artesunate–amodiaquine | **0.67 pp** | 1.36 pp |
| Dihydroartemisinin–piperaquine | **0.85 pp** | 1.28 pp |
| Artesunate–mefloquine | **0.84 pp** | 1.61 pp |

The independent-failure product reproduces the published combination efficacies to within
about one percentage point everywhere. It is not an approximation imposed from outside —
it is what the table's own PD equation `P_t = P_{t−1} · ∏(1 − p(C_i,t))` implies, since
that multiplies the daily *survival* fraction across co-present drugs.

For contrast, multiplying **efficacies** rather than failures — `E_combo = E_a × E_b`,
which is the naive reading of "both drugs must work" — is wrong by a mean of 51–53
percentage points. The direction of the multiplication is the whole thing.

### 5.2 How big is one marker, actually?

Effect of flipping a single locus from wild-type to mutant on 28-day PCR-corrected
failure, median across all genotype backgrounds where the flip is defined:

| Marker | AL | ASAQ | DHA-PPQ |
|---|---|---|---|
| `pfkelch13` C580Y | **+15.0 pp** | +9.4 pp | +19.8 pp |
| `pfcrt` K76T | **−2.4 pp** | +2.4 pp | 0.0 pp |
| `pfmdr1` N86Y | **−5.5 pp** | +7.8 pp | 0.0 pp |
| `pfmdr1` Y184F | +5.5 pp | −2.8 pp | 0.0 pp |
| piperaquine-resistance genotype | 0.0 pp | 0.0 pp | **+35.9 pp** |

Three things the project must absorb:

1. **Signs differ by drug.** `pfcrt` 76T and `pfmdr1` 86Y *reduce* AL failure while
   *increasing* ASAQ failure. The same allele is protective for one ACT and harmful for
   another. A framework that treats "resistance markers" as a single additive burden will
   get the sign wrong for AL in half of Africa. Okell et al. 2018 document this
   directly: AL selects the `pfmdr1` NFD haplotype, amodiaquine selects YYY, and the two
   drugs "appear to exert opposing selection pressures".
2. **Markers are drug-specific, with exact zeros.** The piperaquine-resistance genotype
   has no effect on AL or ASAQ whatsoever. Layer 2's mechanism→marker map must be able to
   express zero, not just a small weight.
3. **Effects are modest.** The largest single-marker effect in the table is about 36
   percentage points, and the typical one is 5–20.

Nguyen et al. 2026 state the same ranges in prose: "a single kelch mutation lowers the
28-day efficacy of an ACT by 5–7 percentage points for AL, 3–17% for ASAQ, and 4–35% for
DHA-PPQ".

### 5.3 What is the ceiling? (the project's most consequential error)

Range of 28-day PCR-corrected failure across all 64 genotypes:

| Therapy | Best genotype | **Worst genotype** |
|---|---|---|
| Artemether–lumefantrine | 3.5% | **43.0%** |
| Artesunate–amodiaquine | 2.3% | **26.5%** |
| Dihydroartemisinin–piperaquine | 2.8% | **58.5%** |

Even with every tracked resistance marker fixed at 100%, three of five patients on AL are
still cured. The project's `1 − pressure`, which sends `P(works)` to zero at
`pressure = 1`, has no support at either end of its range.

### 5.4 Does the multiplicative form generate the observed epistasis?

Adding `pfkelch13` 580Y to the genotype, median change in 28-day failure:

| Therapy | On piperaquine-**sensitive** background | On piperaquine-**resistant** background |
|---|---|---|
| **DHA-PPQ** | **+4.3 pp** | **+35.3 pp** |
| AL | +15.0 pp | +15.0 pp |

The eight-fold difference for DHA-PPQ is not a separately-fitted interaction term. It
falls out of multiplying failure probabilities, because the product is sub-additive on
the probability scale. And it reproduces, in the right direction and roughly the right
magnitude, the empirical finding Nguyen et al. 2026 cite from Witkowski et al.: "addition
of the pfkelch13 580Y allele to single-copy plasmepsin parasites increased the treatment
failure rate by 1%, but addition of the 580Y allele to multicopy plasmepsin parasites
increased the failure rate by 20%."

For AL the figure is flat at +15.0 pp, correctly, because the piperaquine genotype is
irrelevant to lumefantrine.

**This is the strongest single argument for the recommended form.** A weighted-sum-over-
mechanisms model, like the project's current `pressure`, is additive and therefore
*cannot* produce this behaviour at all. It would predict the same +Δ for 580Y regardless
of the partner drug's state — and would therefore have called Cambodia safe in 2013.

### 5.5 Does the linear mixture reproduce a published threshold?

Witkowski et al. report per-patient day-42 failure rates from 725 DHA-PPQ patients:
unamplified plasmepsin-2, 7/476 = **1.47%**; multicopy, 112/249 = **44.98%**. Feeding only
those two numbers into the frequency-weighted mixture `F(f) = (1 − f)·1.47% +
f·44.98%` and solving for the 10%-failure crossing gives:

> **f = 19.6% marker prevalence.**

The same paper's own linear regression on field efficacy data gives **22%**. Two
percentage points apart.

*Honest caveat:* both numbers come from the same dataset, so this is internal consistency
rather than independent replication. It nonetheless demonstrates that the
mixture form, given only two per-genotype failure rates, lands on the published
population-level threshold — which is precisely the operation Layer 4 needs to perform.

### 5.6 The same comparison for the project's current formula

Using the same two Witkowski rates, with `P(potent) = 1` and `pressure = f`:

| Marker prevalence *f* | Current form | Genotype mixture | Overstatement |
|---|---|---|---|
| 0.00 | 1.5% | 1.5% | 1.00× |
| 0.10 | 11.3% | 5.8% | 1.95× |
| 0.22 | 23.1% | 11.0% | 2.10× |
| 0.50 | 50.7% | 23.2% | 2.18× |
| 1.00 | **100.0%** | **45.0%** | **2.22×** |

The current form crosses the WHO 10% action threshold at `f ≈ 0.09`; the data put the
crossing at `f ≈ 0.20`. In operational terms it would declare a drug unusable at less
than half the marker prevalence at which the published evidence says it actually becomes
unusable — and at `f = 1` it reports certain failure where 55% of patients are cured.

---

## 6. Recommendation

### 6.1 The equation

For a region *r*, a year *y*, and a therapy composed of *m* components
`c = 1 … m` (for a single-agent drug, *m* = 1; for an ACT, *m* = 2):

$$
F(r, y) \;=\; \prod_{c=1}^{m} q_c(r, y)
\qquad\text{where}\qquad
q_c(r, y) \;=\; \bigl(1 - f_c(r,y)\bigr)\,\varphi_c^{\text{wt}} \;+\; f_c(r,y)\,\varphi_c^{\text{res}}
$$

$$
P(\text{works} \mid r, y) \;=\; 1 - F(r, y)
$$

**Every term:**

| Term | Meaning | Where it comes from | Units / range |
|---|---|---|---|
| `F(r,y)` | Probability that a treated, uncomplicated *P. falciparum* case in region *r*, year *y* fails treatment — **28-day PCR-corrected recrudescence**, per WHO 2009 | the output | 0–1 |
| `m` | Number of pharmacologically distinct components in the therapy | the drug's definition | 1, 2 or 3 |
| `c` | Index over components (e.g. artemisinin, partner drug) | — | — |
| `f_c(r,y)` | Local prevalence of the validated resistance marker for component *c*'s mechanism, as a **fraction of parasites**, in region *r*, year *y* | **Layer 3** (e.g. the spatiotemporal Gaussian-process surfaces of Niare et al. 2025 / Harrison et al. 2026) | 0–1 |
| `φ_c^wt` | Probability that component *c*, **given alone**, fails against a *marker-free* parasite | **Layer 1 + Layer 2.** Calibrated from monotherapy trial data where it exists; otherwise predicted from in-vitro potency via a PK/PD `EC50` | 0–1; empirically 0.1–0.35 |
| `φ_c^res` | Probability that component *c*, **given alone**, fails against a *marker-carrying* parasite | **Layer 2.** Requires a mechanism-specific potency shift (fold-change in `EC50`) | 0–1; empirically 0.2–0.8, **never 1** |
| `q_c(r,y)` | Component *c*'s expected failure probability against a randomly drawn local parasite | computed | 0–1 |

Reference values, from Nguyen et al.'s published table (the `AS`, `LM`, `AQ`, `PPQ`
monotherapy columns), for sanity-checking any Layer 1/2 prediction:

| Component | `φ^wt` (most sensitive genotype) | `φ^res` (most resistant genotype) | Levels in the table | Marker(s) |
|---|---|---|---|---|
| Artemisinin derivative | 0.311 | 0.759 | **2 (binary)** | `pfkelch13` validated propeller mutation |
| Piperaquine | 0.101 | 0.787 | **2 (binary)** | plasmepsin-2,3 amplification / `pfcrt` background |
| Mefloquine | 0.055 | 0.539 | **2 (binary)** | `pfmdr1` copy number |
| Lumefantrine | 0.130 (`TYY--`) | 0.578 (`KNFNF`) | **11 (graded)** | `pfcrt` K76, `pfmdr1` N86, `pfmdr1` 184F, `pfmdr1` copy number |
| Amodiaquine | 0.079 (`KNF--`) | 0.367 (`TYYYY`) | **8 (graded)** | `pfcrt` 76T, `pfmdr1` 86Y, `pfmdr1` Y184 |

**A qualification that matters.** Three components are genuinely binary in the published
table — artemisinin, piperaquine and mefloquine each take exactly two failure values, so
the two-parameter mixture `q_c = (1−f)φᵂᵗ + fφʳᵉˢ` is **exact** for them. Lumefantrine and
amodiaquine are not: they take 11 and 8 distinct values respectively, because several loci
contribute to each and `pfmdr1` copy number is a third axis. For those two, `f_c` cannot be
a single marker prevalence and `q_c` must be a mixture over the component's own genotype
classes:

$$
q_c(r,y) \;=\; \sum_{k} \pi_{c,k}(r,y)\,\varphi_{c,k}
$$

where *k* indexes that component's genotype classes and `π_{c,k}` their local
frequencies. The binary form is the two-class special case. **This is where the project's
`exposure weight` survives**, as the within-component structure — not as a cross-component
weighted sum.

### 6.2 Worked example

Artemether–lumefantrine, northern Uganda, 2024. `f_k13 = 0.2636` (Niare et al. 2025's
modelled k13 ART-R prevalence); `f_N86 = 0.90` (illustrative — `N86`, the
lumefantrine-tolerant allele, is near fixation in East Africa):

```
q_artemisinin  = (1 − 0.2636) × 0.311 + 0.2636 × 0.759 = 0.429
q_lumefantrine = (1 − 0.90)   × 0.172 + 0.90   × 0.281 = 0.270
F              = 0.429 × 0.270                          = 0.116
```

The lumefantrine figures 0.172 and 0.281 are the single-locus `86Y` → `N86` contrast
(table rows `KYY--C1` and `KNY--C1`), holding `pfcrt` K76 and `pfmdr1` Y184 fixed — not
that component's full 0.130–0.578 range. A production implementation should use the
multi-class form of §6.1 for lumefantrine.

→ **11.6% predicted 28-day PCR-corrected failure, i.e. 88.4% efficacy** — just above the
WHO 10% action threshold, which is consistent with Uganda being the country the published
modelling singles out for urgent policy change.

The project's current formula, with the same inputs and `pressure` as the equal-weight
mean of the two marker frequencies, returns **58.2% failure — five times higher.**

That the form reproduces the published table is verifiable: `F = 0.311 × 0.281 = 0.087`
against the table's `KNY--C1` AL entry of 0.915 (predicted efficacy 0.913), and
`F = 0.759 × 0.281 = 0.213` against `KNY--Y1`'s 0.795 (predicted 0.787).

*Caveat on the example:* 11.6% is above the ~5% PCR-corrected AL failure currently
observed in Ugandan therapeutic efficacy studies. That gap is a **calibration** issue in
`φ_lumefantrine`, not a structural one — Nguyen et al. flag it themselves, noting that
"AL efficacy studies conducted between 2005 and 2015 were largely done when the 76T allele
was circulating at high frequencies, i.e., these were not AL efficacy studies on wild-type
falciparum cases". The `φ` values must be re-fit against current data before the number is
quoted as a prediction.

### 6.3 What changes in the code

Three things, and only the first is structural:

1. **`ResponseCurve` gains a member** that takes `(f, φ_wt, φ_res)` per mechanism rather
   than a scalar `pressure`. `LINEAR` (`survival = 1 − pressure`) should be retained but
   renamed to something that says what it is — it is the special case `φ_wt = 0,
   φ_res = 1`, which this document finds unsupported.
2. **`pressure` stops being a renormalised weighted sum.** The current
   `Σ(w_m · f_m) / Σ(w_m)` collapses mechanisms belonging to *different drug components*
   into one number, which destroys exactly the artemisinin × partner-drug interaction that
   §5.4 shows is the point. Mechanisms must be grouped **by drug component** and combined
   multiplicatively across components; `exposure weight` survives only as a within-component
   weight when one component has several markers.
3. **`chemistry_score` stops multiplying the final answer and starts feeding `φ_c^wt`.**
   Layer 1 predicts potency, which is an `EC50`; `EC50` determines a monotherapy failure
   probability; that is `φ_c^wt`. Multiplying a probability-of-being-potent against a
   probability-of-local-survival is a category error that the equation above removes.

   > **Correction, 23 December 2026 — the first half of item 3 happened, the second half
   > cannot.** `chemistry_score` did stop multiplying the final answer, and the category
   > error is gone. But the proposed replacement — feeding Layer 1's output into `φ_c^wt` —
   > is **ill-posed, not merely unbuilt**, and this document was wrong to state its premise
   > as a chain of facts. Three links break. Layer 1 does not predict a potency: it emits a
   > binary label at a pChEMBL threshold of 6.0. The model's `EC50` is not a concentration:
   > the authors set `C₀ = 1.0` for every drug whatever its dose, so there is no scale for a
   > laboratory IC50 to land on, and normalising by `C_max` spreads the values 164-fold
   > where the fitted values span 1.67-fold. And substituting real potencies returns
   > `φ = 0.0009–0.0035` for every drug — better than 99.6% effective everywhere.
   >
   > The verdict was reproduced here from the published parameter table alone, to 1.37
   > percentage points mean error with nothing tuned, before being adopted.
   > `docs/EC50_CALIBRATION.md` carries the argument; `docs/ARCHITECTURE_LAYERS.md` carries
   > what the framework is permitted to claim as a result. `φ` therefore stays clinical or
   > labelled, and `chemistry_score` stays provenance.

**The withholding contract is strengthened, not weakened.** If no validated marker is
known for component *c*, `f_c` is undefined and `q_c` cannot be computed. The tempting
move — set `q_c = φ_c^wt`, i.e. assume no local resistance — is precisely the failure mode
[`combine.py`](../src/dse/decision/combine.py) already refuses, and the equation makes
that refusal structural rather than a policy flag: there is no value of `f_c` that means
"unknown". Layer 4 should keep refusing.

### 6.4 Is this honestly "the established form"?

No, and the document should not pretend otherwise. **No single functional form is
established in the literature** — there is no paper that writes
`P(failure) = g(marker prevalence)` and fits `g`. What is recommended above is the
arithmetic that the field's shared parameterisation *implies*, made explicit, plus
the one direct population-level regression that exists (Witkowski et al. 2017, linear).

It is recommended on the ground of **being least likely to mislead**:

- it cannot return certainty of failure, which the data never support;
- it cannot return certainty of success, because `φ^wt > 0` always;
- it reproduces the published 64-genotype table to within ~1 pp, so it inherits whatever
  validity three independent modelling groups' shared parameterisation has;
- it generates the artemisinin × partner-drug interaction rather than needing it bolted on,
  so it fails *conservatively* in the one configuration that has historically been
  catastrophic;
- and every term in it is separately measurable, so each can be checked or falsified on
  its own rather than only as a bundle.

---

## 7. What would have to be true for this recommendation to be wrong

Stated so that each is checkable, most serious first.

1. **If markers are not in linkage equilibrium, the factorisation breaks.** `F = ∏ q_c`
   assumes the marker for component 1 is distributed independently of the marker for
   component 2 across parasites. Resistance markers co-select — they travel together on
   successful lineages, which is the entire premise of Watson et al.'s "pre-existing
   partner-drug resistance facilitates artemisinin resistance". Where they are positively
   correlated, `∏ q_c` **under**estimates failure, because the double-resistant genotype is
   commoner than the product of its parts. *Check:* haplotype-level rather than
   marker-level prevalence (Foo & Flegg 2024 model haplotypes for exactly this reason).
   If Layer 3 can supply haplotype frequencies, use `F = Σ_g π_g ∏_c (1 − E_{c,g})`
   directly and drop the factorisation.
2. **If `φ^res` is not a constant but depends on the specific allele.** The form treats
   "carries a validated marker" as binary. Amaratunga et al. found that among 20 k13
   propeller alleles the mutant-to-wild-type clearance half-life ratio was between 2.0
   and 2.7 for 14 of them — but that leaves six outside that range, and `A578S` is
   explicitly not associated with resistance at all. *Check:* stratify `φ^res` by allele
   wherever Layer 3 reports allele-level rather than pooled prevalence.
3. **If the artemisinin and partner drug do not act independently within the host.** The
   multiplicative form is Bliss independence. Real ACTs are *sequential* — the artemisinin
   crashes the parasite biomass over three days and the partner drug then faces a much
   smaller population — so the partner drug's job depends on how well the artemisinin did.
   The PK/PD model captures this through the shared parasite density `P_t`; the closed-form
   product does not. *Check:* the ~1 pp residuals in §5.1 are the size of this effect
   *within the table's own calibration*; it could be larger at extreme resistance.
4. **If the clinical outcome is not driven by the marker at all.** See §8.1. For
   artemisinin markers in Africa this is currently the live possibility, not a hypothetical.
5. **If host immunity dominates.** Every `φ` above is implicitly an average over a study
   population's immunity. High-transmission African settings cure semi-immune patients
   whose parasites would recrudesce in a non-immune traveller. The form has no immunity
   term. Amaratunga et al.: "Background immunity, or its surrogate, age has a significant
   additional effect". *Check:* `φ^wt` and `φ^res` should at minimum be stratified by
   transmission intensity, which Layer 3 already carries as incidence.
6. **If `φ^wt` cannot be predicted from in-vitro potency.** §6.3 asks Layer 1 to supply
   `φ_c^wt` via an `EC50`. If the chemistry layer's potency predictions do not translate
   into clinically meaningful `EC50` shifts, the whole join is decorative. This is the
   project's own benchmarked layer and the most testable of these.

---

## 8. Limits: where the literature does not support this link

Per the brief, the inconvenient findings. These are more important than the confirming
ones, because the entire Layer 3 → Layer 4 join presumes the link exists.

### 8.1 For artemisinin markers in Africa, the link to *treatment failure* is not established

This is the most serious limitation found, and it strikes the mechanism the project leads
with.

- **Rwanda, Uwimana et al. 2021 (Lancet Infect Dis).** `pfkelch13` R561H present in 28 of
  218 (13%) pre-treatment samples. PCR-corrected day-28 AL efficacy: **97.0%, 93.8%,
  97.2%** across three sites — all comfortably above the WHO 90% line. R561H *was*
  associated with day-3 positivity in Masaka (p = 0.0005). The paper's own conclusion:
  "Although artemether-lumefantrine remains efficacious…". A validated ART-R marker at 13%
  prevalence with **no detectable effect on cure.**
- **Eritrea, Mihreteab et al. 2023 (NEJM).** `pfkelch13` R622I rose 8.6% → 21.0%
  (2016 → 2019). The modelled outcome is **day-3 positivity**, odds ratio 6.2 (2.5–15.5).
  Day-3 positivity is delayed clearance, not treatment failure.
- **WWARN meta-analysis, Amaratunga et al. 2019 (BMC Medicine), read in full.** Of seven
  African isolates with a propeller mutation (`S522C`, `A578S`, `Q613L`), "All of the seven
  isolates had PC1/2 < 2.8 h and exhibited no increase in PC1/2 compared to infections with
  wild type parasites. In fact, the geometric mean of PC1/2 was lower in isolates with
  propeller mutations compared to wild type isolates at the same study sites." The paper's
  general conclusion: "the pfk13 propeller region mutants observed outside the GMS do not
  show an association with slow parasite clearance." *This dataset predates the Rwandan,
  Ugandan and Ethiopian emergences and should not be read as the current position — but it
  is the largest pooled dataset and it found nothing.*

**The pattern across all three:** where artemisinin markers have a measurable clinical
correlate in Africa, that correlate is **parasite clearance rate or day-3 positivity, not
PCR-corrected treatment failure.** The project is building toward a failure prediction.
The evidence chain for its flagship mechanism currently stops one link short.

### 8.2 Most k13 mutations have no established meaning at all

Amaratunga et al.: "Global searches have identified almost 200 different non-synonymous
mutant pfk13 genotypes. Most mutations occur at low prevalence and have uncertain
functional significance." Under the WHO validation scheme, 6 alleles are validated,
8 "associated", and 18 isolated in numbers too small to evaluate. `A578S` — among the
commonest in Africa — is explicitly "not associated with artemisinin resistance".

A Layer 3 surface reporting "k13 prevalence" is therefore reporting an aggregate over a
set whose members mean different things, including nothing.

### 8.3 Marker-to-outcome associations are not reproducible across settings

The prior-art search already logged this for `pfcrt`; the titles alone make it plain, and
these were found this session via Europe PMC:

- *"Mutations in PFCRT K76T do not correlate with sulfadoxine-pyrimethamine-amodiaquine
  failure in Pikine, Senegal"* (Parasitol Res, 2008)
- *"Chloroquine clinical failures in P. falciparum malaria are associated with mutant
  Pfmdr-1, not Pfcrt in Madagascar"* (PLoS One, 2010)
- *"Pfcrt mutant haplotypes may not correspond with chloroquine resistance"*
  (J Infect Dev Ctries, 2014)

These are abstract/title-level only and are cited as evidence that the question is
contested, not for their numbers.

### 8.4 Therapeutic efficacy studies are structurally unable to settle this

Quoted in Nguyen et al.'s S2 Text from Ljolje et al. 2018, and the single most important
sentence in this document for understanding why no curve has been fitted:

> "therapeutic efficacy studies are not powered to test for the association between
> parasite genotypes and treatment outcome"

A WHO-protocol TES enrols 50–100 patients per site. If PCR-corrected failure is 5%, that
is 2–5 failure events per site. Stratifying 2–5 events across 64 genotypes is not
statistics. This is why the field's answer is a hand-curated table reviewed by clinicians
rather than a regression — and the project should not present its arithmetic as being
better-evidenced than that table is.

### 8.5 Failure can occur with no marker present

Niger 2022 (Malar J, 2025): PCR-corrected AL efficacy 93.5% at Baban Tabki with "No
validated or candidate pfkelch13 mutations were observed". Failure happened; the marker
did not explain it. `φ^wt > 0` is not a nicety — it is carrying real signal.

### 8.6 Drug classes where marker frequency predicts failure poorly

- **Artemisinins.** §8.1. The marker predicts *clearance*; the clinical failure is
  absorbed by the partner drug, which is exactly why "partial" resistance is the term.
- **Lumefantrine.** The association runs through the *wild-type* `N86` allele (aHR 4.74,
  Venkatesan et al. 2014 — abstract only) and through `pfmdr1` copy number (aHR 6.52), not
  through a conventional mutant. A framework assuming "mutant = resistant" inverts the sign.
  Copy number is continuous and, per Fançony et al. 2025, its *intra-infection fraction*
  matters: a qPCR score of 1.4 corresponds to only 25% of parasites carrying the
  amplification, yet predicted day-42 efficacy of 79% vs 97%. Binary marker presence loses
  this.
- **Sulfadoxine–pyrimethamine.** Not examined this session; flagged as unknown.

### 8.7 Piperaquine is the exception that proves the rule

The one place where the link is strong — Witkowski et al.'s aHR 20.4, sensitivity 0.94,
specificity 0.77, AUC 0.86 — is a **partner drug**, with a **copy-number** marker, in a
setting of **high failure rates** (up to 60%) that gave the study the events to detect it.
It is a poor template for the African artemisinin situation the project is actually
aiming at: low failure rates, SNP markers, and the resistance sitting on the *fast* drug.

---

## 9. PCR-corrected treatment failure

### 9.1 What it is

From WHO 2009 §5.2.5, verbatim:

> "In order to differentiate a recrudescence (same parasite strain) from a newly acquired
> infection (different parasite strain), a genotype analysis will be conducted. This is
> based on the extensive genetic diversity among the malaria parasite genes *msp1*, *msp2*
> and *glurp*. The genotypic profiles of pre- and post-parasite strains are compared."

Patients whose recurrent parasites are a *different* strain were re-infected by a new
mosquito bite; the drug did its job. Only *recrudescence* — the same strain re-emerging —
is the drug failing. In the WHO survival analysis, "falciparum reinfection" is **censored
on the day of reinfection** in the PCR-corrected analysis and excluded from the
per-protocol analysis; "For PCR-uncorrected results, all late clinical failures and late
parasitological failures on or after day 7 are considered as failures."

### 9.2 Does it change what the outcome variable means? Yes, decisively

It is the difference between two different events, and in high-transmission Africa they
differ enormously. Niger 2022:

| Site | PCR-**uncorrected** day-28 efficacy | PCR-**corrected** |
|---|---|---|
| Aderbissinat | 62.0% (54–74) | **100%** |
| Baban Tabki | 50.6% (42–62) | **93.5%** |
| Aguié | 95.4% (91–100) | 97.5% |
| Boboye | 98.7% (96–100) | 100% |

A 49-percentage-point swing at one site. Lagos 2024 is starker: 5.6% late parasitological
failure uncorrected, and after correction "no suspected LPF case was detected and ACPR
67/67 (100%)". **Every failure was a reinfection.**

For the project, three consequences:

1. **The validation target must be PCR-corrected 28-day failure**, because that is what
   the DxG table's cells are and what the consensus modelling defines failure as. Using
   uncorrected rates would compare the model against a quantity dominated by local
   mosquito biting rates, which is Layer 3's *incidence* channel, not its *resistance*
   channel.
2. **Correction is itself a modelling choice with no single right answer.** Niger and Benin
   used "the WHO three-out-of-three algorithm" with "a two-out-of-three algorithm … as a
   sensitivity analysis"; Angola used "pfmsp1/2 plus glurp, with analysis considering 2 or
   3 coincident markers". Different algorithms give different failure counts from the same
   blood spots. Any validation set the project builds inherits that choice and should
   record it.
3. **Day 28 and day 42 are different outcomes.** WHO: "Although a follow-up period of 42
   days is optimal for most medicines … even if follow-up periods longer than 28 days are
   required, the results at day 28 should always be reported in addition to the failure
   rate at day 42." Long-half-life partner drugs (piperaquine, mefloquine) need 42 days to
   show failure at all. Witkowski's figures are day-42; the DxG table is day-28. **These
   must not be mixed**, and the worked example in §6.2 is day-28 throughout.

---

## 10. What could not be read

Listed rather than described, per this project's rules.

| Source | Why |
|---|---|
| Watson et al. 2024, *Risk of selection and timelines…* (medRxiv 2024.08.28.24312699) | Cloudflare interstitial on medRxiv; reCAPTCHA on PMC; HTTP 500 from Europe PMC's preprint full-text endpoint. Neither bypassed. Abstract read only. See §4. |
| Venkatesan et al. 2014 (Am J Trop Med Hyg) | Open access but absent from Europe PMC's full-text corpus; `PMC4183414/fullTextXML` returned no document. **Abstract only** — the aHRs quoted in §3.3 and §8.6 are from the abstract, corroborated by Okell et al. 2018's in-text description ("parasites with the N86 wildtype genotype are 4.7 times more likely to recrudesce after AL treatment than parasites with the 86Y genotype"). The model specification (covariates, frailty terms, site effects) was **not** read. |
| Imperial College repository record for Watson et al. 2024 | Fetch blocked by this session's permission classifier. |
| WHO *Guidelines for the treatment of malaria* (the document the 10% threshold cross-references) | Not retrieved this session. **The derivation of the 10% figure therefore remains unestablished** — §3.5 reports only that the 2009 surveillance manual gives none. |
| Lancet Microbe 2022 supplementary appendix (pp. 2–24, the per-genotype efficacy detail) | Not retrieved; the equivalent content was read in full in Nguyen et al.'s S2 Text, which is the same parameterisation. |
| *In Silico Investigation of the Decline in Clinical Efficacy of ACTs…* (Antimicrob Agents Chemother, 2018) | Not open access; `PMC6256805/fullTextXML` returned no document. **Abstract only.** It is the one dedicated within-host PK/PD treatment-failure paper found, and its finding that "The loss of the ring-stage activity of the artemisinin derivative caused the greatest increase in the treatment failure rate" is reported here from the abstract alone. Worth a second attempt. |
| Sulfadoxine–pyrimethamine marker–failure literature | Not searched this session. Flagged as a gap in §8.6. |

---

## 11. Open questions this leaves

1. `φ^wt` and `φ^res` need re-fitting against post-2015 trial data; the DxG values carry a
   documented bias from pre-2012 `pfcrt` 76T prevalence (§6.2 caveat).
2. Whether Layer 3 can supply **haplotype** rather than marker frequencies, which would
   let the project drop the linkage-equilibrium assumption entirely (§7.1). Foo & Flegg
   2024 model haplotypes; whether their surfaces are obtainable was not checked.
3. Whether the artemisinin component's `φ^res` should be derived from **clearance
   half-life** instead of failure, given §8.1 — the ratio is measured (1.5–2.7×) where
   failure is not. That would require a clearance-to-failure step the literature does not
   currently provide.
4. Whether `exposure weight` has any remaining role once mechanisms are grouped by drug
   component (§6.3).
