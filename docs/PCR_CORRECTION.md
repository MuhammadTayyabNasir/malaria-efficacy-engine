# Are the WHO Malaria Threats Map treatment-failure rates PCR-corrected?

> **Verdict: yes.** `TREATMENT_FAILURE_PP` and `TREATMENT_FAILURE_KM` in the therapeutic
> efficacy download are **PCR-corrected** — their numerator is recrudescence only, and
> patients whose recurrence was genotyped as a new infection are removed from the
> denominator rather than counted as failures. WHO states this in the database's own
> methods text and repeats it verbatim in the annex of the report the download feeds; ten
> study arms checked against four open-access source papers match the papers'
> **PCR-corrected** figures and not their uncorrected ones, to the decimal and, in eight
> of the ten, to the patient. So `phi_wild_type` is an estimate of drug failure, not of
> mosquito biting, and the back-test target is the quantity `combine.py` already says
> `phi` is: **day-28 PCR-corrected recrudescence**. §6 lists the four exceptions that
> survive this answer, none of which touches the artemisinin therapies the project uses.

This document replaces the open question recorded in [`WHO_THREATS_MAP.md`](WHO_THREATS_MAP.md)
§6 and in decision D-25 of [`DECISIONS.md`](DECISIONS.md). Both now point here.

---

## 1. Why the question had to be settled before anything else

An **uncorrected** rate counts a *new* infection acquired during follow-up as a failure of
the drug. The gap is not a rounding difference. [`FAILURE_RESPONSE_CURVE.md`](FAILURE_RESPONSE_CURVE.md)
§9.2 already records Niger 2022 at **50.6–98.7 % efficacy uncorrected against 93.5–100 %
PCR-corrected for the same patients** — a 49-point swing at one site. The Tanzania arm
measured in §4 below swings by **22.6 points**: 75.4 % uncorrected, 98.0 % corrected.

Had the column been uncorrected, three things in this repository would have been wrong at
once: `phi_wild_type = 0.0198` would have been an overestimate of drug failure inflated by
local transmission intensity; the back-test would have compared a resistance prediction
against a quantity dominated by biting rates, which is Layer 3's *incidence* channel and
not its *resistance* channel; and nothing in the code would have said so.

It is also why none of the three routes below was taken on its own. A definition read in
isolation can be aspirational. An arithmetic match on one arm can be a coincidence. The
answer here is the same from all three.

---

## 2. Route 1 — WHO's own definition of the indicator

### 2.1 The download's glossary does not say

The `Glossary` sheet of `MTM_THERAPEUTIC_EFFICACY_STUDY_20261226.xlsx`, read in full,
defines the two outcome columns as:

> | `TREATMENT_FAILURE_PP` | Percentage of patients with treatment failure |
> | `TREATMENT_FAILURE_KM` | Estimated percentage of patients with treatment failure at the end of the follow up period based on Kaplan Meier curves |

Neither mentions PCR. Seventeen variables are glossed and none of them does. The question
was therefore real: the file as shipped does not answer it.

### 2.2 The database's methods text does say, in terms

The download is an extract of WHO's *Global database on antimalarial drug efficacy and
resistance*, and that database's page states the method. Read 26 December 2026 at
<https://www.who.int/teams/global-malaria-programme/case-management/drug-efficacy-and-resistance/antimalarial-drug-efficacy-database>,
under **Therapeutic efficacy study data**, verbatim:

> "Studies have a minimum follow-up period of 28 days, with polymerase chain reaction
> (PCR)-correction to distinguish between treatment failures caused by reinfection from
> those caused by recrudescence."

and immediately after it:

> "Treatment failure rates are calculated using the per-protocol method. This analysis
> includes only patients who complete the entire study follow-up and have a clear outcome
> of either treatment success or failure. Patients who do not complete follow-up, deviate
> from the study protocol, or withdraw are excluded from the analysis. Treatment failure
> rates using the Kaplan-Meier analysis are provided when available."

and, tying that text to this download rather than to some other product:

> "A summary of treatment failure rates by treatment and country is available on the
> dashboards of the Malaria Threats Map."

Those three sentences answer the question and also name the two columns. "Calculated using
the per-protocol method" is `TREATMENT_FAILURE_PP`; "provided when available" is
`TREATMENT_FAILURE_KM`, which is indeed absent from 262 of the 1 714 arms.

### 2.3 The same paragraph, in the report the download feeds

The identical wording appears in the WHO *Report on antimalarial drug efficacy, resistance
and response: 10 years of surveillance (2010–2019)* (WHO, 19 November 2020, ISBN
978-92-4-001281-3), PDF at
<https://iris.who.int/server/api/core/bitstreams/72f1791d-c205-4a26-94a5-6458c4f28eb5/content>.
**Annex 2, "Summary of treatment failure rates grouped by species, treatment, country and
WHO region"**, opens:

> "Data from the most recent TES are summarized in the reports below. The reports provide
> a complete overview of treatment failure rates grouped by species, treatment and
> country. Treatment failure rates are calculated using the per-protocol method. This
> analysis includes only patients who complete the entire study follow-up and have a clear
> outcome of either treatment success or failure. Patients who do not complete follow-up,
> deviate from the study protocol, or withdraw are excluded from the analysis. Studies
> have a minimum follow-up period of 28 days, with polymerase chain reaction
> (PCR)-correction to distinguish between treatment failures caused by reinfection from
> those caused by recrudescence."

That the annex of treatment-failure rates and the database page carry the *same* paragraph
is what makes this a definition of the published indicator and not a general statement
about good practice.

### 2.4 What "failure" is a failure of

The report also reproduces the outcome classification the protocol uses (Box 3, citing
*Methods for surveillance of antimalarial drug efficacy*, WHO 2009). A patient is a
failure if they meet **early treatment failure**, **late clinical failure** or **late
parasitological failure**, and a success — ACPR — on:

> "absence of asexual parasitaemia at the end of follow-up (on day 28 or 42), irrespective
> of axillary temperature, in patients who did not previously meet any of the criteria of
> ETF, LCF or LPF."

and the correction step on top of that classification:

> "In patients in whom recurrent parasitaemia appears during follow-up, molecular
> genotyping is performed to distinguish new P. falciparum infections from recrudescences
> […] The distinction is significant, because recrudescence indicates failure of the
> treatment, whereas a new infection does not."

So the indicator is: of the patients who completed follow-up, the fraction whose
parasitaemia recurred *and* genotyped as the same strain.

### 2.5 Where the answer was not found, so nobody repeats the search

Three WHO pages were read and none of them defines the indicator: the Malaria Threats Map
page, the drug-efficacy landing page, and *Tools for monitoring antimalarial drug
efficacy*. The last comes closest and still stops short —

> "PCR-corrected treatment failure rates are now the preferred end-point in regulatory
> clinical trials and for monitoring antimalarial drug efficacy."

— which says what is preferred, not what was published. The answer is on the **database**
page, which is one click further in and is the page the download actually belongs to.

---

## 3. Route 2 — the data against its own citations

959 of the 1 714 arms carry a `CITATION_URL`, 949 of them to PubMed or PubMed Central.
PubMed's HTML cookie-walls automated readers, so the papers were reached through NCBI's
public ID-converter and E-utilities APIs instead and read as full text. Four open-access
papers were chosen because they report corrected **and** uncorrected figures for the same
patients, and because three of the four are high-transmission African settings where
reinfection is common and therefore where the two figures diverge most.

### 3.1 The arms, and which figure WHO's number matches

Percentages are failures. Where a paper reports ACPR (cure), the failure figure is
100 − ACPR; the paper's own wording is quoted in §3.2.

| WHO `study_id` | Site, year, therapy | WHO `n` | WHO PP | WHO KM | Paper, **uncorrected** PP | Paper, **PCR-corrected** PP | Paper, corrected KM | Matches |
|---|---|---|---|---|---|---|---|---|
| 1824 | Ujiji, TZ 2011, AS-AQ | 50 | **2.0 %** | **1.7 %** | 24.6 % | **2.0 %** | **1.7 %** | corrected |
| 1827 | Kyela, TZ 2012, AL | 31 | **9.7 %** | **8.5 %** | 22.2 % | **9.7 %** | **8.5 %** | corrected |
| 1837 | Kyela, TZ 2015, AL | 60 | **0.0 %** | **0.0 %** | 6.2 % | **0.0 %** | **0.0 %** | corrected |
| 1838 | Rufiji, TZ 2015, DHA-PPQ | 71 | **0.0 %** | **0.0 %** | 1.4 % | **0.0 %** | **0.0 %** | corrected |
| 1822 | Muheza, TZ 2011 (see note) | 29 | **0.0 %** | **0.0 %** | 3.3 % | **0.0 %** | **0.0 %** | corrected |
| 1826 | Chamwino, TZ 2012, AL | 23 | 4.3 % | 4.3 % | 4.3 % | 4.3 % | 4.3 % | uninformative — no reinfections |
| 1828 | Masasi (Nagaga), TZ 2012, AL | 39 | 0.0 % | 0.0 % | 0.0 % | 0.0 % | 0.0 % | uninformative — no failures |
| 1823 | Kibaha, TZ 2011, AS-AQ | 26 | 0.0 % | 0.0 % | 0.0 % | 0.0 % | 0.0 % | uninformative — no failures |
| 1713 | Nouna, BF 2016, AS-AQ | 91 | **4.4 %** | — | 9.4 % | **4.4 %** (recomputed, §3.3) | — | corrected |
| 1899 | Kassena Nankana East, GH 2011, AS-AQ | 300 | **2.0 %** | — | 4.8 % | **2.0 %** | — | corrected |
| 1863 | Buno Bedele (Chewaka), ET 2017, AL | 75 | **4.0 %** | **3.9 %** | 5.3 % | **4.0 %** | 3.8 % | corrected |

Eight of the eleven arms discriminate. All eight match the corrected figure. None matches
the uncorrected one. Three cannot discriminate because the study found no failures or no
reinfections, and they are listed so the sample is not quietly filtered to the
convenient rows.

**Note on 1822/1823.** The paper runs AS-AQ at Ujiji and Kibaha and AL at Muheza; WHO
labels 1822 "Muheza, Artesunate-amodiaquine" and 1823 "Kibaha, Artesunate-amodiaquine".
WHO's `n` for 1822 is 29, which is the paper's **Muheza AL** denominator exactly, so the
site is right and the drug label is not. WHO's `n` for 1823 is 26 against the paper's 25.
Neither discrepancy bears on PCR correction, and neither was chased further; both are
recorded in §7 as follow-ups.

### 3.2 The sources, quoted

**Tanzania, 7 arms** — Ishengoma *et al.*, *Efficacy and safety of AL, ASAQ and DHAPQ for
the treatment of uncomplicated Plasmodium falciparum malaria in Tanzania*, Malar J 2018;
PMID 30333022, PMC6192314, doi `10.1186/s12936-018-2524-x`. Read as full text via
<https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=6192314&rettype=xml>.
The paper prints the two analyses as two tables, which is what makes it decisive:

> "Table 2 Treatment responses […]: PCR uncorrected […] 2011 ASAQ Ujiji 73 0 8 (11.0) 13.8
> (6.5–24.7) 10.8 (4.4–20.9) **75.4 (63.1–85.2)** 76.1 (64.0–84.6)"

> "Table 3 Treatment responses […]: PCR corrected […] 2011 ASAQ Ujiji 73 8 (11.0) 12 (16.4)
> 3 (4.1) 0 (0.0–7.1) 2 (0.1–10.6) **98 (89.4–99.9) 98.3 (88.8–99.8)**"

WHO records that arm as 2.0 % per-protocol and 1.7 % Kaplan–Meier. 100 − 98 = 2.0 and
100 − 98.3 = 1.7. The uncorrected pair would have been 24.6 and 23.9.

**Burkina Faso** — Mueller *et al.*, PLOS ONE 2019; PMID 31600221, PMC6786573, doi
`10.1371/journal.pone.0222993`. Pooled across its two AS-AQ arms, Table 5:

> "Adequate clinical and parasitological response (ACPR) no 5 (10.6%) 4 (8.2%) **9 (9.4%)**
> […] Adequate clinical and parasitological response (ACPR) adjusted for reinfection no 2
> (4.3%) 2 (4.1%) **4 (4.2%)** […] missing 3 1 4"

**Ghana** — Abuaku *et al.*, Malar J 2021; PMID 33407454, PMC7788723, doi
`10.1186/s12936-020-03553-6`:

> "The crude (PCR–unadjusted) day 28 adequate clinical and parasitological response (ACPR)
> rate by intention-to-treat (ITT) analysis was 94.5% (291/308) […] and by per protocol
> (PP) analysis was **95.2% (280/294)** […]. The overall day 28 PCR-adjusted ACPR rate was
> 98.0% (299/305) […] by ITT and **98.0% (288/294** […]) by PP analysis."

WHO's 2.0 % is 100 − 98.0, the PCR-adjusted figure. The crude figure would have been 4.8 %.

**Ethiopia** — Kassahun *et al.*, Malar J 2020; PMID 32650784, PMC7350688, doi
`10.1186/s12936-020-03307-4`:

> "Four treatment failures, three LPF […] and one LCF case at day-14 were observed, giving
> PCR-uncorrected failure rate of **5.3% (4/76)** […]. By PCR correction, only the LCF was
> confirmed as a reinfection case with a failure rate of **4% (95% CI0.8–11.2)**."

> "PP PCR-uncorrected cure rate (95% CI) 72/76;94.7 (87.1–98.5) PP PCR-corrected cure rate
> (95% CI) **72/75;96.0** (88.8–99.2)"

WHO records `n = 75` and 4.0 %. That is `72/75` exactly — the paper's **corrected**
denominator, which is the uncorrected 76 with the one reinfected patient removed.

This paper also states the arithmetic WHO's text implies, which is worth having in the
project's own words:

> "PCR-corrected per protocol analysis excluded participants lost to follow-up,
> with-drawn, with falciparum re-infection, and undetermined PCR whilst Kaplan–Meier
> analysis censored last day of follow-up for those lost to follow-up as well as those
> withdrawn or with falciparum re-infection."

### 3.3 The denominators are the strongest part of the evidence

A matching percentage could in principle be a coincidence. A matching **patient count**
could not, because the corrected and uncorrected analyses have different denominators: the
corrected one removes the reinfected. Reconstructing WHO's `SAMPLE_SIZE` from each paper's
own disposition figures:

| WHO `study_id` | WHO `n` | Arithmetic from the paper | |
|---|---|---|---|
| 1824 Ujiji | 50 | 73 enrolled − 8 excluded/lost − 12 reinfection − 3 unknown PCR | = **50** |
| 1826 Chamwino | 23 | 26 − 3 − 0 − 0 | = **23** |
| 1827 Kyela 2012 | 31 | 44 − 8 − 3 − 2 | = **31** |
| 1828 Masasi | 39 | 62 − 23 | = **39** |
| 1837 Kyela 2015 | 60 | 80 − 16 − 3 − 1 | = **60** |
| 1838 Rufiji | 71 | 82 − 10 − 0 − 1 | = **71** |
| 1822 Muheza | 29 | 32 − 2 − 0 − 1 | = **29** |
| 1713 Nouna | 91 | 96 analysed − 5 reinfections (8 LPF uncorrected → 3 corrected) | = **91**, and 4 failures ÷ 91 = **4.40 %** |
| 1899 Kassena Nankana | 300 | 308 ITT − 8 reinfections | = **300**, and 6 recrudescences ÷ 300 = **2.00 %** |
| 1863 Chewaka | 75 | 76 − 1 reinfection | = **75**, and 3 failures ÷ 75 = **4.00 %** |

Ten of eleven reconstruct exactly. The rule is uniform and is the one §2.2 describes:
**numerator = PCR-confirmed recrudescences; denominator = patients completing follow-up,
minus those whose recurrence genotyped as a new infection and minus those whose PCR was
indeterminate.**

Two of the papers publish a corrected rate that keeps reinfections in the denominator —
Burkina Faso's 4.2 % (4/96) and Ghana's 2.0 % (288/294) — and WHO's figures are 4.4 % and
2.0 % on the reduced denominators. WHO recomputed rather than copied, which is exactly
what the download's own `Disclaimer` sheet reserves the right to do, verbatim:

> "For data extracted from publications, please note that when the values of relevant
> variables were not directly provided in the publications or were analyzed differently
> than recommended by WHO, values were calculated from the reported data."

This also corrects a detail of the project's own schema. `TreatmentEfficacySchema.sample_size`
was documented as "Patients who completed follow-up: not lost, not withdrawn", following
WHO's glossary. It is that **minus reinfections and indeterminate PCR**. §5 fixes the
comment.

---

## 4. Route 3 — the internal evidence, which agrees

None of this is conclusive alone. All of it points the same way, and it is here because a
reader can check it against the workbook without leaving the repository.

**995 of 1 714 arms record exactly zero treatment failure** — 745 of the 1 366 *P.
falciparum* arms, 54.5 %. Over 28 or 42 days of follow-up in the high-transmission African
settings that dominate this file, an uncorrected zero is close to impossible: the Tanzania
paper above found 11–22 % uncorrected failure at three of its sites and zero after
correction at two of them. A majority of exact zeros is what a recrudescence-only indicator
looks like.

**Kaplan–Meier sits at or below per-protocol, never meaningfully above.** Of the 1 452 arms
carrying both, 1 188 are identical, 246 have KM below PP, and 18 have KM above it; the mean
difference is −0.0014. That is the signature of the censoring §3.2 quotes — the corrected
KM analysis censors reinfected patients at their recurrence date rather than dropping them,
which slightly lowers the estimate relative to the per-protocol fraction. An uncorrected
survival analysis, which accrues reinfections as events over time, would run *above* a
per-protocol rate, not below.

**Day-3 positivity and failure are only loosely related** (Pearson r = 0.43 across the 1 253
arms reporting both). `POSITIVE_DAY_3` is a clearance marker for artemisinin partial
resistance, not a failure, and the project already treats it as one; the correlation is
consistent with that and is reported here only to close the third strand the task named.

**Every arm behind the measured `phi` is a 28-day arm.** Artemether-lumefantrine is 627
arms at 28 days against 3 at 42; artesunate-amodiaquine is 241 arms, all 28; and
dihydroartemisinin-piperaquine is 234 at 42 against 1 at 28, which is WHO's protocol
working as intended, piperaquine being the long half-life partner. Re-running
`anchor_phi_from_efficacy` with `follow_up_days=42` returns `None` for both therapies that
produced an anchor, and with `follow_up_days=28` returns exactly what the unrestricted call
returns. So the measured wild-type `phi` is unambiguously a **day-28** quantity, which is
what [`FAILURE_RESPONSE_CURVE.md`](FAILURE_RESPONSE_CURVE.md) §9 requires and what
`combine.py` defines `phi` as. Nothing was pooled across follow-up windows.

---

## 5. What this changes in the repository

**The direction of the error, had the answer gone the other way, was the one that
mattered.** It did not. `phi_wild_type` needs no adjustment, no caveat on its magnitude,
and no re-statement anywhere. The numbers recorded in `WHO_THREATS_MAP.md` §5 and D-25
stand as measurements of PCR-corrected day-28 per-protocol treatment failure.

Four changes follow, all small:

1. `TreatmentEfficacySchema`'s docstring said "Whether these are PCR-corrected is not
   stated by the source" and forbade reporting any figure from the column as a
   PCR-corrected rate. Both are now false and are replaced by the answer.
2. `sample_size`'s comment is corrected per §3.3: reinfections and indeterminate PCR are
   excluded from it too, not only losses and withdrawals.
3. `who_threats_map.py` gains two constants that carry the finding into the code rather
   than leaving it in prose — `TREATMENT_FAILURE_IS_PCR_CORRECTED` and
   `RELAPSING_SPECIES` — and `anchor_phi_from_efficacy` now **refuses** a species in the
   latter instead of returning a number, for the reason in §6.1.
4. `WHO_THREATS_MAP.md` §6, D-25 and `ROADMAP.md` point here. Their original wording is
   kept beside the resolution, which is this project's convention for superseded claims.

What does **not** change: `PhiSource` still has no default, the mutant-class `phi` is still
`ASSUMED`, and `require_clinical_phi` still refuses a decision assembled from this data.
This answer makes the measured half trustworthy. It does not measure the other half.

---

## 6. What this answer does not cover

Four limits, stated because each is a way a later reader could over-read §1.

### 6.1 Non-falciparum arms are a different quantity

348 of the 1 714 arms are not *P. falciparum*: 290 *P. vivax*, 27 *P. malariae*, 22 *P.
ovale*, 9 *P. knowlesi*. For *P. vivax* and *P. ovale*, genotyping **cannot** do what §2.4
describes, because a recurrence may be a **relapse** from a dormant liver stage rather than
a recrudescence or a new infection. The 2020 report says so directly:

> "recurrent parasitaemia […] caused not only by reinfection or recrudescence but also by
> relapse due to activation of" hypnozoites

A "PCR-corrected" failure rate for those 312 arms is therefore not a recrudescence-only
rate in the sense this document establishes for *P. falciparum*. The project uses
falciparum only, and `anchor_phi_from_efficacy` already defaulted to it; the change in §5.3
turns that default into a refusal, so a future caller cannot pass `species="P. vivax"` and
receive a relapse-contaminated `phi` that looks like every other one.

### 6.2 WHO itself flags individual studies that were not corrected

The method in §2.2 is the database's rule, not a guarantee about every row. The 2020 report
names an exception in prose:

> "The studies in Haiti were not PCR corrected; thus, some of the failures may be
> reinfections."

and, on the heterogeneity behind the rule:

> "The PCR analysis used in the classification of P. falciparum patients as having
> recrudescence or reinfection sometimes differs from the methodology recommended in the
> WHO protocol. Some studies do not use PCR correction, whereas others use the msp2 marker
> alone, or use msp1 and msp2 without glurp."

**Haiti is not in this download.** No row has `COUNTRY_NAME` or `ISO2` matching Haiti, which
is consistent with the `Disclaimer` sheet's "not every contributor has allowed us to share
their data". So the one exception WHO names by country is not a row the project holds. But
the download carries **no per-row flag** for correction status or genotyping algorithm, so
an individually uncorrected row elsewhere in the 1 714 cannot be identified from the file.
This is the one part of the question that **cannot be determined from available sources**,
and it is a bound on confidence per row, not on the indicator's definition.

### 6.3 Correction is itself a modelling choice

[`FAILURE_RESPONSE_CURVE.md`](FAILURE_RESPONSE_CURVE.md) §9.2 already records that
different algorithms — three-out-of-three versus two-out-of-three, with or without *glurp*,
microsatellites instead of *msp1/msp2/glurp* — give different failure counts from the same
blood spots. "PCR-corrected" names a family of analyses, and this download does not say
which member produced each row. Any validation set built from it inherits that
unidentified choice.

### 6.4 The glossary still does not say

Nothing here was obtained from the file. A future download whose methods page has moved or
changed must be re-checked, not assumed; §8 says how in one command.

---

## 7. Noticed in passing, not acted on

Three things found while checking, each a follow-up rather than part of this answer:

- **`ISO2` is not always ISO 3166-1 alpha-2.** Study 1824 and its siblings carry
  `COUNTRY_NAME = "TA"` and `ISO2 = "TA"` for sites that are unambiguously Tanzanian
  (Ujiji, Kibaha, Kyela), while other Tanzanian rows use `TZ`. A region-code mapping built
  on `ISO2` will split one country in two. `WHO_THREATS_MAP.md` §7 already lists that
  mapping as not existing; this is a constraint on it.
- **Drug label on study 1822.** WHO says artesunate-amodiaquine where its own cited source
  says artemether-lumefantrine, with a denominator matching the source's AL arm (§3.1).
- **`n` on study 1823** is 26 against the source's 25.

None affects the verdict. All three are the kind of thing a back-test should notice before
it trusts a row, and none of them was pursued here because the task was one question.

---

## 8. How to check every claim in this document

| Claim | How |
|---|---|
| The glossary says nothing about PCR | open the `Glossary` sheet of the efficacy workbook; 17 rows, none mentions it |
| WHO's definition (§2.2) | fetch the database page URL above and read "Therapeutic efficacy study data" |
| The same paragraph in Annex 2 (§2.3) | `pdftotext -layout` the report PDF and search for "SUMMARY OF TREATMENT FAILURE RATES" |
| The 11 arms' WHO figures (§3.1) | `read_efficacy_studies` and filter on `citation_url` |
| The papers' figures (§3.2) | the four E-utilities URLs; each is open access |
| Zeros, KM-vs-PP, day-3 (§4) | `test_the_failure_rates_look_like_a_recrudescence_only_indicator` |
| 28-day only (§4) | `test_the_measured_anchor_rests_only_on_twenty_eight_day_arms` |
| Non-falciparum refusal (§6.1) | `test_a_relapsing_species_is_refused_rather_than_anchored` |
| Haiti absent (§6.2) | `test_the_one_country_who_flags_as_uncorrected_is_not_in_this_download` |

## 9. Attribution

> WHO, Malaria Threats Map, 2026, accessed 26 December 2026, with acknowledgement of the
> countries having provided the underlying data through their ministries of health and
> national malaria control programmes.
