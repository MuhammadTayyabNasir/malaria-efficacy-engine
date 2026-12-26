# WHO Malaria Threats Map: what arrived, and what it reaches

> **Status, 26 December 2026.** Both downloads are in hand. Layer 3 has measured contents
> for the first time, and one half of `phi` is now a clinical measurement rather than an
> assumption. The other half is still assumed, and this document says so in the same
> breath as the result.

## 1. The two databases are not interchangeable

| | Molecular marker studies | Therapeutic efficacy studies |
|---|---|---|
| Rows | 2 993 surveys → 6 087 genotype rows | 1 723 study arms |
| Years | **1993–2024** | **2010–2025** |
| Countries | 75 | 71 |
| Species | *P. falciparum* only | falciparum, vivax, malariae, ovale, knowlesi |
| Answers | how common an allele is (`pi`) | what happened to patients |

The theme's advertised range of 1993–2026 belongs to the **marker** database. The efficacy
database starts in **2010**. An earlier note in `EPIDEMIOLOGY_JOIN.md` carried the wider
range across both; it is corrected there.

Both ship as `.xlsx` with no CSV alternative, which is why `openpyxl` is now a runtime
dependency. **Every percentage in both files is stored as text**, including the three
outcome columns — and nine efficacy rows hold the literal string `nan`, which parses as a
float and would have travelled on as a silent `NaN`. The reader rejects non-finite values
for that reason; `test_an_unreadable_percentage_is_none_rather_than_zero` pins it.

## 2. What the marker database actually covers

Four marker types, and no others:

| `MM_TYPE` | Surveys | Gene | Reported as |
|---|---|---|---|
| `Pfkelch13` | 1 852 | `pfk13` | codon, e.g. `C580Y` |
| `Pfmdr1 amplifications` | 477 | `pfmdr1` | `MC` — multiple copies |
| `Pfplasmepsin 2-3 amplifications` | 454 | `pfplasmepsin2-3` | `MC` |
| `Pfcrt K76T` | 210 | `pfcrt` | `Pfcrt` — the K76T mutant |

The knowledge base grades markers in **seven** genes. The four above are what the source
publishes, so the rest get no measured frequency at all:

| Drug | Assembles on real data? | Why |
|---|---|---|
| artemisinin and its derivatives | **yes** | `pfk13`, one gene, well covered |
| mefloquine | **yes** | `pfmdr1` amplification |
| sulfadoxine, pyrimethamine | no | needs `pfdhps` / `pfdhfr` — **not published here** |
| lumefantrine | no | needs `pfmdr1` **N86**, a point mutation — only amplifications here |
| atovaquone | no | needs `pfcytb` — not published here |
| chloroquine | no | `pfcrt` **and** `pfmdr1`: two genes, and the assembly refuses |
| piperaquine | no | `pfcrt` **and** `pfplasmepsin2-3`: same |

The last two are not a source gap. They are the linkage-equilibrium refusal that
`assemble.py` was written to make, and haplotype frequencies — not more surveys — are what
would lift it.

**63.4 % of observed `pfk13` mutant rows carry an allele the knowledge base grades**
(23 of its 25 alleles are seen; `E252Q` and `N537D` never appear). The remaining 36.6 %
are ungraded codons, compound genotypes such as `A675V/C469Y`, and the labels `unspecified`
and `others`.

## 3. Three things the reader refuses to do quietly

**An unreported allele is not an absent allele.** Declaring absence is a separate, opt-in
function, and it applies only to surveys that resolved every parasite they genotyped —
no `unspecified`/`others` label, proportions closing to 100 % within 0.6 points, no
compound genotype. **2 829 of 2 983** surveys qualify. The other 154 keep their silence,
and `assemble_component` refuses on them, which is the behaviour Layer 4 exists for.

**A denominator is not pooled across surveys that never looked.** An allele's isolate count
sums only the surveys that reported it or resolved completely. Two tests pin both
directions with hand-computed numbers: a survey that resolved and found nothing *does*
dilute the frequency (0.10 → 0.025); one that never looked *does not*.

**A population failure rate is not `phi`.** See §5.

## 4. The n = 1 problem, and why the guard was already there

Sorting region-years by validated `pfk13` frequency puts **Rwanda 2011 at 100 %**. The
survey behind it is one isolate — *"Cases imported from Rwanda to China", n = 1*. So are
Rwanda 2016 (n = 1), Cambodia 2023 (n = 9) and China 2015 (n = 2).

`assemble_component`'s `minimum_denominator` already refuses these. With it set to 50 the
ranking becomes:

| Region | Year | Validated `pfk13` mass | Isolates |
|---|---|---|---|
| VN | 2022 | 1.000 | 152 |
| VN | 2021 | 0.976 | 139 |
| VN | 2020 | 0.973 | 334 |
| VN | 2019 | 0.953 | 1 301 |
| KH | 2015 | 0.915 | 615 |
| KH | 2014 | 0.906 | 608 |
| LA | 2022 | 0.881 | 67 |

Vietnam, Cambodia, Laos — **the Greater Mekong Subregion**, which is where artemisinin
resistance is independently known to be near fixation. The framework was not told this.
It is the first time the join has reproduced a known fact from data rather than asserted
one, and it is weak evidence of correctness rather than of usefulness: reproducing what is
already known is the floor, not the contribution.

## 5. `phi`: one half measured, one half still assumed

`phi` is failure probability **given a genotype class**. An efficacy study measures failure
in a mixed population, which is `sum_k pi_k * phi_k` — the mixture, not a component. Reading
it straight into `phi_marker` would assume every patient carried the resistant allele.

The two coincide where the mixture is not mixed. Where an accepted allele's frequency is
near zero, the observed failure rate **is** the wild-type `phi`, with no model in between.
That is the only inference `anchor_phi_from_efficacy` draws:

| Therapy | `phi_wild_type` | Patients | Arms | Max mutant fraction |
|---|---|---|---|---|
| Artemether-lumefantrine | **0.0195** | 15 315 | 215 | 0.020 |
| Artesunate-amodiaquine | **0.0146** | 7 088 | 81 | 0.018 |

> **Corrected 26 December 2026, after an independent review.** The first published figures
> were 0.0198 from 23 613 patients and 0.0166 from 12 010, and a third row for
> dihydroartemisinin-piperaquine that could not be reproduced and has been withdrawn. The
> estimates themselves barely moved; the guard behind them did. The anchor used to admit a
> region-year on the frequency of the *graded* alleles alone, so Ethiopia 2022 entered a
> **wild-type** estimate with 43.8 % of its 858 isolates carrying a `pfk13` mutation,
> because only 0.23 % of them carried a validated one. "The mixture has one component" was
> therefore an unchecked claim. The guard now runs on the survey's own wild-type
> proportion, which is the quantity the claim is about, and the anchor reports both
> ceilings. The smaller sample is the cost, and it is the right cost.

The arms that qualify are fewer than before because a region-year must now be quiet in
every genotype class, not merely in the graded ones.

**This retires an invented number.** The worked examples in the test suite used
`phi_wild_type = 0.311`. The measured value is **0.0195** — roughly **sixteen times
smaller**. Every illustrative failure probability computed before today was wrong in that
direction, and `FAILURE_RESPONSE_CURVE.md` §6 should be read with that in mind.

**The resistant end is not measured, and `anchor_phi_from_efficacy` returns `None` there
by design.** It would need region-years where an allele is near fixation *and* the therapy
was tested *and* enough patients were followed; in this source that combination is thin
enough that a number from it would be an anecdote. So a decision assembled from this data
still reports `phi_source = assumed` for its mutant class, and
`DecisionPolicy.require_clinical_phi` still refuses it. That is correct, not a shortfall.

## 6. The question that changed what these numbers mean — settled

> **Resolved, 26 December 2026.** The rates **are PCR-corrected**: recrudescence only in
> the numerator, PCR-confirmed reinfections struck from the denominator. WHO's methods
> text for the database this download extracts says so, Annex 2 of the 2020
> *Report on antimalarial drug efficacy, resistance and response* repeats the paragraph
> over the published rates, and ten arms checked against four open-access source papers
> match those papers' corrected figures — and their denominators — rather than their
> uncorrected ones. [`PCR_CORRECTION.md`](PCR_CORRECTION.md) is the evidence, source by
> source, with the four limits that survive it.
>
> So `phi_wild_type` needs no adjustment for PCR correction and nothing stated elsewhere in this
> repository has to be re-stated. It is a day-28 PCR-corrected per-protocol failure rate,
> which is what `combine.py` already defines `phi` as and what §9 of
> [`FAILURE_RESPONSE_CURVE.md`](FAILURE_RESPONSE_CURVE.md) requires of the back-test
> target. The two numbered consequences below are **withdrawn**: a figure from this column
> *may* be reported as a PCR-corrected failure rate, and the back-test does not have to
> hedge about which quantity it compared.
>
> One thing the answer does not reach: the download carries no per-row flag, so an
> individual study that departed from the method cannot be identified from the file. WHO
> names Haiti's chloroquine studies as uncorrected and those rows are not in this
> download, which is pinned by a test. That bound is on confidence per row, not on the
> indicator.

The original wording is kept below, which is this project's convention for a superseded
claim.

**Neither the WHO glossary nor the download states whether the failure rates are
PCR-corrected.** It says only *"Percentage of patients with treatment failure"*.

This is not pedantry. An uncorrected rate counts a *new* infection during follow-up as a
failure of the drug; the Niger 2022 study in `FAILURE_RESPONSE_CURVE.md` reports
**50.6–98.7 % uncorrected** against **93.5–100 % corrected** for the same patients. If
these are uncorrected, `phi_wild_type = 0.0198` is an overestimate of drug failure and the
back-test compares against the wrong quantity.

Two things follow until it is settled:

1. **No number derived from this column may be reported as a PCR-corrected failure rate.**
2. The back-test must state which it assumed.

How to settle it: the WHO *Report on antimalarial drug efficacy, resistance and response*
defines the indicator the map publishes; several per-study `CITATION_URL` values point at
papers that report both, so a handful of rows can be checked against their own sources.
Neither has been done. It is the first thing to do before any back-test number is quoted.

## 7. What exists now, and what does not

**Exists.** 12 664 marker-frequency rows across 438 region-years, validating against
`MarkerFrequencySchema`. 1 714 efficacy arms validating against `TreatmentEfficacySchema`.
A measured `phi_wild_type` for two therapies, now known to be PCR-corrected. 75 tests.

**Does not.** The back-test itself. Pairing is proven: **254 country-years** carry both a
marker survey and an efficacy study, which is the join the code actually performs. (437
country-year-*site* triples also coincide, but **nothing in the code joins on site**, and an
earlier draft of this document quoted that larger number as though something did.) Nothing
yet predicts and compares. A resistant-end `phi`. A
region-code mapping from ISO2 to the environmental ingester's geography — and `ISO2` is not
always ISO 3166-1 here: some Tanzanian rows carry `TA` and others `TZ`, so a mapping built
on it would split one country in two ([`PCR_CORRECTION.md`](PCR_CORRECTION.md) §7). Any
drug outside the artemisinins and mefloquine. ~~An answer to §6~~ — answered, and §6 says
what it was.

## 8. How to check every claim here

| Claim | Command |
|---|---|
| Readers and guards | `pytest tests/boundary/test_who_threats_map.py` — 75 tests |
| The real files parse | the same, with `data/who/` present; they skip without it |
| Pairing count | `test_the_two_downloads_pair_in_enough_places_to_be_worth_joining` |
| Weighting arithmetic | `test_two_surveys_combine_weighted_by_the_isolates_behind_them` |
| Absence is opt-in | `test_an_unresolved_survey_declares_nothing_absent` |
| `phi` is not the mixture | `test_phi_is_measured_only_where_the_mixture_is_not_mixed` |
| The rates are PCR-corrected | [`PCR_CORRECTION.md`](PCR_CORRECTION.md) §8, which lists one test per claim |

## 9. Attribution

Required by the terms accepted at download, and reproduced wherever these rows are
published:

> WHO, Malaria Threats Map, 2026, accessed 26 December 2026, with acknowledgement of the
> countries having provided the underlying data through their ministries of health and
> national malaria control programmes.

WHO's full disclaimer ships with each download and is reproduced in `data/who/README.md`
when the files are committed. Not every contributor permitted their data to be shared, so
the published extract is not the whole of the map.
