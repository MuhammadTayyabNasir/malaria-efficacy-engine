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

**62.8 % of observed `pfk13` mutant rows carry an allele the knowledge base grades**
(1 677 of 2 671; 23 of its 25 alleles are seen, `E252Q` and `N537D` never). The remaining
37.2 % are ungraded codons and compound genotypes — joined with `/` 31 times
(`A675V/C469Y`) and with `&` 39 times (`E461G&C580Y`), which is 39 more than the reader
used to detect — plus two truncated labels, `581D` and `K479`, that name no codon at all.
The `unspecified` and `others` rows are *not* in this denominator: `_normalise_genotype`
classifies them `unresolved`, not `mutant`.

> Two earlier figures here were wrong, in opposite directions. 62.3 % counted the 45
> sentinel rows as mutants, which the module's own vocabulary does not. 63.4 % was right
> for the file as it was then read, and became wrong when
> `resolve_marginal_totals` (§3) stopped counting 43 marginal-total rows as observations.
> `test_the_published_phi_figures_recompute_from_the_committed_workbooks` now recomputes
> the figures this document rests on, so the next such drift fails a test.

## 3. Three things the reader refuses to do quietly

**An unreported allele is not an absent allele.** Declaring absence is a separate, opt-in
function, and it applies only to surveys that resolved every parasite they genotyped —
no `unspecified`/`others` label, no genotype class that names more than one allele, no
allele reported twice, and proportions closing to 100 % within 0.6 points. **2 789 of
2 983** survey-genes qualify (`pfcrt` 209/210, `pfk13` 1 659/1 842, `pfmdr1` 475/477,
`pfplasmepsin2-3` 446/454). The other 194 keep their silence, and `assemble_component`
refuses on them, which is the behaviour Layer 4 exists for.

**A published marginal total is not a second observation.** 43 surveys — every one of them
`pfk13` in Uganda 2023 or 2024 — report the same allele twice, and the larger figure is the
total of the smaller plus the compound classes containing that allele. The evidence is the
arithmetic: in 42 of 43 the larger equals that sum to the published precision, and in
**43 of 43** the survey closes to 1.000 once the larger row goes, where none closed before.
`resolve_marginal_totals` drops a repeat only when dropping it produces that closure. Any
repeat the test cannot explain stays two contradictory readings of one quantity, and the
allele is published for no one.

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
| KH | 2015 | 0.918 | 615 |
| KH | 2014 | 0.906 | 608 |
| KH | 2021 | 0.884 | 112 |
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

Measured over the 12 `pfk13` alleles the knowledge base grades **validated**, at day-28
follow-up, with both admission ceilings at 2 %. Every figure in this table is recomputed
from `data/who/` by
`test_the_published_phi_figures_recompute_from_the_committed_workbooks`, because the number
moves with all three of those choices and the first draft of this document named none of
them:

| Therapy | `phi_wild_type` | Patients | Arms | Mean mutant fraction | Max |
|---|---|---|---|---|---|
| Artemether-lumefantrine | **0.0162** | 13 973 | 200 | 0.0045 | 0.020 |
| Artesunate-amodiaquine | **0.0149** | 6 176 | 78 | 0.0049 | 0.018 |

**Read the mean, not the max.** A maximum over region-years bounds nothing — one small arm
sitting at the ceiling moves it while contributing almost no patients — and on this
download the two differ more than four-fold. The mean is the mixture the *patients* were
drawn from, so it is the one that bounds the error. The observed rate is
`pi*phi_mut + (1-pi)*phi_wt`, so at `pi` = 0.0045 an unaccepted mutant failing at 0.3, 0.5
or 0.8 pulls artemether-lumefantrine's wild-type component to 0.0149, 0.0140 or 0.0127 —
**at most 0.35 percentage points**, and that is the whole residual error of the method for
that therapy.

**Why the 2 % ceiling was left alone, and where it is not good enough.** An earlier review
argued the ceiling was an order of magnitude too loose, computing the contamination *at* the
ceiling. No pool sits at the ceiling — the median admitted arm has `pi` = 0 — so that
arithmetic does not apply to the realised pool. What tightening actually does, measured:

| Ceiling | AL `phi` | AL patients | AS-AQ `phi` | AS-AQ patients |
|---|---|---|---|---|
| 2 % (used) | 0.0162 | 13 973 | 0.0149 | 6 176 |
| 1 % | 0.0162 | 11 041 | 0.0176 | 4 877 |
| 0.5 % | 0.0160 | 9 000 | 0.0199 | 4 022 |
| 0 % | 0.0152 | 7 457 | 0.0182 | 3 206 |

For artemether-lumefantrine the estimate moves 0.10 pp across that whole range, a third of
its mixture bound, so the ceiling is not what the number depends on. **For
artesunate-amodiaquine it moves 0.50 pp, more than its own 0.39 pp mixture bound** — the
estimate is more sensitive to where the line is drawn than to the contamination the line
excludes, which is a thin-sample problem that no choice of ceiling fixes. That is stated
here rather than hidden by picking the ceiling that suits: `phi_wild_type` for
artesunate-amodiaquine should be read as 0.015–0.020, not as three significant figures.

> **Corrected twice, both times after an independent review found the guard rather than the
> number at fault.** The first figures were 0.0198 from 23 613 patients and 0.0166 from
> 12 010. The first correction gave 0.0195 and 0.0146: the anchor had been admitting a
> region-year on the frequency of the *graded* alleles alone, so Ethiopia 2022 entered a
> **wild-type** estimate with 43.8 % of its 858 isolates carrying a `pfk13` mutation,
> because only 0.23 % of them carried a validated one.
>
> The second correction gives the figures above, and found two more ways the same claim was
> going unchecked. `build_wild_type_fractions` pooled only rows *labelled* `WT`, so the 281
> surveys that account for all their isolates across mutant classes alone — a survey saying
> every isolate carried a mutation — were dropped: Thailand 2017 published a wild-type
> fraction of **1.000** while 36 of its 51 genotyped isolates carried a `pfk13` mutation,
> and 41 `pfk13` region-years were overstated the same way. And the anchor matched each arm
> to its **start year** alone, although 785 of 1 714 arms span more than one calendar year
> and four span seven; the 17 artemether-lumefantrine arms whose region stopped being quiet
> partway through their own span fail at **5.74 %** against the 1.96 % of the pool they were
> averaged into. The wild-type correction alone moves 0.0195 to 0.0196; requiring quiet in
> every surveyed year of the span is what then moves 0.0196 to **0.0162**, and it is the
> largest single correction this table has taken.
>
> The dihydroartemisinin-piperaquine row was withdrawn in the first correction as
> irreproducible. **That was wrong**: it reproduces exactly — 0.0110 from 89 patients in one
> arm (Tanzania 2017–2019) — under the same parameters as the other two. It stays out of the
> table for the honest reason instead: one arm of 89 patients is an anecdote, and the
> `minimum_patients` threshold of 50 is too low to have caught it.

The arms that qualify are fewer than before because a region-year must be quiet in every
genotype class rather than only the graded ones, must have *said* what its wild-type share
was, and must stay quiet for as long as the arm ran.

**This retires an invented number.** The worked examples in the test suite used
`phi_wild_type = 0.311`. The measured value is **0.0162** — roughly **nineteen times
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

**Exists.** 1 545 marker-frequency rows across 294 region-years from what the surveys
reported, rising to 6 236 rows across 441 region-years once absence is declared for the
four genes' graded alleles — both validating against `MarkerFrequencySchema`. 688
wild-type-fraction rows, of which 2 carry a survey that never stated its wild-type share
and are therefore excluded from the anchor. 1 714 efficacy arms validating against
`TreatmentEfficacySchema`. A measured `phi_wild_type` for two therapies, known to be
PCR-corrected and now recomputed from the workbooks by a test. 104 tests.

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
| Readers and guards | `pytest tests/boundary/test_who_threats_map.py` — 104 tests |
| The real files parse | the same, with `data/who/` present; they skip without it |
| Pairing count | `test_the_two_downloads_pair_in_enough_places_to_be_worth_joining` |
| Weighting arithmetic | `test_two_surveys_combine_weighted_by_the_isolates_behind_them` |
| Absence is opt-in | `test_an_unresolved_survey_declares_nothing_absent` |
| `phi` is not the mixture | `test_phi_is_measured_only_where_the_mixture_is_not_mixed` |
| **Every figure in §5** | `test_the_published_phi_figures_recompute_from_the_committed_workbooks` |
| A marginal total is not an observation | `test_the_larger_of_a_repeated_pair_is_read_as_a_marginal_total` |
| A `WT`-less survey is not silent | `test_a_survey_with_no_wild_type_row_reports_a_wild_type_fraction_of_zero` |
| An arm must be quiet for its whole span | `test_an_arm_is_refused_where_its_own_later_years_were_not_quiet` |
| `&` is a separator too | `test_no_real_survey_declares_an_allele_absent_that_it_reports_in_a_compound` |
| Copy number can declare absence | `test_the_real_copy_number_surveys_can_declare_an_amplification_absent` |
| The closure tolerance sits in a gap | `test_the_closure_tolerance_sits_in_a_real_gap_in_the_real_file` |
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
