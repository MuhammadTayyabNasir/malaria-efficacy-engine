# Independent review — PR #3, `feat/who-threats-map`

**Reviewer:** independent agent session. **Date:** 26 December 2026.
**Scope reviewed:** `src/dse/ingest/who_threats_map.py`, the two new schemas in
`src/dse/contracts/schemas.py`, `src/dse/decision/assemble.py` as the consumer,
`tests/boundary/test_who_threats_map.py`, `docs/WHO_THREATS_MAP.md`, decisions D-24 and
D-25, and both committed workbooks in `data/who/`.

**Baseline.** `./.venv/Scripts/python.exe -m pytest tests/boundary/test_who_threats_map.py -q --no-cov`
→ `71 passed in 18.68s` at the branch tip, and `75 passed` after the concurrent edits
described below. Nothing in this report is a test failure; every finding below is something
the suite does not look at.

**State reviewed.** The branch tip plus uncommitted working-tree edits present on
26 December 2026, which another session was making to `who_threats_map.py` and
`schemas.py` while this review ran (the PCR-correction constants, `RELAPSING_SPECIES` and
the vivax/ovale guard in `anchor_phi_from_efficacy`). Those edits touch docstrings, two
constants and a species refusal that cannot fire for the default `P. falciparum`, and I
re-ran every demonstration below against the file as it now stands: findings 1, 1b, 2, 3
and 7 all reproduce unchanged. Note only that they settle the open question in
`docs/WHO_THREATS_MAP.md` §6, which is therefore now stale against the code; that is their
work in flight, not a defect in PR #3 as pushed, so it is not a finding here.

Findings are ordered by how much damage they do. **Confirmed** means I produced the wrong
number or the wrong behaviour and the command is shown. **Suspected** means I could not
demonstrate it on this snapshot and say so.

---

## 1. CONFIRMED — `declare_unobserved_absent` never declares a copy-number allele absent, and the resulting frequencies are inflated

**File:** `src/dse/ingest/who_threats_map.py:279` and `:291`.

```python
reported = {(row.ID, row.marker_gene, row.mutation) for row in studies.itertuples(index=False)}
...
        if (study_id, gene, allele) in reported:
            continue
```

`reported` is keyed on `(ID, gene, mutation)`. For `pfmdr1` and `pfplasmepsin2-3` the
accepted allele *is* `None` — `_normalise_genotype` returns `None` for an amplification
because the knowledge base grades it with a null codon (line 169-172, and the knowledge
base confirms: `pfplasmepsin2-3` has exactly one graded allele and its `mutation` is NaN).
But `_normalise_genotype` also returns `None` for the **wild-type** row (line 167). So in
any survey that reported `WT`, the key `(ID, gene, None)` is already in `reported`, and the
zero row for the amplification allele is skipped by the `continue`.

The guard that is supposed to distinguish them — `genotype_kind` — is not part of the key.

### 1a. It refuses where it should answer

304 of the 477 `pfmdr1` surveys resolved completely and found no amplification. Not one of
them produces a frequency row, so `assemble_component` hits the very refusal
`declare_unobserved_absent` exists to lift:

```
pfmdr1 surveys that RESOLVED and found no amplification: 304
     region_code  year  denominator
ID
3323          UG  2018          520
3253          ZA  2018          482
...
  survey 3323  UG 2018 n=520: 6 pfmdr1 rows, null-mutation rows: 0
      assemble_component -> AssemblyError: Layer 3 has no frequency for UG in 2018 for 1 of 1
      accepted 'mefloquine' alleles: pfmdr1 (no codon). Treating a missing allele as absent
      would let a gap in the survey rea...

Contrast: a region-year where amplification WAS reported
  KH 2011 -> TherapyComponent(... local_frequency=0.2045 ... is_resistant=True)
```

So mefloquine assembles in Cambodia 2011, where 20.4 % of parasites are amplified, and
refuses in Uganda 2018, where a 520-isolate survey resolved completely and found none. The
only region-years Layer 4 can answer for are the ones where resistance was found. That is
the opposite of the direction the module docstring (lines 46-50) claims to protect.

It also contradicts `docs/WHO_THREATS_MAP.md` §2, which lists **mefloquine → "yes,
`pfmdr1` amplification"** as one of only two drugs that assemble on real data. On the real
download it assembles only where the amplification is present.

### 1b. Where a country-year mixes both kinds of survey, the published frequency is wrong

Worse than a refusal: when one survey in a country-year *did* report `MC`, the null-mutation
row exists, so nothing refuses — but the resolved amplification-free surveys were never
added, so their isolates never reach the denominator.

Vietnam 2019 has 31 `pfmdr1` surveys. Five reported `MC`; 25 resolved and reported 100 %
wild type (including survey 3486, n = 423).

```
As published by build_marker_frequencies:
     region_code  year mutation  marker_frequency  denominator
1511          VN  2019      NaN          0.024546          372

  numerator (amplified isolates)            = 9.1
  denominator as computed                   = 372  -> frequency 0.0245
  resolved amplification-free surveys excluded: 25 surveys, 1102 isolates
  denominator that should be used           = 1474  -> frequency 0.0062
  overstatement factor                      = 3.96x
```

**The published `pfmdr1` amplification frequency for Vietnam 2019 is 0.0245 when the
evidence says 0.0062 — a 3.96× overstatement, on a denominator that omits 1 102 of the
1 474 isolates genotyped.** D-24's third sub-decision — "a survey that resolved and found
nothing *does* dilute the frequency" — is implemented for codon alleles and silently not
implemented for copy-number alleles.

### 1c. The test that would have caught it exists, for the other gene only

`test_a_resolved_survey_that_saw_nothing_does_dilute_the_frequency`
(`tests/boundary/test_who_threats_map.py:301`) pins exactly this rule, with `pfk13` and
`C580Y`. Its copy-number twin fails. Save as `demo.py` and run
`./.venv/Scripts/python.exe demo.py`:

```python
import pandas as pd
from dse.ingest.who_threats_map import build_marker_frequencies, declare_unobserved_absent

def _study(sid, *, genotypes, denominator):
    return [{"ID": sid, "MM_TYPE": "Pfmdr1 amplifications", "marker_gene": "pfmdr1",
             "mutation": m, "genotype_kind": k, "proportion": p, "region_code": "UG",
             "year": 2020, "denominator": denominator, "source": "a national programme"}
            for m, p, k in genotypes]

studies = pd.DataFrame(
    _study(1, genotypes=((None, 0.90, "wild_type"), (None, 0.10, "mutant")), denominator=100)
  + _study(2, genotypes=((None, 1.00, "wild_type"),), denominator=300))
filled = declare_unobserved_absent(studies, alleles={"pfmdr1": [None]})
print("rows added:", len(filled) - len(studies), "(expected 1)")
row = build_marker_frequencies(filled).iloc[0]
assert int(row["denominator"]) == 400, "survey 2's 300 amplification-free isolates were dropped"
```

```
rows added: 0 (expected 1)
denominator = 100   (the pfk13 twin asserts 400)
frequency   = 0.1000   (the pfk13 twin asserts 0.0250)
AssertionError: survey 2's 300 amplification-free isolates were dropped
```

**Fix direction.** Key `reported` on the genotype class as well as the mutation — e.g.
`(ID, gene, mutation, kind)` with the lookup asking for `kind == "mutant"` — so a
wild-type row stops standing in for a null-codon mutant allele. Then add the copy-number
twin of the dilution test.

---

## 2. CONFIRMED — duplicate genotype rows double the published denominator

**File:** `src/dse/ingest/who_threats_map.py:333-339`.

The source contains 86 mutant rows (43 surveys) where the same `(ID, gene, mutation)`
appears twice with *different* proportions. `read_marker_studies` keeps both, and
`build_marker_frequencies` sums `denominator` over rows, not over surveys.

```
duplicate (ID, gene, mutation) mutant rows: 86
          ID     GENOTYPE PROPORTION  proportion  denominator genotype_kind
5555  104581        A675V       7.18      0.0718          181        mutant
5556  104581        A675V       8.29      0.0829          181        mutant
5557  104581  A675V/C469Y       1.10      0.0110          181        mutant
5558  104581        C469Y      23.76      0.2376          181        mutant
5559  104581        R622I       0.00      0.0000          181        mutant
5560  104581           WT      67.96      0.6796          181     wild_type

published row:
     region_code  year mutation  marker_frequency  denominator
1379          UG  2023    A675V          0.124449         8493
isolates actually genotyped in that country-year: 4757
```

**Uganda 2023 `A675V` is published with a denominator of 8 493 against 4 757 isolates
genotyped — 1.79× the parasites that exist.** `MarkerFrequencySchema`'s own docstring
(`schemas.py:313-317`) makes this load-bearing: "A frequency without the number of
parasites it was measured in is not a measurement", and `assemble_component`'s
`minimum_denominator` guard — the one `docs/WHO_THREATS_MAP.md` §4 credits with refusing
the n = 1 Rwanda row — is calibrated on exactly this column. An inflated denominator makes
a thin survey pass a guard it should fail.

Mitigating, and worth stating: all 43 affected surveys are *unresolved* (the duplicate
pushes their proportions past closure — survey 104581 totals 1.0829), so the absence
declaration is not poisoned by them. But `build_marker_frequencies` never consults
`survey_resolution`, so the inflated denominator is published anyway.

**Fix direction.** Either de-duplicate on `(ID, gene, mutation)` in `read_marker_studies`
with a loud warning, or compute the denominator as a sum over distinct surveys rather than
over rows. Both are behaviour changes and should be a decision, not a patch.

---

## 3. CONFIRMED — the `phi` anchor's stated justification is false, and the headline number rests on an undocumented parameter

**File:** `src/dse/ingest/who_threats_map.py:494-561`; `docs/WHO_THREATS_MAP.md` §5;
`docs/DECISIONS.md` D-25.

### 3a. The number reproduces — under one parameterisation out of several

The docs give `phi_wild_type = 0.0198` from 23 613 patients in 345 arms. **I reproduce it
exactly**, but only with `association_strength == "validated"` `pfk13` alleles *and* the
absence declaration applied:

```
absence+all25              phi=0.0203 patients=21417 arms=310 max=0.0198
noabsence+all25            phi=0.0298 patients=4471  arms=55  max=0.0197
absence+validated          phi=0.0198 patients=23613 arms=345 max=0.0198   <-- the published number
noabsence+validated        phi=0.0182 patients=3188  arms=52  max=0.0180
absence+C580Y,R561H        phi=0.0230 patients=24642 arms=357 max=0.0198
noabsence+C580Y,R561H      phi=0.0396 patients=2555  arms=41  max=0.0180
```

Neither the docstring, nor §5, nor D-25 states which allele set was used. The choice moves
the answer from 0.0182 to 0.0396 and the evidence base from 2 555 patients to 24 642.
**No test pins any of this.** §8 of the doc ("How to check every claim here") offers
`test_phi_is_measured_only_where_the_mixture_is_not_mixed` for "`phi` is not the mixture",
which is a synthetic two-row fixture; nothing in the repository recomputes 0.0198, and no
script does either (`grep -rn "0.0198" --include=*.py` finds only documentation).

The third row of §5's table does **not** reproduce. The doc reports
Dihydroartemisinin-piperaquine at 0.0110 from 89 patients in 1 arm; with the same
parameterisation that reproduces row 1 I get a different pool, and with the full graded set
I get 0.0159 from 5 544 patients in 63 arms. The doc builds an argument on that row resting
on one arm. I could not find parameters that give 89 patients.

### 3b. "The mixture has one component" is not what the code checks

D-25: *"where an accepted allele's frequency is near zero, the observed population failure
rate is the wild-type `phi`, because the mixture has one component"*. Line 462 of the
module: *"with no model in between"*.

`mass` (line 521) sums only the alleles passed in — for the published number, 12 of the
knowledge base's 25 graded `pfk13` codons, and none of the ungraded ones. Measuring the
non-wild-type mass directly from the surveys' own `WT` proportions (which cannot
double-count, unlike summing allele rows):

```
  patients in arms with a measurable WT fraction: 23613 of 23613
  patient-weighted mean non-wild-type mass: 0.02207
  vs the validated mass the anchor checks : 0.01979 (its reported ceiling)
  patient-weighted mean pi over VALIDATED alleles only: 0.000920

  admitted with validated pi<=0.02 but >10% of isolates NOT wild type: 3
                    pi_val    non_wt    d
ET          2022  0.002266  0.438336  858
KE          2013  0.000000  0.125354  415
NG          2010  0.000000  0.124875    8
```

**Ethiopia 2022 is pooled into the wild-type `phi` with 43.8 % of its 858 genotyped
isolates carrying a `pfk13` mutation, because the 0.23 % that happens to be a *validated*
codon is below 2 %.** Across the whole pool the mixture's non-wild-type component averages
2.21 %, twenty-four times the 0.092 % the anchor actually measures.

There *is* a model in between, and it is nowhere stated: **every genotype class that is not
an accepted allele is assumed to fail at the wild-type rate.** That assumption may well be
right — a codon is ungraded precisely because its effect is not established — but it is an
assumption, it is untested, and D-19's whole point is that a failure probability must say
where it came from. `PhiAnchor.marker_mass_max` exists, by its own docstring (line
465-467), so "the claim can be checked"; it reports 0.020 and conceals that the relevant
mass reaches 0.438.

### 3c. The 2 % threshold is far looser than the quantity it guards

Solving the mixture for the wild-type component, `phi_wt = (obs − pi·phi_mut)/(1 − pi)`,
with the pooled observation 0.01979:

| `phi_mut` | using pi = 0.00092 (validated only) | using pi = 0.0221 (all non-wild-type) |
|---|---|---|
| 0.3 | 0.01953 | 0.01357 |
| 0.5 | 0.01935 | 0.00898 |
| 0.8 | 0.01907 | 0.00225 |
| 1.0 | 0.01889 | −0.00258 |

And at the ceiling the function actually admits — `maximum_marker_mass = 0.02` — a 2 %
mutant fraction failing at 0.8 contributes 0.0158 of failure, **80 % of the entire 0.0198
estimate**. The threshold is only safe because the realised validated mass (0.00092) came
out 22× below it; as a *guard* it is an order of magnitude too loose for the quantity being
measured. Were the anchor applied to a therapy whose qualifying region-years sat near the
ceiling, the number would be dominated by the component the method claims to exclude.

This matters more than usual because §5 and D-25 use the measured value to retire the old
`phi_wild_type = 0.311` as "fifteen times" too large. The same arithmetic applied to the
new number says it is itself an overestimate by up to an order of magnitude if unaccepted
`pfk13` mutants carry any appreciable failure risk — the same direction of error, from the
same kind of unstated assumption.

**What I checked and found correct in this function:**

- `marker_mass_max` **is** computed over the region-years actually used, not over all quiet
  ones (`quiet.loc[list(used)]`, line 560). I recomputed the max over the pooled arms
  independently: 0.019785, matching the reported 0.0198.
- The pooling **is** patient-weighted, not study-weighted. I recomputed
  `sum(failure·n)/sum(n)` = 0.019790 against the reported 0.0198.
- `arms[[...]]` at line 529 selects rows by a boolean list, and an empty list would be read
  by pandas as an empty *column* selector — but the preceding `arms.empty` path and the
  following `if arms.empty: return None` make that case benign.

---

## 4. CONFIRMED — documentation figures that do not reproduce, and a test weaker than its own docstring

| Claim | Where | Actual |
|---|---|---|
| "**426** country-year-site triples carry both kinds of study" | `WHO_THREATS_MAP.md` §7 | **254** `(region, year)` pairs. `read_marker_studies` does keep `SITE_NAME`, but no code anywhere joins on it. |
| "62 tests" | `WHO_THREATS_MAP.md` §7, §8 | **71** collected at the branch tip, 75 with the in-flight edits. The figure was already wrong when written. |
| "62.3 % of observed `pfk13` **mutant rows** carry an allele the knowledge base grades" | `WHO_THREATS_MAP.md` §2 | **63.375 %** (1 720 / 2 714) of rows whose `genotype_kind == "mutant"`. 62.341 % is obtained only by putting the 45 `unspecified`/`others` rows in the denominator — and `_normalise_genotype` classifies those as `unresolved`, not mutant. The sentence then lists those labels as part of "the remaining 37.7 %", so the denominator is inconsistent with the module's own vocabulary. |

`test_the_two_downloads_pair_in_enough_places_to_be_worth_joining`
(`tests/boundary/test_who_threats_map.py:904`) is the test the doc points at. Its docstring
says *"426 country-year-site triples... pinned so a bad merge cannot hide"*; the assertion
is `assert len(marker_keys & efficacy_keys) > 200` over `(region_code, year)` pairs. A
regression that cut the join from 254 to 201 pairs — a 21 % loss — passes. The test asserts
substantially less than its name and docstring claim.

**Figures that do reproduce**, for the record: 2 993 marker surveys; 2 983 reaching
resolution; **2 829 of 2 983** resolved and 154 not; 12 664 frequency rows across 438
region-years; 1 714 efficacy arms; `A675V/C469Y` in 45 rows; `unspecified`/`others` 45
times (29 + 16); 23 of 25 graded `pfk13` alleles seen with `E252Q` and `N537D` absent; the
85 non-closing surveys running 0.003 to 1.3161; years 1993–2024 and 2010–2025.

---

## 5. CONFIRMED (weak test) — an assertion the code makes unfalsifiable

`test_the_real_marker_download_reaches_the_layer_four_contract:884` asserts

```python
assert (frequencies["marker_frequency"] <= 1.0).all()
```

immediately after `build_marker_frequencies` applied `.clip(upper=1.0)` to that column.
The assertion cannot fail for any input. It reads as a check on the data and is a check on
the clip.

---

## 6. MINOR / LATENT — `clip(upper=1.0)` contradicts the consumer's stated policy

**File:** `who_threats_map.py:339` against `assemble.py:225-232`.

`assemble._marker_mass` refuses a mass above one with *"This is a data defect and is not
clipped."* The producer of those same frequencies clips.

**To be fair to the author: the clip is unreachable on this data and hides nothing today.**
I checked: the maximum single survey proportion is exactly 1.0, the maximum aggregated
frequency is exactly 1.0, and **0 rows** were changed by the clip. It cannot fire by
construction either — `sum(p·d)/sum(d) ≤ max(p) ≤ 1` whenever every proportion is ≤ 1.

The one input that *would* make it fire is a single `PROPORTION` cell above 100, which is
precisely the data defect that most deserves to stop the pipeline. The two modules should
agree; `assemble`'s stance is the right one.

---

## 7. MINOR — the anchor matches a multi-year study to its first year only

**File:** `who_threats_map.py:531-534`, which zips `arms["region_code"]` with
`arms["year_start"]`. `year_end` is read, validated, and never used.

```
arms spanning more than one calendar year: 785 of 1714
span in years: {0: 929, 1: 562, 2: 91, 3: 61, 4: 1, 5: 66, 7: 4}
AL falciparum arms spanning >1 year: 244 of 630
```

**46 % of efficacy arms span more than one calendar year, up to seven.** A study that ran
2015–2020 is paired with the 2015 marker survey and the intervening resistance trajectory
is ignored. For a quantity whose entire justification is "resistance was near zero *here,
then*", that is a real gap. It is not wrong so much as unstated: nothing in the docstring,
§5 or D-25 mentions that the match is on the start year.

---

## 8. MINOR — the closure tolerance is sound, but its stated reason is 10× too loose

**File:** `who_threats_map.py:107-111`. The docstring justifies 0.006 as admitting
rounding: *"The source rounds to two decimals across up to a dozen classes, so exact
closure is not available."*

Two-decimal **percentages** round to ±0.005 pp each, so twelve classes bound the error at
±0.06 pp = 0.0006 as a fraction — a tenth of the tolerance chosen.

**The number itself is well placed, and I checked it against the real file rather than
taking the docstring's word.** The deviations `|total − 1|` cluster at 0.000–0.003 and then
jump to 0.010, with nothing in between:

```
  sorted values in (0.001, 0.05): [0.001 ×7, 0.002 ×5, 0.003, 0.010 ×24, 0.020, 0.024, 0.030, ...]
  count <= 0.006: 2898   > 0.006: 85
```

Any tolerance in (0.003, 0.010) gives the identical 2 898 / 85 split, and 0.006 sits in the
middle of that gap. The docstring's claim that this "excludes the 85 surveys whose
proportions genuinely do not close (they run from 0.30 to 131.61)" is exactly right. Only
the arithmetic offered as the reason is wrong; a better one is the gap.

---

## 9. SUSPECTED, NOT DEMONSTRATED — compound detection tests one separator

**File:** `who_threats_map.py:242`, `muts.astype(str).str.contains("/")`.

I could not break this on the committed snapshot: **0 mutant labels contain `-`, `+`, `,`
or a space without also containing `/`.** The check is sufficient for this file.

What makes me flag it anyway: the source already uses `-` as an *intra*-compound separator,
e.g. `M579T-N599H-N657H/M579T-N657H-K658E` and `M579T-N657H/R597G-T677S`. A snapshot
containing a bare `M579T-N657H` — the same convention without the outer slash — would be
read as a single ungraded codon, the survey would be declared resolved, and
`declare_unobserved_absent` would assert that `M579T` and `N657H` are *absent* from a
survey in which they are the majority genotype. That is the failure mode D-24's second
sub-decision is written to prevent, defeated by a separator.

I label this suspected because it depends on a future download, not on this one.

---

## Sections where I found nothing serious

I checked these and am reporting them as clean rather than inventing concerns.

**`read_efficacy_studies` row loss — nine is the right number.** Exactly nine rows are
dropped, all nine because `TREATMENT_FAILURE_PP` holds the literal text `nan`, and all nine
are the same rows that `_percent_to_fraction` rejects as non-finite. Nothing else drops
anything: `pd.to_numeric(..., errors="coerce")` produces **zero** NaNs on `ID`,
`YEAR_START`, `YEAR_END`, `SAMPLE_SIZE` or `FOLLOW_UP (days)` across all 1 723 rows, so
`dropna(subset=required)` removes only the nine. 1 723 − 9 = 1 714. ✔

**The `or None` fallbacks are ugly but not defective.** `frame.get(col, [])` yields `[]`
for a missing column, the comprehension yields `[]`, and `[] or None` yields `None`, which
pandas broadcasts as a null column — correct for a nullable field. A column present but
entirely unparseable yields a list of `None`s, which is truthy, so it is *not* collapsed to
a scalar. And `pd.to_numeric(None, errors="coerce")` returns `nan` rather than raising, so
the un-guarded `frame.get("LATITUDE")` path degrades to nulls instead of a `TypeError`. I
expected a defect here and did not find one. The idiom is fragile to read, not wrong.

**`groupby(..., dropna=False)` behaves as needed, and it is load-bearing.** Without it,
pandas drops the null `mutation` key and **139 of the 12 664 groups vanish** — every
copy-number row. With it they survive. Verified by running both.

**Pandera does not mangle the null mutation.** `MarkerFrequencySchema` declares
`mutation: Series[str]` with `coerce = True`, which I expected to turn `None` into the
string `"None"` and break the knowledge-base join. It does not: the validated frame keeps
`object` dtype with 139 genuine nulls and **zero** `"None"` strings. The NaN-to-NaN merge
in `assemble._marker_mass` matches correctly — mefloquine for KH 2011 assembles and returns
`local_frequency=0.2045` for the amplified class. There is no duplicate key in the output,
so the `unique` constraint is not being silently skipped on nulls either.

**An unresolved survey's *explicit* zeros do flow through, and that is correct.** 92 mutant
rows report exactly 0.00 %, and 48 of them come from unresolved surveys. These are not the
zeros `declare_unobserved_absent` manufactures; they are the survey writing down that it
looked and found none. Counting their isolates is right, and it does not contradict "their
silence stays silence" — an explicit zero is not silence. This was the leak I looked
hardest for in `declare_unobserved_absent` and it is not there: the `resolved` set is keyed
per `(ID, marker_gene)` and nothing else adds a zero row.

**`therapy_components` is correct on all 26 therapy strings in the file**, including the
en-dash row (`Arterolane–piperaquine–mefloquine` → three components) and
`Artesunate+sulfadoxine-pyrimethamine+primaquine` → four. No therapy name in this download
contains a hyphen that is not a component separator.

**The 18 dropped marker rows are all missing `SAMPLE_SIZE`** — 10 `Pfkelch13` surveys, no
other cause, zero unparseable proportions and zero unparseable years. Dropping a genotype
proportion with no denominator is the right call. Worth noting only that one of them
(survey 104372) reported `R561H` at 1.3 %, a validated allele, and vanishes without trace
in the frequency table; the documentation does not mention these ten surveys.

**No unmapped `MM_TYPE`.** The four mapped types account for all 2 993 surveys
(1 852 + 477 + 454 + 210), and the two marker sheets share no column but `ID`, so the merge
cannot produce `_x`/`_y` suffixes that would silently break `_require_columns`.

**`MARKER_YEAR_MIN = 1990` against data from 1993** leaves 3 years of headroom and is
exercised by `test_a_1993_survey_is_kept_because_the_marker_floor_is_not_the_epidemiology_floor`.
Fine as it stands.

---

## Summary

The reading of both workbooks is careful and mostly right, and the two places I expected to
find defects — the `nan` handling and the `.get`/`or None` construction — are sound. The
serious problems are all in the inference layer built on top of the reading:

1. **A one-line key collision disables absence declaration for both copy-number genes**,
   producing a published frequency 3.96× too high in Vietnam 2019 and refusing mefloquine
   in 304 region-years where it should answer. This is the one to fix first; it is small,
   local, and it falsifies a table row in `WHO_THREATS_MAP.md`.
2. **Duplicate source rows inflate denominators** by up to 1.79× on real data, on the
   column that a safety guard is calibrated against.
3. **The `phi` anchor reproduces, but its justification does not survive checking.** The
   number depends on an allele set no document names and no test pins, and "the mixture has
   one component" is true of 0.09 % of the mass and false of the 2.21 % that the anchor's
   own reporting field hides.

Nothing here suggests the design is wrong. The layered refusal is doing real work — it
caught 1a as an error message rather than as a silent zero, which is the whole point of it.
What the PR is missing is a test that recomputes its own headline numbers from the committed
workbooks, which would have caught findings 1, 2, 3 and 4 at once.

---

# Second pass — 26 December 2026, after `d3bef40`

**Reviewer:** a second independent Opus 5.6 session, briefed to judge `d3bef40`'s three
fixes against the real workbooks and to settle findings 7–9. Under D-26 this session both
reviewed and wrote the fixes. Everything below was reproduced against
`data/who/MTM_MOLECULAR_MARKER_STUDY_20261226.xlsx` and
`MTM_THERAPEUTIC_EFFICACY_STUDY_20261226.xlsx` before being acted on; nothing is taken from
`d3bef40`'s commit message or from this document's earlier half.

## Where the nine findings stand

| # | Status after `d3bef40` | Status now |
|---|---|---|
| 1 — copy-number absence | fixed in `declare_unobserved_absent` | **closed**, but 43 % of it was undone by finding 2's fix; see A below |
| 2 — duplicate rows inflate denominators | denominator fixed | **reopened and closed**: the denominator was right, the numerator was still doubled; see B |
| 3 — the `phi` anchor's justification | guard moved to the wild-type fraction | **reopened and closed**: the new guard had the same blind spot; see C |
| 4 — documentation figures | corrected | **closed**, and corrected again: 63.4 % is now 62.8 % |
| 5 — unfalsifiable assertion | removed | closed |
| 6 — `clip(upper=1.0)` | replaced with a raise | closed; the raise is unreachable on this file, which is correct |
| 7 — multi-year arms | not acted on | **closed**: the largest single correction this round, 0.0195 → 0.0162 |
| 8 — closure tolerance's stated reason | not acted on | **closed**: docstring rewritten, and the gap is now pinned by a test |
| 9 — compound separators | "suspected, not demonstrated" | **confirmed and closed**: `&`, not `-`, and it was live in this download |

## A. The null collision came back one function over

`d3bef40` added `repeated=("mutation", lambda muts: bool(muts.astype(str).duplicated()))`.
`astype(str)` maps `None` to `"None"`, so a survey's `WT` row and its amplification row —
both null by design, because the knowledge base grades an amplification with a null codon —
collide exactly as they did in the key fix 1 had just repaired.

```
survey-genes flagged `repeated`: 498
  because two rows have a null mutation: 455   (of which 400 were otherwise resolved)
  because an allele really is repeated:   43
resolved survey-genes: 2 429, where the rule without the flag gives 2 829
  pfmdr1:          475 resolved -> 305   (170 lost)
  pfplasmepsin2-3: 446 resolved -> 216   (230 lost)
```

Fix 1's headline case still passed — Uganda 2018 does get its zero row — which is why this
was invisible. Repeats are now computed over `muts.dropna()`; resolved survey-genes are
**2 789** and the copy-number genes are back to 475/477 and 446/454.

Worth stating plainly: the `repeated` flag buys nothing even for its intended purpose. All
43 genuinely-repeating surveys already fail closure (their totals run 1.024 to 1.316), and
after B below they close but remain unresolved on the compound rule. It is kept as a correct
guard against a future file, not because it changes anything today.

## B. Summing a repeated allele preserved the figure the survey's own arithmetic refutes

`d3bef40` fixed the denominator (8 493 → 4 757, correct) and kept summing the proportions.
The briefing session doubted that, and the doubt holds — but the reason is better than
"summing is arbitrary". The 43 surveys have one shape, and survey 104581 is it:

```
A675V        7.18      A675V/C469Y  1.10      R622I  0.00
A675V        8.29      C469Y       23.76      WT    67.96     total 108.29%
```

`8.29 = 7.18 + 1.10`. The larger row is the **marginal total** of the smaller and the
compound classes containing the allele. Two independent checks establish it: in 42 of 43 the
larger equals that sum to the published precision, and in **43 of 43** the survey closes to
1.000 once the larger row is removed, where not one of them closed before. Summing publishes
Uganda 2023 `A675V` at **0.2222 where the partition gives 0.0984** — a 2.26× overstatement of
an artemisinin-resistance marker — and 2024 at 0.1625 against 0.0797.

`resolve_marginal_totals` drops the larger row only where dropping it produces that closure,
so the source's own arithmetic is the test. A repeat it cannot explain keeps both rows, keeps
its survey unresolved, and has that allele withheld from the frequency table for that survey.

## C. The new wild-type guard had the old guard's blind spot

`build_wild_type_fractions` pooled only rows whose `genotype_kind == "wild_type"`. 295
survey-genes report no `WT` row, and they are not a random sample — **281 of them close to
100 % across their mutant classes alone**, which is a survey stating that every isolate it
genotyped carried a mutation. All 281 were dropped from both numerator and denominator.

```
Thailand 2017  published wild-type fraction 1.000 on 15 isolates
               actual                       0.294 on 51 isolates (36 carried a pfk13 mutation)
Ghana 2012     0.968 -> 0.572      Vietnam 2020  0.473 -> 0.027
Zimbabwe 2012  1.000 -> 0.500      Thailand 2018 0.167 -> 0.021
41 pfk13 region-years move in all; 35 are mixed (some surveys report WT, some do not)
```

This is the Ethiopia 2022 defect of finding 3, one function later. **It did not move the
published `phi` figures**, and only because the *other* ceiling happened to catch the same
region-years: of the 41, exactly one (Zimbabwe 2012) was admitted as quiet and refused under
the fix, and it has no artemether-lumefantrine or artesunate-amodiaquine arm. Thailand 2017
was excluded by its accepted-allele mass of 0.706. A guard that holds by coincidence with
another guard is the thing finding 3 said not to rely on.

A survey that closes without a `WT` row now contributes a wild-type fraction of **zero** with
its full denominator. A survey that neither reports one nor closes has not said, and its
region-year is excluded rather than pooled around — which costs artemether-lumefantrine one
region-year, Ethiopia 2013, four arms and 395 patients.

## D. Finding 7 is the largest correction of the round

785 of 1 714 arms span more than one calendar year; four span seven; 241 of 627
artemether-lumefantrine arms do. Matching on `year_start` reads a 2015–2020 study as evidence
about 2015.

```
AL, start-year match:                 211 arms  14 920 patients  phi = 0.0196
AL, quiet in every surveyed year:     200 arms  13 973 patients  phi = 0.0162
  the 17 arms dropped: 1 348 patients failing at 0.0574, against the pool's 0.0196
```

An arm that overlaps the year resistance arrived is not an observation of the wild-type
class, and its failure rate says so: 5.74 % against 1.96 %. A year inside the span that
nobody surveyed is not held against the arm; an arm with no surveyed year at all is dropped.

## E. Finding 9 was live, through a separator the first review did not test

The first review flagged `-` and could not break it. The real gap is **`&`**: 39 distinct
labels, 43 rows, 37 surveys, and **all 37 were classified as resolved**. Five of them declared
a validated allele absent while reporting that very allele inside the undetected compound:

```
  1449 / 1498  ID 2015  E461G&C580Y  0.9% of 106 isolates -> C580Y declared ABSENT
   989         VN 2015  R561H&C580Y  0.8% of 120          -> R561H declared ABSENT
  1013         KH 2015  Y493H&C580Y  1.6% of  64          -> Y493H declared ABSENT
  1056         GQ 2012  M476I&V589I  1.5% of  65          -> M476I declared ABSENT
```

Detection now tests the *shape* of a single substitution, `^[A-Z]\d+[A-Z]$`, rather than any
list of separators — which also catches `581D` and `K479`, two truncated labels that name no
codon and were being read as ungraded mutants.

## F. What the briefing session doubted and was wrong about

Two of its four doubts do not hold, and saying so is part of the method:

- **`maximum_mutant_mass` did not inherit finding 3c's looseness.** 3c computed the
  contamination *at* the 2 % ceiling. No pool sits there: the median admitted arm has a
  mutant mass of 0, and the patient-weighted mean is **0.0045**, so the mixture correction
  is at most 0.35 pp rather than 3c's "80 % of the estimate". Tightening the ceiling was
  measured and rejected — artemether-lumefantrine moves 0.10 pp across 2 % to 0 %, a third of
  its own mixture bound. What *was* wrong is the statistic reported: `mutant_mass_max` is a
  maximum over region-years and bounds nothing, so `mutant_mass_mean` was added and is now
  the field the documents quote. (Artesunate-amodiaquine is a separate matter: it moves
  0.50 pp across the ceiling range, more than its 0.39 pp mixture bound, and
  `WHO_THREATS_MAP.md` §5 now says so and gives it as a range.)
- **Artesunate-amodiaquine's `marker_mass_max` of 0.000 was real.** Not a join artefact: the
  40 region-years carried 480 matching frequency rows and 1 380 source mutant rows for the
  validated alleles, every one of them at proportion zero. It reads 0.0007 now only because
  the span rule admits more region-years.

## G. One thing `d3bef40` withdrew that it should not have

The dihydroartemisinin-piperaquine row of §5 was withdrawn as irreproducible. **It
reproduces exactly** — 0.0110 from 89 patients in one arm, Tanzania 2017–2019 — under the
same allele set, follow-up and ceilings as the other two rows. It stays out of the table, but
for the correct reason: one arm of 89 patients is an anecdote, which also shows that
`minimum_patients = 50` is too low to have caught it.

## Still open

- `minimum_patients = 50` admits a single-arm anchor. It did not reach the published table
  only because the row was withdrawn for a different reason. Raising it, or requiring more
  than one arm, is a decision rather than a patch and is not taken here.
- `ISO2` is not consistently ISO 3166-1 in this download (`TA` and `TZ` both appear for
  Tanzania). Noted in `PCR_CORRECTION.md` §7 and not touched here.
- `R56H` appears once in the 2024 Uganda rows and is almost certainly `R561H` mistyped. It is
  ungraded either way, so it joins to nothing and changes no number; it is not corrected here
  because correcting a source typo is a different kind of decision from reading one.
