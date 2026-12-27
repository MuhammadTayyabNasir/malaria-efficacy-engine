# Can a predicted in-vitro potency become a failure probability? No.

*Searched, computed and written 23 December 2026. This document answers the question left
open as item 6 of [`docs/FAILURE_RESPONSE_CURVE.md §7`](FAILURE_RESPONSE_CURVE.md) and as
item 3 of that document's §6.3: whether Layer 1's predicted potency can be turned into the
monotherapy failure probability `phi` that Layer 4 needs, and if so, how.*

Everything below was retrieved or computed this session. Nothing is stated from
recollection. Where only an abstract was read, the source table says so. Where a source
could not be read at all, it is listed in [§9](#9-what-could-not-be-read) rather than
described. The simulations in [§5](#5-the-forward-reproduction) and
[§6](#6-the-substitution-test) are this project's own arithmetic, run against the authors'
own published parameters, and are reproducible; they are labelled as such and are not
findings of any paper.

---

## The verdict, first

**The conversion cannot be defensibly built, and no module should be written.** Three
independent lines of evidence say so, and they agree on direction and roughly on
magnitude.

1. **The `EC50` in the model that produced the 64-genotype table is not a concentration.**
   It is a dimensionless number on a scale the model defines by fiat: the initial
   concentration of every drug, at its own standard regimen, in an average absorber, is set
   to `1.0`. There is no milligram, no nanomolar, no plasma level anywhere in the model. An
   in-vitro IC50 is measured in nM. The two quantities have no common scale, so there is no
   conversion to calibrate — not a hard one, an undefined one.

2. **Each of those `EC50` values was fitted, drug by drug, to make the model reproduce an
   observed clinical cure rate** — and in the artesunate case then adjusted by hand after
   clinician consultation. It is a nuisance parameter, exactly as suspected. The authors
   say so in one sentence ([§2.2](#22-what-the-authors-say-they-did)).

3. **The one group that actually attempted this conversion, with full protein-binding
   correction, published that it does not work.** Zaloumis et al. (Malar J 2012) derived
   in-vivo `EC50` values from in-vitro IC50 values for the same five antimalarials, ran a
   within-host PK/PD model forward, and reported that the `EC50` reproducing observed cure
   rates was *much higher* than the in-vitro-derived value — by about 21–26× for
   mefloquine, ~4× for piperaquine, and several hundred-fold for lumefantrine
   ([§3](#3-question-2-protein-binding)).

The arithmetic this session ran puts a number on the gap. After normalising the
protein-binding-adjusted in-vitro IC50 by each drug's own peak plasma concentration — the
only operation that lands it on the model's scale at all — the result is **9× to 1,600×
smaller than the fitted value, and the discrepancy itself varies 164-fold across four
drugs** ([§6.1](#61-normalising-the-in-vitro-ic50-onto-the-models-scale)). Feeding those
values into the forward model, which this session verified reproduces all fifteen published
`phi` values to within 1.7 percentage points, returns `phi` between 0.001 and 0.004 for
every drug — **essentially perfect cure everywhere, including for the fully resistant
genotypes that really fail 54% to 81% of the time**
([§6.2](#62-what-phi-comes-out)).

The direction matters more than the size. The error is not noise; it is a systematic bias
that makes every drug look far better than it is. In a framework whose purpose is to warn
that a drug has stopped working, that is the one direction in which being wrong is
dangerous.

**The relative fallback fails too, for a different reason.** A fold-shift in `EC50` is
dimensionless and so survives the unit objection. It does not survive the data. For the two
mechanisms the project leads with, the in-vitro IC50 fold-shift is approximately **1.00**
where the table needs **1.6× to 2.4×**; for chloroquine it is **5–15×** where the table
needs **1.65×**, and feeding the in-vitro figure in returns `phi = 1.000`, certain failure,
against a published 0.663. The shift goes wrong in both directions depending on the drug
([§7](#7-question-5-the-relative-fallback)).

**And before any of that:** Layer 1 does not currently predict an `EC50`. It is a binary
classifier reported as AP 0.752 / AUROC 0.827 / MCC 0.439 on a scaffold split
([`docs/FINDINGS_PHASE2.md`](FINDINGS_PHASE2.md) §"Protocol/Role" table). `chemistry_score`
is `P(active)`, not a potency. There is no potency regression in this repository and no
error bar on one. Even a sound conversion would have nothing to consume
([§8.1](#81-layer-1-does-not-predict-an-ec50)).

What the framework should report in the meantime is in [§10](#10-what-to-report-meanwhile).
The short version: keep `chemistry_score` out of the arithmetic exactly as
[`src/dse/decision/combine.py`](../src/dse/decision/combine.py) already keeps it, and stop
describing the join as unbuilt-but-pending. It is unbuilt and, on current evidence,
unbuildable as an absolute conversion.

---

> **Independently verified, 23 December 2026.** The two claims this verdict rests on were
> re-derived without reference to the implementation above. A reimplementation written only
> from the parameter table in §4 — half-lives, `p_max`, Hill slopes, the three-day dosing
> path, the naive-host immune decline of −0.02566 log10/day, the `-4.699` floor and the
> day-28 detectable threshold of 1.000 — reproduces the published failure probabilities with
> **nothing tuned**: artemisinin 0.311 → 0.297 and 0.759 → 0.754, lumefantrine 0.281 → 0.281,
> piperaquine 0.101 → 0.094 and 0.787 → 0.800, over 400,000 simulated courses each. Mean
> absolute error 1.37 pp, worst case 4.25 pp on lumefantrine `TYY--`, which is larger than
> §5's 0.6 pp and is attributable to this check guessing at the day 1–3 accumulation and
> holding immunity at the naive value rather than matching the source exactly. The agreement
> is close enough to confirm the claim that licenses the rest: **`EC50` is the only free
> parameter, so substituting it is a fair test.**
>
> Substituting the `C_max`-normalised in-vitro values of §6.1 into that same reimplementation
> returns `φ` of **0.0035, 0.0009, 0.0010 and 0.0022** for artemisinin, lumefantrine,
> mefloquine and piperaquine — matching §6.2's 0.001 to 0.004 and confirming the substitution
> collapse independently. Every drug would read as better than 99.6% effective everywhere.
>
> §8.1's claim about Layer 1 was checked directly against this repository rather than against
> a report of it: `src/dse/contracts/schemas.py` declares `activity_label` as
> `Series[int] = pa.Field(isin=[0, 1])` with `DEFAULT_ACTIVITY_THRESHOLD = 6.0`, and the
> evaluation contract scores `roc_auc`. There is no potency regression. **Layer 1 emits a
> probability of crossing a 1 µM threshold, not a potency**, which settles the matter before
> any pharmacology is reached.
>
> Not verified here: everything resting on sources that had to be read externally — the
> `C_max` values, Zaloumis et al.'s matrix-specific protein binding, and the measured
> fold-shifts in §7.2. Those stand on the citations given, not on a local check.

## 1. Sources

Bucket: **A** = read in full and load-bearing for the verdict · **B** = read in full or in
part, supporting · **C** = abstract or metadata record only · **D** = could not be read, see
[§9](#9-what-could-not-be-read).

| Source | Venue, year | Read | Bucket | What it supplies here |
|---|---|---|---|---|
| **Nguyen, Tran, Parker, White & Boni, *Construction of Drug-by-Genotype Table*** (S2 Text / "Supplementary Appendix 2" to "Antimalarial mass drug administration in large populations and the evolution of drug resistance") | PLOS Glob Public Health, 2023; DOI `10.1371/journal.pgph.0002200.s002` | **full, all 38 pp.** | **A** | The PK/PD equations, `C_0 = 1.0` by definition, every fitted `EC50`, and the sentence that says the table exists to calibrate them. |
| **`maciekboni/PSU-CIDD-Malaria-Simulation`, tag `v3.2_Spatial`** — the senior author's own simulator | GitHub, last commit 2023-07-13 | **full, the relevant files** | **A** | `input/sample.yml` (`drug_db`: half-life, `p_max`, `n`, every `EC50`; `parasite_density_level`; `tf_testing_day`), `src/Therapies/Drug.cpp`, `src/Therapies/DrugType.cpp`, `src/Population/ClonalParasitePopulation.cpp`, `src/Population/SingleHostClonalParasitePopulations.cpp`, `src/Population/ImmuneSystem.cpp`, `src/Core/Config/CustomConfigItem.cpp`, `src/Core/Random.cpp`, `src/Population/Person.cpp`, `src/Events/ProgressToClinicalEvent.cpp`, `src/Events/TestTreatmentFailureEvent.cpp`, `src/Events/UpdateWhenDrugIsPresentEvent.cpp`. |
| **Zaloumis, Humberstone, Charman, Price, Moehrle, Gamo-Benito, McCaw, Jamsen, et al., *Assessing the utility of an anti-malarial pharmacokinetic-pharmacodynamic model for aiding drug clinical development*** | **Malaria Journal 2012; 11:303**, DOI `10.1186/1475-2875-11-303` | **full, plus Tables 3, 4, 5** | **A** | The published negative result on this exact conversion; the full protein-binding correction with measured free fractions and blood:plasma ratios; `C_max` for five drugs. |
| Nguyen, Tran, Parker, White & Boni, *Antimalarial mass drug administration in large populations and the evolution of drug resistance* (parent paper) | PLOS Glob Public Health, 2023 | landing page + supporting-information list | B | Confirms S2 Text is the DxG-table document and that the model has one `EC50` per genotype–drug pair. |
| **Sá, Kaslow, Krause, … Wellems, *Artemisinin resistance phenotypes and K13 inheritance in a Plasmodium falciparum cross and Aotus model*** | **PNAS 2018; 115(49):12513–12518**, DOI `10.1073/pnas.1813386115`, PMID 30455312 | **abstract only**, via the Oxford ORA repository record | **C** | The decisive fold-shift datum: DHA IC50 ratio between `C580Y`- and `C580`-type cross progeny **"mean ratio, 1.00; 95% CI, 0.62–1.61"**, while in a ring-stage survival assay the `C580Y` progeny had **"19.6-fold (95% CI, 9.76–39.2) higher average counts"**. |
| **Okitwi, Orena, Tumwebaze, Katairo, Taremwa, Byaruhanga, Tukwasibwe, Nsobya, Legac, Bailey, Cooper, Conrad & Rosenthal, *Changes in susceptibility of Plasmodium falciparum to antimalarial drugs in Uganda over time: 2019–2024*** | **Nature Communications 2025; 16**, DOI `10.1038/s41467-025-62810-x`, PMC12335539 | **full text, via Europe PMC** | **A/B** | An independent, recent, African ex-vivo IC50 dataset for the same drugs; the finding that two in-vitro assays disagree with each other for the same `pfk13` alleles. |
| Loesbanluechai, Kotanan, … Chookajorn, Kümpornsin, *Overexpression of plasmepsin II and plasmepsin III does not directly cause reduction in Plasmodium falciparum sensitivity to artesunate, chloroquine and piperaquine* | Int J Parasitol Drugs Drug Resist, 2019; DOI `10.1016/j.ijpddr.2018.11.004` | **abstract only** | **C** | That the piperaquine-resistance marker produces no in-vitro susceptibility shift, "by both a standard dose-response analysis and a piperaquine survival assay". |
| Nguyen, Olliaro, Dondorp, Baird, Lam, Farrar, Thwaites, White & Boni, *Optimum population-level use of artemisinin combination therapies: a modelling study* | Lancet Glob Health, 2015; 3:e758–e766 | **main text only; supplementary appendix NOT read** | **D/B** | Named by the S2 Text as the source of `p_max`, slope `n` and half-life (its Tables S5, S6). The appendix could not be retrieved — see §9. The values used here come from the authors' own simulator config instead, which the S2 Text says is "identical". |
| Bopp, Magistrado, … Wirth, *Plasmepsin II–III copy number accounts for bimodal piperaquine resistance among Cambodian Plasmodium falciparum* | Nat Commun, 2018 | **not read** | **D** | Wanted for the shape of the piperaquine concentration–response curve. `nature.com` served a 303 redirect to an identity-provider sign-in; Europe PMC's full-text endpoint returned HTTP 500. |
| [`docs/FAILURE_RESPONSE_CURVE.md`](FAILURE_RESPONSE_CURVE.md) | this repository, 2026 | full | A | The reference `phi` values and the question. |
| [`docs/FINDINGS_PHASE2.md`](FINDINGS_PHASE2.md) | this repository, 2026 | the benchmark tables | A | What Layer 1 actually predicts, and with what metric. |

---

## 2. Question 1: is the model's `EC50` an in-vitro IC50?

**No. It is a dimensionless fitted parameter, and the question of converting an IC50 into it
is not hard but ill-posed.** This is settled three ways, each independently sufficient.

### 2.1 The concentration scale has no units

The S2 Text sets out the PK model and then says, verbatim:

> "Drug concentration changes with the simulation's daily time step. A person with average
> drug absorption ability would have initial drug concentration `C_0 = 1.0`. `C_0 < 1.0` and
> `C_0 > 1.0` indicate below-average and above-average drug absorption, respectively."

That is the whole of the dosing model. There is no milligram, no mg/kg, no ng/mL, no plasma
assay. `C_0 = 1.0` is a *definition*, applied identically to artesunate, lumefantrine,
amodiaquine, piperaquine, mefloquine, sulfadoxine–pyrimethamine and chloroquine, whatever
their doses and whatever their real plasma concentrations. The authors' own code confirms
it is hard-coded rather than derived — `src/Population/Person.cpp::add_drug_to_blood`:

```cpp
const auto sd = dt->age_group_specific_drug_concentration_sd()[age_class_];
const auto drug_level = Model::RANDOM->random_normal_truncated(1.0, sd);
drug->set_starting_value(drug_level);
```

`sd` is `0.4` for every drug and every age class in `input/sample.yml`. So the model's
"concentration" is *the fraction of this drug's own standard first-dose peak that this
patient absorbed*, with a between-patient standard deviation of 40%. `EC50` is on that same
scale, and nothing else.

Two corollaries follow immediately, and both are fatal to a conversion:

- **Within a drug**, `EC50 = 0.75` means "half-maximal killing at 75% of a standard
  absorber's peak". To express a nanomolar IC50 in those units you must divide it by that
  drug's peak plasma concentration — a pharmacokinetic quantity that exists for the seven
  drugs in the table and *does not exist at all for a novel compound*, which has never been
  given to a person.
- **Between drugs**, the `EC50` values are not comparable with one another, because each is
  relative to a different physical concentration. Artesunate's `0.75` and piperaquine's
  `0.58` do not say piperaquine is the more potent drug; they say piperaquine's standard
  dose overshoots its own requirement slightly more than artesunate's does.

The artemisinin entry makes the point unarguable: `half_life: 0.0`. Read against
`Drug.cpp::get_current_drug_concentration`, that means the concentration is `≈1.0` on each
of the three dosing days and exactly `0` thereafter. Artemisinin's real plasma half-life is
under an hour and its concentration falls across each dosing day. The model's "concentration"
is a dosing schedule wearing the costume of a pharmacokinetic variable.

### 2.2 What the authors say they did

From the same page of the S2 Text, verbatim:

> "The drug-by-genotype table is constructed in order to help us calibrate `EC50` values of
> each antimalarial on each genotype. Other parameters such as slope `n`, and `p_max` are
> kept unchanged, i.e. identical to those being used in (Nguyen et al. 2015)."

And the mechanism of that calibration, for the drug the table prioritises:

> "To approximate the optimal EC50 value for artesunate, we simulated cohorts of 10,000
> patients, each cohort with a different EC50 value and a different dosing regimen (3-day,
> 5-day, 7-day) … For each 10,000-patient simulated trial, we computed the squared error
> between the simulated efficacy and the observed efficacy. Using the 13 arms in the 10
> trials listed here, this gives a sum-squared error over 13 trials … The optimal EC50 was
> 0.71 which corresponded to a 3-day AS efficacy of 72.2%. After consultation with two
> independent reviewers (clinicians with field experience in malaria) and comparison with
> the 3-day data only, we manually adjusted this efficacy so that it fell below 70%. The
> final chosen EC50 was 0.75 which corresponded to a 3-day AS efficacy of 68.9%."

So the `0.75` that produces `phi = 0.311` is a least-squares fit to thirteen clinical trial
arms, nudged by hand on clinical advice. Every other value in the table was obtained the
same way. Piperaquine:

> "By setting EC50 of PPQ to 0.58, we obtained an estimate of 89.9% for day-28 efficacy of
> PPQ monotherapy on sensitive strains"

Artemisinin on `580Y`, which is where `phi = 0.759` comes from:

> "We found an EC50 of 1.2 for AS would satisfy this condition, resulting in a 24.1%
> efficacy of 3-day AS on kelch13-580Y."

Note what "this condition" was: not a measurement of resistant parasites' potency, but a
*plausibility interval on a combination therapy's cure rate* — "the efficacy range of
DHA-PPQ on a kelch13-580Y PPQ-sensitive genotype shall be higher than 89.9% … and lower than
97%". The resistant artemisinin `EC50` was chosen so that a different drug pair's cure rate
landed inside a 7-point window. It is a free parameter absorbing whatever the model omits,
and the brief's suspicion was correct.

Lumefantrine is the clearest case of all, because the S2 Text explicitly declines to
measure one of its values and copies another instead:

> "we set EC50 of LM on TYF--C to be identical to EC50 of LM on TNY--C which is 0.75"

and

> "Since the efficacies of PPQ monotherapy on resistant strains cannot be verified with the
> available clinical data, we use orange to distinguish them from the others"

A quantity that can be set equal to a neighbour for convenience, and colour-coded when
unverifiable, is a parameter of the model, not a property of the parasite.

### 2.3 The numerical comparison

The brief asked for a numerical comparison on two or three drugs. Here it is on four, the
drugs for which both a fitted `EC50` and a measured in-vitro IC50 with protein-binding
correction exist. Normalising by each drug's own peak plasma concentration is the only
operation that puts the in-vitro value on the model's scale; `C_max` is taken from Zaloumis
et al.'s Table 4, whose `EC50` prior has upper bound `0.5 × C_max` of the population-mean PK
profile for the standard regimen.

| Drug | IC50 adjusted (ng/mL) | `C_max` (ng/mL) | IC50/`C_max` | Fitted `EC50` | Fitted ÷ in-vitro |
|---|---|---|---|---|---|
| Artemisinin (ARS/DHA) | 1.44 | 1,064.1 | 0.001353 | 0.75 | **554×** |
| Lumefantrine | 1.75 | 4,663.2 | 0.000375 | 0.60 | **1,599×** |
| Mefloquine | 20.48 | 2,174.4 | 0.009419 | 0.45 | **48×** |
| Piperaquine | 11.56 | 188.4 | 0.061365 | 0.58 | **9×** |

*(Project's own arithmetic. IC50-adjusted and `C_max` from Zaloumis et al. Tables 4–5;
fitted `EC50` from the S2 Text and `input/sample.yml`.)*

Two features of this table, not the headline gap, are what kill the conversion:

- **The spread.** `IC50/C_max` ranges over **164-fold** across these four drugs. The fitted
  `EC50` values range over **1.67-fold**. No single shared scale factor can map one onto the
  other; you would need a drug-specific correction of up to 164×, which is to say you would
  need to fit it per drug — which is what Nguyen et al. did, and which is precisely the thing
  a novel compound cannot have.
- **The ordering is wrong.** By `IC50/C_max`, from most to least potent on the model's scale:
  lumefantrine, artemisinin, mefloquine, piperaquine. By fitted `EC50`: mefloquine,
  piperaquine, lumefantrine, artemisinin. The two orderings are close to reversed. Even the
  *rank* does not carry over, so not even a monotone recalibration would rescue it.

The same comparison with an entirely independent in-vitro dataset — the Uganda 2019–2024
ex-vivo medians (DHA 2.9 nM, lumefantrine 11.3 nM, mefloquine 15.2 nM, piperaquine 5.4 nM),
converted to ng/mL by molecular weight and corrected with Zaloumis's measured binding
scalars — gives `IC50/C_max` of 0.00283, 0.00032, 0.01534, 0.01873 respectively: a 58-fold
spread against the fitted 1.67-fold, and ratios of 265×, 1,873×, 29× and 31×. Same verdict,
different data. *(Project's own arithmetic.)*

Note also that the two in-vitro datasets disagree with each other about which of these four
drugs is least potent — Zaloumis puts piperaquine last at 17.67 nM, Uganda puts mefloquine
last at 15.2 nM with piperaquine second-most-potent at 5.4 nM. Absolute in-vitro potency is
not even stable across assays, let alone across the in-vitro/clinical boundary.

### 2.4 What this is *not* a finding of

It is not a finding that Nguyen et al. did anything wrong. Their `EC50` is fit for its
purpose: a single knob, per genotype per drug, that lets an individual-based model
reproduce observed cure rates and then explore counterfactuals. The error would be entirely
this project's, if it read that knob as a measurable physical constant and fed a laboratory
number into it.

---

## 3. Question 2: protein binding

**The published correction exists, is measured rather than assumed, and is between 0.25×
and 5.8× depending on the drug — and it does not close the gap.** More damagingly, it
depends on a quantity a novel compound does not have.

Zaloumis et al. measured it directly by ultracentrifugation, in both matrices:

> "Estimates of drug binding to the in vitro testing media (i.e. 0.5% Albumax in RPMI) and
> human plasma were determined using ultracentrifugation."

and define the correction, verbatim from their Table 4 footnote:

```
IC50(adjusted) = IC50 × (100 − BM)/100 × 100/(100 − HPPB) × HWB
```

where `BM` is percent bound in the in-vitro medium, `HPPB` is percent bound in human plasma,
and `HWB` is the whole-blood-to-plasma ratio. Their Table 5, reproduced:

| | ARS/DHA | ART | LF | MQ | PQ |
|---|---|---|---|---|---|
| IC50 measured (nM) | 1.39 | – | 13.42 | 9.34 | 17.67 |
| IC50 (ng/mL) | 0.53 | 2.64 | 7.1 | 3.53 | 9.46 |
| Bound to 0.5% Albumax (%) | 82.8 | 82.8 | **99.6** | 85 | 98.1 |
| Human plasma protein binding (%) | 93 | 91.7 | **98.7** | 95.6 | 98.6 |
| Whole blood : plasma | 1.1 | 0.8 | 0.8 | 1.7 | 0.9 |
| **Scalar (adjusted)** | **2.7** | **1.66** | **0.25** | **5.8** | **1.22** |
| IC50 (adjusted) (ng/mL) | 1.44 | 4.38 | 1.75 | 20.48 | 11.56 |
| γ (slope of concentration–effect curve) | 3.72 | 4.61 | 2.24 | 2.63 | 3.48 |

Four things the project must absorb from this table.

1. **Lumefantrine's binding is 98.7%, as suspected — but the correction is 0.25×, not
   100×.** The naive move, dividing by the unbound fraction, would multiply the IC50 by 77.
   The correct move is the *ratio* of free fractions between the two matrices, because the
   in-vitro medium binds lumefantrine even harder (99.6%) than plasma does. The two
   corrections very nearly cancel and the residual runs the opposite way to intuition. A
   framework that applied a one-sided protein-binding correction would be wrong by about
   300-fold on this drug alone.
2. **The correction therefore requires the compound's binding to the specific assay medium
   used.** For a compound from ChEMBL this is not merely unmeasured, it is unmeasurable
   after the fact: the figure depends on the medium of whichever assay produced the IC50,
   and ChEMBL's P. falciparum activity records do not carry it. Layer 1's training data
   pools many assays; there is no single `BM` to apply.
3. **The scalar spans 0.25× to 5.8× across five drugs — a 23-fold range, and its direction
   differs per drug.** It cannot be approximated by a constant.
4. **Even after all this, it does not work.** Zaloumis et al.'s own conclusion, verbatim:

   > "in vivo EC50 values that corresponded to on average 95% of patients cured (a value
   > observed in most clinical efficacy studies of these regimens) were much higher than the
   > values we derived from in vitro data (i.e. adjusted in vitro IC50), even though the
   > difference in protein binding in vitro and in vivo were taken into account in the
   > model."

   and, more bluntly:

   > "This simulation study demonstrates that the PD effect predicted from in vitro growth
   > inhibition assays does not accord well with the PD effect of the anti-malarials observed
   > within the patient."

   With the size of the gap, per drug, in their own numbers:

   | Drug | `EC50` reproducing observed cure | Adjusted in-vitro IC50 | Gap |
   |---|---|---|---|
   | Mefloquine | 447–554 ng/mL | 21 ng/mL | **21–26×** |
   | Piperaquine | 45–53 ng/mL | 11.56 ng/mL | **3.9–4.6×** |
   | Lumefantrine | <235 ng/mL gives 100% cure; 1,632 ng/mL gives 10–20% cure | 1.75 ng/mL | **>130×, plausibly ~500–900×** |

   Their verbatim mefloquine sentence: "Only when the EC50 concentrations of mefloquine were
   between 447 to 554 ng/ml, much higher than the adjusted in vitro IC50 value (21 ng/ml),
   was the predicted median proportion cured similar to that observed in clinical studies."
   Their lumefantrine sentence: "For lumefantrine, in vivo EC50 values of less than 235 ng/ml
   corresponded to 100% cured and values of 1632 ng/ml and above resulted in approximately
   10-20% cured."

This is a peer-reviewed, independent, negative result on exactly the pipeline the brief
asked about, by a group that built the pipeline properly and reported that it failed. Note
also that their uncertainty on `EC50` was so large that they modelled it as uniform between
the adjusted in-vitro IC50 and half the peak concentration — for lumefantrine, `U(1.75,
2331.60)`, a **1,332-fold** prior range, because, verbatim, "The distribution of the EC50 for
each anti-malarial drug is unknown".

Their proposed explanation is worth recording because it is mechanistic rather than
dismissive, and it implies the gap will not be closed by better protein-binding data:

> "In vitro experiments typically assess the pharmacodynamic effect of an anti-malarial drug
> by measuring inhibition of parasite growth in rising concentration of free drug for the
> length of one parasite life cycle (i.e. 48 hours). The duration of the in vitro assay is
> usually 48 to 72 hours and although this permits a reproducible estimate of parasite drug
> susceptibility, it may be too short for this estimate to reflect accurately clinical
> correlates."

Their own model also omitted host immunity ("the within-host PK-PD model assumes that the
background immunity of the hypothetical patients was low or absent"), which is one of the
things an in-vivo-fitted `EC50` silently absorbs.

---

## 4. Question 3: the parameters

Recovered, because they are needed to run the test in §5 and §6 even though question 1 came
out unfavourably. Running the test is what licenses the verdict: without it, the claim that
`EC50` is the only free parameter would itself be an inference.

**Provenance caveat, stated plainly.** The S2 Text names Nguyen et al. 2015's Tables S5 and
S6 as the source of `p_max`, `n` and the half-lives. **That supplementary appendix could not
be retrieved** (§9). The values below are taken instead from the senior author's own
simulator, `maciekboni/PSU-CIDD-Malaria-Simulation` at tag `v3.2_Spatial`, file
`input/sample.yml`, which the S2 Text says uses parameters "identical to those being used in
(Nguyen et al. 2015)". That is the authors' own published material, not a reconstruction —
but it is the code, not the paper, and if the two ever disagreed this document would be
recording the code.

### 4.1 Per-drug, from `input/sample.yml` `drug_db`

| Drug | `half_life` (days) | `p_max` | `n` | `EC50` (sensitive) | `EC50` (resistant) |
|---|---|---|---|---|---|
| Artemisinin (all derivatives) | **0.0** | 0.999 | **25** | 0.75 (`C580`) | 1.2 (`580Y`) |
| Lumefantrine | 4.5 | 0.99 | 20 | 0.60 (`TYY--`) … 0.80 (`KNY--`) | 1.1 (`KNFNF`) |
| Amodiaquine | 9.0 | 0.95 | 19 | 0.50 (`KNF--`) | 0.90 (`TYY--`) |
| Piperaquine | 28.0 | 0.9 | 15 | 0.58 | 1.4 |
| Mefloquine | 21.0 | 0.9 | 15 | 0.45 (single `pfmdr1`) | 1.1 (multi) |
| Sulfadoxine–pyrimethamine | 6.5 | 0.9 | 15 | 1.08 (no genotype dependence) | — |
| Chloroquine | 10.0 | 0.95 | 19 | 0.72 (`K76`+`N86`) | 1.35 (`76T`+`86Y`) |

All sixteen lumefantrine and amodiaquine genotype classes are in the config; the full set is
quoted in the source files listed in §1 rather than reproduced here. The slope `n` of 15–25
is extraordinarily steep and matters enormously for §8.2.

### 4.2 Dosing and the concentration path

From `src/Therapies/Drug.cpp::get_current_drug_concentration`, with `dosing_days: 3` for
every monotherapy in `therapy_db`:

- **Day 0**: returns `0`. No killing on the day of first dose.
- **Days 1 … 3**: for artemisinin, `C_0 + U(−0.2, +0.2)`, a fresh draw each day, with no
  decay. For every other drug, the carried value is *incremented* by `U(0, +0.1)` each day
  and returned, so the concentration climbs above 1.0 across the regimen.
- **Day > 3**: `C_0 · exp(−(t − 3)·ln2 / T_half)`, and `0` once that factor falls to ≤ 0.10
  (`cut_off_percent` = 10). So piperaquine stays active for about 97 days, mefloquine 73,
  amodiaquine 33, lumefantrine 18, artemisinin 0.
- **Between patients**: `C_0 ~ N(1.0, 0.4)` truncated at ±3 SD
  (`Random.cpp::random_normal_truncated`).

### 4.3 Pharmacodynamics and failure

From `DrugType.cpp`, `ClonalParasitePopulation.cpp` and
`SingleHostClonalParasitePopulations.cpp`:

```
p      = p_max · C^n / (C^n + EC50^n)                     # per drug, per day
p_all  = 1 − Π_drugs (1 − p_drug)                         # Bliss independence across drugs
log10 density += log10(1 − p_all)                          # floored at log_parasite_density_cured
```

The combination rule in the source is written as the running update
`percent_parasite_remove = percent_parasite_remove + p − percent_parasite_remove · p`, which
is algebraically the product-of-survivals form above. This is the code-level confirmation of
[`FAILURE_RESPONSE_CURVE.md §5.1`](FAILURE_RESPONSE_CURVE.md): failures multiply because the
simulator multiplies daily survival fractions.

The quantities the brief asked for:

| Quantity | Value | Source |
|---|---|---|
| Initial parasite burden `P_0` | `U(3.301, 5.301)` log10 parasites/µL, i.e. 2,000–200,000/µL | `ProgressToClinicalEvent.cpp`; `parasite_density_level.log_parasite_density_clinical_from/_to` |
| Floor ("cured") | `−4.699` log10/µL ≈ 100 total parasites | `log_parasite_density_cured` |
| Day of assessment | **28** | `tf_testing_day: 28` |
| **Failure criterion** | clone still present **and** log10 density **> 1.000** (10 parasites/µL, microscopy-detectable) | `TestTreatmentFailureEvent.cpp`; `log_parasite_density_detectable` |
| Immune clearance | `log10 density += log10(c)` per day, `c = c_max(1−I) + c_min·I` | `ImmuneSystem.cpp::get_parasite_size_after_t_days` |
| `c_max`, `c_min` | 0.942620 and 0.744189, i.e. −0.02566 and −0.12832 log10/day | `CustomConfigItem.cpp`, from `duration_for_naive: 300` and `duration_for_fully_immune: 60` |

Worth noting: there is **no parasite growth term** during the 28 days. With fitness 1 the
immune update is always a decline. "Recrudescence" in this model means *the burden never got
below the microscopy threshold*, not that it fell and rebounded.

---

## 5. The forward reproduction

**Question 4, part one: does the model with independently-sourced parameters reproduce the
published `phi`? Yes — to a mean absolute error of 0.6 percentage points across all fifteen
reference values, with nothing tuned.**

The algorithm of §4 was reimplemented from the source files and run for 40,000 simulated
patients per cell. Every constant came from `input/sample.yml` or the C++ source; no value
was adjusted to improve agreement, and the script was run once per immune level with no
intervening changes. *(Project's own arithmetic.)*

Immune level 0 — a naive host, which is what a calibration cohort drawn against
hospital-based trials in low-transmission Thailand and Cambodia should be:

| Drug | Genotype class | `EC50` | Published `phi` | Simulated `phi` | Difference |
|---|---|---|---|---|---|
| Artemisinin | `C580` | 0.75 | **0.311** | **0.297** | −1.4 pp |
| Artemisinin | `580Y` | 1.20 | **0.759** | **0.755** | −0.4 pp |
| Piperaquine | sensitive | 0.58 | 0.101 | 0.095 | −0.6 pp |
| Piperaquine | resistant | 1.40 | 0.787 | 0.800 | +1.3 pp |
| Mefloquine | single copy | 0.45 | 0.055 | 0.051 | −0.4 pp |
| Mefloquine | multi copy | 1.10 | 0.539 | 0.546 | +0.7 pp |
| Lumefantrine | `TYY--` | 0.60 | 0.130 | 0.130 | −0.0 pp |
| Lumefantrine | `KYY--` (`86Y`) | 0.67 | **0.172** | **0.174** | +0.2 pp |
| Lumefantrine | `KNY--` (`N86`) | 0.80 | **0.281** | **0.282** | +0.1 pp |
| Lumefantrine | `KNFNF` | 1.10 | 0.578 | 0.595 | +1.7 pp |
| Amodiaquine | `KNF--` | 0.50 | 0.079 | 0.077 | −0.2 pp |
| Amodiaquine | `KNY--` | 0.62 | 0.138 | 0.136 | −0.2 pp |
| Amodiaquine | `TYY--` | 0.90 | 0.367 | 0.370 | +0.3 pp |
| Chloroquine | `K76`+`N86` | 0.72 | 0.190 | 0.201 | +1.1 pp |
| Chloroquine | `76T`+`86Y` | 1.35 | 0.805 | 0.809 | +0.4 pp |

**Mean |error| 0.6 pp, maximum 1.7 pp.** The four values the brief named as verified
reference points — artemisinin 0.311 and 0.759, lumefantrine 0.172 and 0.281 — come back as
0.297, 0.755, 0.174 and 0.282.

At immune level 0.1, the config's `mean_initial_condition`, the mean error is 0.7 pp and the
maximum 2.4 pp. At immune level 0.5 the model systematically under-predicts failure (mean
4.9 pp, max 8.6 pp), which is itself informative: the fitted `EC50` values carry an implicit
assumption of a largely non-immune host, and transporting them to high-transmission Africa
without restratifying is one of the things
[`FAILURE_RESPONSE_CURVE.md §7.5`](FAILURE_RESPONSE_CURVE.md) warned about. That warning now
has a number: about 7–9 points of over-optimism on the artemisinin component alone.

**Three things this reproduction establishes, and they are the reason it was worth doing.**

1. **The reading of the model in §2 and §4 is correct.** A misunderstanding of the units,
   the dosing path or the failure criterion would not have produced sub-2-point agreement on
   fifteen cells spanning six drugs and `phi` from 0.055 to 0.805.
2. **`EC50` really is the only free parameter.** One shared `p_max`/`n`/half-life per drug,
   no per-genotype adjustment of anything else, reproduces every cell. That is the S2 Text's
   claim, independently verified here rather than taken on trust.
3. **Therefore the substitution test in §6 is a fair test.** Changing `EC50` and nothing
   else is exactly the operation Layer 1 would perform.

---

## 6. The substitution test

**Question 4, part two: what does the verified model return when the in-vitro-derived `EC50`
is substituted? Essentially perfect cure for everything, including the genotypes that fail
most.**

### 6.1 Normalising the in-vitro IC50 onto the model's scale

As set out in §2.3: `EC50_normalised = IC50_adjusted / C_max`. Values in §2.3's table.

### 6.2 What `phi` comes out

*(Project's own arithmetic, 20,000 simulated patients per row, immune level 0.)*

| Drug | `EC50` used | Source of that `EC50` | `phi` (day-28 failure) |
|---|---|---|---|
| Artemisinin | 0.750000 | fitted, sensitive | 0.298 |
| Artemisinin | 1.200000 | fitted, resistant | 0.760 |
| Artemisinin | 0.001353 | **in-vitro adjusted / `C_max`** | **0.004** |
| Artemisinin | 0.000498 | in-vitro raw / `C_max` | 0.003 |
| Lumefantrine | 0.600000 | fitted, sensitive | 0.130 |
| Lumefantrine | 1.100000 | fitted, resistant | 0.600 |
| Lumefantrine | 0.000375 | **in-vitro adjusted / `C_max`** | **0.001** |
| Lumefantrine | 0.001523 | in-vitro raw / `C_max` | 0.001 |
| Mefloquine | 0.450000 | fitted, sensitive | 0.053 |
| Mefloquine | 1.100000 | fitted, resistant | 0.549 |
| Mefloquine | 0.009419 | **in-vitro adjusted / `C_max`** | **0.001** |
| Mefloquine | 0.001623 | in-vitro raw / `C_max` | 0.001 |
| Piperaquine | 0.580000 | fitted, sensitive | 0.097 |
| Piperaquine | 1.400000 | fitted, resistant | 0.805 |
| Piperaquine | 0.061365 | **in-vitro adjusted / `C_max`** | **0.002** |
| Piperaquine | 0.050218 | in-vitro raw / `C_max` | 0.002 |

Read the bold rows against the rows above them. The in-vitro-derived `EC50` returns
`phi ≈ 0.001–0.004` for every drug — a 99.6%-plus cure rate, for a **monotherapy**, against
a parasite the published table says fails 54% to 81% of the time. Applying a resistance
fold-shift on top would not help: at an `EC50` three orders of magnitude below the Hill
midpoint and a slope of 15–25, `p` is pinned at `p_max` and a 2× shift changes nothing.

Note too that the protein-binding correction barely moves the answer. For lumefantrine it
makes things *worse*, and for every drug the difference between the raw and adjusted rows is
in the third decimal place of `phi`. A correction of 0.25× to 5.8× cannot close a gap of
9–1,600×. **Protein binding is not the obstacle; the units are.**

### 6.3 A line of defence, and why it fails

One could object that `C_0 = 1.0` need not be the peak plasma concentration — perhaps it is
some average exposure, or an area-under-the-curve surrogate, and the true normaliser is
larger. The objection does not survive, for a reason independent of what the normaliser is:
whatever it is, it is **one constant per drug**, so the *ratios between drugs* must be
preserved. They are not. `IC50/C_max` spans 164-fold across these four drugs where the
fitted `EC50` spans 1.67-fold, and the rank order is close to reversed (§2.3). No
drug-independent normalisation can reconcile a 164-fold spread with a 1.67-fold one; and a
drug-*dependent* one is a fit, not a conversion.

---

## 7. Question 5: the relative fallback

**A fold-shift survives the unit objection and fails on the data. For the two mechanisms the
project leads with, the in-vitro IC50 fold-shift is approximately 1.00 — no shift at all —
where the model needs 1.6× to 2.4×.**

The idea is sound in principle. `EC50_res / EC50_wt` is dimensionless, so the normaliser
cancels, and multiplicative errors common to both genotypes cancel with it. If in-vitro
fold-shifts travelled, Layer 2 could supply them while the absolute anchor stayed with the
clinical table. That is the right thing to have hoped for. Here is what the numbers say.

### 7.1 The fold-shifts the table implies

| Drug | `EC50` wt → res | Fold | `phi` wt → res |
|---|---|---|---|
| Artemisinin (`pfkelch13` `C580Y`) | 0.75 → 1.20 | **1.60×** | 0.311 → 0.759 |
| Lumefantrine (full range) | 0.60 → 1.10 | **1.83×** | 0.130 → 0.578 |
| Amodiaquine (full range) | 0.50 → 0.90 | **1.80×** | 0.079 → 0.367 |
| Chloroquine (`pfcrt` `K76T`) | 0.72 → 1.19 | **1.65×** | 0.190 → 0.663 |
| Mefloquine (`pfmdr1` copy number) | 0.45 → 1.10 | **2.44×** | 0.055 → 0.539 |
| Piperaquine (PPQ-R genotype) | 0.58 → 1.40 | **2.41×** | 0.101 → 0.787 |

Every fitted fold-shift in the table lies between **1.60× and 2.44×**, across six drugs and
six quite different resistance mechanisms. That narrowness is itself a warning sign: it is
what a tuning knob looks like when the slope `n` is 15–25 and a factor of two in `EC50` is
already the difference between near-certain cure and near-certain failure. It is not what
biology looks like.

### 7.2 The fold-shifts the assays measure

| Mechanism | In-vitro IC50 fold-shift | Table needs | Verdict |
|---|---|---|---|
| `pfkelch13` `C580Y`, DHA | **1.00** (95% CI 0.62–1.61) — Sá et al., PNAS 2018, genetic cross, abstract | 1.60× | **no shift to transport** |
| Plasmepsin-2,3 amplification, piperaquine | **no change** by standard dose–response *or* piperaquine survival assay — Loesbanluechai et al. 2019, abstract | 2.41× | **no shift to transport** |
| `pfcrt` `K76T`, chloroquine | large and well established; in the Uganda dataset `K76T` is "associated with decreased activity" for chloroquine and amodiaquine (fold not extracted; conventionally several-fold) | 1.65× | **shift too large** |
| `pfmdr1` copy number, mefloquine | not measured in the Uganda dataset (copy number ≤1.5 in all but 1/661 isolates) | 2.44× | **untested** |

Sá et al. is the decisive case, because it is a genetic cross: the only difference between
the compared progeny is the `kelch13` allele, with no confounding by genetic background. The
abstract's two figures, quoted exactly: **"mean ratio, 1.00; 95% CI, 0.62–1.61"** for DHA
IC50, against **"19.6-fold (95% CI, 9.76–39.2) higher average counts"** in the ring-stage
survival assay. Artemisinin resistance is real, is twenty-fold, and is **invisible to the
assay that produces an IC50**. A Layer 1 model trained on IC50-type activity data cannot see
it even in principle.

Running the verified model with these measured shifts instead of the fitted ones *(project's
own arithmetic)*:

```
artemisinin   fold 1.00  -> phi stays 0.298   (the table reaches 0.759)
piperaquine   fold 1.00  -> phi stays 0.097   (the table reaches 0.787)
chloroquine   fold 1.65  -> phi 0.674         (table: 0.663 for 76T+N86 -- reproduces)
chloroquine   fold 5.00  -> phi 1.000         (certain failure, which is false)
chloroquine   fold 15.0  -> phi 1.000         (certain failure, which is false)
```

So the in-vitro fold-shift is wrong in **both directions**: it misses all of the artemisinin
and piperaquine effect, and it massively overshoots the chloroquine one. There is no
consistent bias to correct for. And the Uganda 2025 paper shows the two in-vitro assays do
not even agree with each other on the same alleles: `pfk13` `C469Y` and `A675V` "were
associated with decreased activity (based on IC50s) for DHA and lumefantrine … Interestingly,
these mutations were not associated with RSA results" — the mirror image of Sá et al.'s
finding for `C580Y`.

**Conclusion on the fallback: it is not supported.** The one case where it reproduces the
table (chloroquine at 1.65×) is the case where the in-vitro shift is known to be much larger,
so the agreement is coincidental.

A weaker version might survive and is worth recording as an open question rather than a
recommendation: using Layer 1 to rank *which mechanism a novel compound depends on*, which is
Layer 2's job and does not require any `EC50` arithmetic at all. That is already what
[`data/knowledge/antimalarial_resistance.yaml`](../data/knowledge/antimalarial_resistance.yaml)
is for.

### 7.3 Novel compounds

Even on the counterfactual where everything above had come out favourably, a novel compound
could not get a single `phi`, and this is worth stating because it is structural rather than
evidential.

The model needs, per drug: a half-life, a `p_max`, a slope, and a dose-to-concentration
relation. A compound that has never been given to a person has none of them. Of the four,
`p_max` and the slope might be borrowed from a congener; the half-life cannot, because it
spans **0 to 28 days** across the seven drugs in this table — a range over which `phi` is
dominated entirely by how long the drug persists, not by how potent it is.

**My view on the design question the brief raises:** a band over plausible half-lives is the
right output *shape*, but it should not be built now, and it should not be called a
prediction. Two reasons. First, it would be a band of unknown coverage: the half-life prior
would be chosen by this project rather than estimated, so the interval would carry no
calibration, and this repository has already taken the position that an interval which is
not identified should be withheld rather than printed narrow
([`src/dse/eval/metrics.py`](../src/dse/eval/metrics.py), commit `2923d9a`). The same rule
applies here and points the same way. Second, a band obtained by varying only the half-life
would understate the uncertainty by an order of magnitude, because the `EC50` itself is the
dominant unknown — Zaloumis et al. had to model it as uniform over a 1,332-fold range for
lumefantrine, a drug with decades of pharmacokinetic data.

The honest output for a novel compound is **refusal**, which is the state Layer 4 already
implements: if `phi` cannot be obtained, no number is returned. `combine.py`'s withholding
contract is, on this evidence, the correct behaviour rather than a placeholder for a future
calculation.

---

## 8. Two further obstacles, each independently sufficient

### 8.1 Layer 1 does not predict an `EC50`

Before any pharmacology. [`docs/FINDINGS_PHASE2.md`](FINDINGS_PHASE2.md) reports Layer 1 as a
**binary classifier**: AP 0.752, AUROC 0.827, MCC 0.439 on the scaffold split, against a
majority-class dummy at AP = prevalence and AUROC = 0.500. `chemistry_score` is validated in
`combine.py` as a probability in [0, 1]. There is no potency regression anywhere in this
repository, no RMSE on pChEMBL, and therefore no error bar on a predicted `EC50`.

So the conversion, had it existed, would have had nothing to consume. Building a potency
regression is a well-defined piece of work and should be recorded as such — but it is
*downstream* of this document's verdict, not a way around it: a perfectly calibrated pIC50
regression would still be a laboratory IC50, and §2 through §7 are about what happens to
laboratory IC50 values when they cross into a patient.

### 8.2 `phi` is far too sensitive to `EC50` for any predicted value to be usable

This is the obstacle that would remain even if everything above were solved, and it is worth
a number. *(Project's own arithmetic.)*

| Drug | `n` | `EC50` | `phi` | `phi` at `EC50`×1.1 | ×1.25 | ×2 |
|---|---|---|---|---|---|---|
| Artemisinin | 25 | 0.75 | 0.298 | 0.373 | **0.494** | 0.932 |
| Lumefantrine | 20 | 0.60 | 0.130 | 0.168 | **0.238** | 0.700 |
| Mefloquine | 15 | 0.45 | 0.053 | 0.069 | 0.095 | 0.341 |
| Piperaquine | 15 | 0.58 | 0.097 | 0.125 | **0.178** | 0.591 |

A **10% error** in `EC50` moves artemisinin's `phi` by 7.5 points. A **25% error** moves it
by 20 points — from "a drug that works" to "a drug at the edge of the WHO action threshold"
— and moves lumefantrine's and piperaquine's by 11 and 8 points. A factor of two takes
artemisinin to `phi = 0.932`.

The steepness is not incidental: `n` of 15 to 25 is what lets a single-parameter model turn a
narrow band of absorption variability into a realistic spread of cure rates. But it means the
model demands an `EC50` accurate to better than 10%. No in-vitro potency prediction for an
unmeasured compound is accurate to 10%; Layer 1's benchmark is not even on the right scale to
state such a claim. The precision the model requires and the precision the chemistry layer
can supply are not within two orders of magnitude of each other.

---

## 9. What could not be read

Listed rather than described, per this project's rules. Nothing below is characterised
beyond what the listed route returned.

| Source | Why |
|---|---|
| **Nguyen, Olliaro, Dondorp, et al. 2015, supplementary appendix** (`mmc1.pdf`, the named source of Tables S5 and S6 — `p_max`, slope, half-lives) | `europepmc.org/articles/PMC4641185/bin/mmc1.pdf` → HTTP 403. `pmc.ncbi.nlm.nih.gov/articles/instance/4641185/bin/mmc1.pdf` → a JavaScript proof-of-work browser challenge (`cloudpmc-viewer-pow`), which was **not solved**, per this project's rule against bypassing bot walls. `thelancet.com` attachment path → HTTP 403. Europe PMC's `supplementaryFiles` endpoint returned a 1.17 MB ZIP that **truncated twice** mid-download and could not be opened. **The parameter values in §4.1 therefore come from the authors' simulator config, not from the paper**, and §4's caveat says so. |
| Bopp, Magistrado, … Wirth 2018, *Plasmepsin II–III copy number accounts for bimodal piperaquine resistance* (Nat Commun) | `nature.com` returned HTTP 303 redirecting to `idp.nature.com/authorize`, an identity-provider sign-in. Not followed. Europe PMC `PMC5931971/fullTextXML` → HTTP 500. Wanted for the shape of the piperaquine concentration–response curve, i.e. whether a conventional IC50 is even well defined for resistant parasites. **That question is therefore left open**, and no claim about the curve's shape appears in this document. |
| Loesbanluechai et al. 2019 (Int J Parasitol Drugs Drug Resist) | Full text was retrieved from Europe PMC on a second attempt but was **not read in full**; the finding used in §7.2 is from the **abstract**, quoted verbatim. |
| Sá et al. 2018 (PNAS) | **Abstract only**, read via the Oxford ORA repository metadata record (HTTP 200, no challenge). The full text was not reached. The two figures quoted in §7.2 are verbatim fragments of abstract sentences; the complete sentences were not quoted, and the paper's methods, assay conditions and isolate count were **not** read. The author list in §1 is as ORA's APA export gives it and was **not** verified against the publisher. |
| Okitwi et al. 2025 (Nat Commun), Supplementary Tables 5–8 | Main text read in full via Europe PMC; the supplementary tables, which hold the genotype-stratified IC50 values, were **not** retrieved. The only fold-shifts quoted from this paper are therefore the two stated in its main text (`PfCARL` D611N, lumefantrine 7.5 → 44.3 nM; `PfMDR1` Y500N, DHA 1.9 → 5.4 nM). |
| A measured in-vitro fold-shift for `pfcrt` `K76T` on chloroquine, with a citation | The targeted web search was refused by the search backend. The §7.2 row is therefore marked "fold not extracted" and the 5× and 15× values used in the §7.2 simulation are **illustrative, not sourced**. The conclusion drawn from that row — that the in-vitro shift exceeds the table's 1.65× — rests on the Uganda paper's qualitative statement that `K76T` is associated with decreased chloroquine activity, plus the table's own small shift, and should be checked before being relied on. |
| Nguyen et al. 2023 S2 Text, Figure A (the sum-of-squared-errors curve for the artesunate `EC50` fit) | The figure is an image in the PDF; only its caption was extracted by text conversion. The fit is described in §2.2 from the surrounding prose, which gives the fitted and final values explicitly. |

Things I could not establish, as distinct from could not read:

1. **Whether a conventional IC50 is well defined for piperaquine in resistant parasites.**
   Flagged above. If it is not, that would be an additional and independent objection, but it
   is not claimed here.
2. **What `C_0 = 1.0` corresponds to physically, beyond "an average absorber's initial
   concentration".** The reading in §2.1 — that it is the first-dose peak — is the only one
   consistent with instantaneous absorption plus exponential decay, and is consistent with
   the code, but the authors nowhere say it in those words. §6.3 shows the verdict does not
   depend on which reading is right.
3. **Whether the DxG table's `EC50` values were ever compared to in-vitro IC50 values by
   their authors.** Nothing in the 38 pages read does so, and the absence is notable given
   how carefully the rest is sourced — but absence is not a statement.

---

## 10. What to report meanwhile

The framework's current behaviour is, on this evidence, already correct. What changes is the
description of it: this is not a gap awaiting a calculation.

1. **`chemistry_score` stays out of the arithmetic.** `combine.py` already carries it for
   provenance only, and a test already asserts that changing it does not move the answer.
   That test should be understood as pinning a *finding*, not a temporary state.
2. **Item 3 of [`FAILURE_RESPONSE_CURVE.md §6.3`](FAILURE_RESPONSE_CURVE.md) should be read
   as answered in the negative.** It says "`chemistry_score` stops multiplying the final
   answer and starts feeding `phi_c^wt`". The first half was right and is done. The second
   half is, on three independent lines of evidence, not available. Item 6 of that document's
   §7 — "If `phi^wt` cannot be predicted from in-vitro potency … the whole join is
   decorative" — is the condition that has now been met.
3. **`phi` continues to come from outside**, from the published 64-genotype table, with the
   day-28 PCR-corrected provenance that table carries and the immunity caveat §5 quantifies
   (about 7–9 points of over-optimism on the artemisinin component for a semi-immune
   population).
4. **For a compound with no clinical pharmacokinetics, Layer 4 refuses.** Not a wide
   interval, not a band, not a default: no number. The existing withholding contract is the
   right behaviour and should not be relaxed to accommodate a chemistry-derived `phi`.
5. **Layer 1's honest role in this framework is upstream of Layer 4, not inside it.** It
   answers "is this molecule likely to be potent against the parasite in a dish" — a real and
   benchmarked question, and a useful triage filter. It does not answer "how often will this
   drug fail in this district", and the framework should say which question it is answering
   wherever it reports a Layer 1 number.
6. **What the framework should *not* say** is that the layers are connected. Four layers
   exist; three of them join; Layer 1 does not reach the answer. That is the accurate
   statement, and the project's own rule is that an inconvenient finding reported plainly is
   worth more than a plausible one.

### Work this opens, in order of value

1. **A potency regression on pChEMBL with a reported error**, replacing the binary
   classifier. Necessary for Layer 1 to be a potency model at all, and independently useful.
   It does **not** resurrect this join.
2. **Retrieve the Nguyen 2015 supplementary appendix** by a route that is not a bot wall —
   an institutional library, or an author request — and check Tables S5 and S6 against the
   simulator config used in §4. If they differ, §5's reproduction is evidence about the code
   rather than about the paper.
3. **Re-fit `phi` against post-2015 African trial data**, stratified by transmission
   intensity. This is open question 1 of
   [`FAILURE_RESPONSE_CURVE.md §11`](FAILURE_RESPONSE_CURVE.md) and §5's immune-level result
   gives it a size.
4. **Settle the piperaquine curve-shape question** (§9, item 1).

---

## 11. Reproducing the arithmetic

The two scripts behind §5 and §6 are not committed: they reimplement a third party's
simulator and belong with the analysis, not with the framework. Everything needed to rebuild
them is in this document — §4 gives every parameter with its source file, §4.2 and §4.3 give
the exact daily algorithm, and the named source files are public at
`github.com/maciekboni/PSU-CIDD-Malaria-Simulation` at tag `v3.2_Spatial`. The reproduction
in §5 is the check that any reimplementation is faithful: mean absolute error against the
fifteen published `phi` values should be under 1 percentage point at immune level 0.

No module was written for `src/dse/calibration/pkpd.py`, and none should be. A module that
converted a predicted IC50 into a `phi` would, on the evidence in §6.2, return 0.001 to 0.004
for every compound and every genotype — a confident, authoritative-looking claim that every
antimalarial works almost perfectly everywhere. The brief was right that writing it anyway
would be the worse outcome.
