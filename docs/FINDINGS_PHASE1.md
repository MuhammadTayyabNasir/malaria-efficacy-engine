# Phase 1 — Dataset Reconnaissance

> ## ⚠ Corrections issued 2026-12-12 — read [`FINDINGS_PHASE2.md`](FINDINGS_PHASE2.md) first
>
> Three numbers in this document are **wrong**, and the record is kept rather than
> rewritten so the error is auditable.
>
> 1. **Retention was 52.2%, not 42.7%.** The reconnaissance kernel computed a Murcko
>    scaffold inside the same `try` block as the structure standardisation.
>    `GetScaffoldForMol` raises on a molecule whose ring info was invalidated by salt
>    stripping, so **13,167 of 81,387 rows were discarded as "unparseable" when they
>    were perfectly valid** — and the loss concentrated in charged species and salts,
>    so it was systematic, not random. 7,779 molecules have been recovered.
> 2. **The assay ICC is 0.466, not 0.570.** The figure quoted here is
>    `b²/(b²+w²)` over assay means, which is not an ICC: it ignores group sizes, so
>    singleton assays inflate it. The conclusion is unchanged — still far above the
>    ~0.3 at which assay becomes a serious confounder — but the number was wrong.
> 3. **Every model number below was fitted on the depleted dataset** and is superseded.
>
> What survives unchanged: the silently-ignored ChEMBL filter (Q1), the censored-record
> selection bias (Q1), the replicate-noise ceiling (0.45 log units), and the direction
> and rough size of the random-vs-scaffold leakage gap.

Run: Kaggle CPU kernel `justtayyab/malaria-chembl-recon`, 2026-12-11.
Source: ChEMBL web services, `target_organism = Plasmodium falciparum`.
Reproduce: `kaggle/recon/malaria-chembl-recon.py`. Raw snapshot published as the Kaggle
dataset `justtayyab/chembl-pf-bioactivity` (SHA-256 in its manifest).

No model was selected in this phase. The purpose was to establish, with numbers, what
is achievable and what would be self-deception.

---

## Headline

| Finding | Value | Consequence |
|---|---|---|
| Random-forest ROC-AUC, **scaffold** split | **0.808** | Already clears the project's 0.80 target (NFR-02), on fingerprints alone, with no epidemiology |
| Random-forest ROC-AUC, **random** split | 0.873 | Would have been reported as success; it is leakage |
| **Optimism from random splitting** | **+0.065** | Published random-split numbers are inflated by ~6.5 AUC points on this data |
| Scaffolds spanning folds, random split | **1,341** | Measured, not assumed. The scaffold split has **0** |
| Assay-identity ICC | **0.570** | Assay is a severe confounder. Scaffold splitting alone is not sufficient |
| Pooled replicate SD | 0.45 log units | 42.1% of molecules sit within 1 SD of the activity threshold |

---

## Q1 — What exists

81,387 pChEMBL-valued records; 45,827 unique molecules; 5,497 assays; 44 targets.

| Endpoint | n | | Assay type | n |
|---|---|---|---|---|
| IC50 | 49,761 | | F (functional / whole-cell) | 78,124 |
| EC50 | 17,522 | | B (binding) | 3,263 |
| XC50 | 13,435 | | | |
| Ki / Kd | 669 | | | |

96% phenotypic whole-cell assays — the right readout for antimalarial efficacy.

### ⚠ A filter that is silently ignored

`assay_organism=Plasmodium falciparum` returns **4,969,278 rows of mostly human data**
with HTTP 200 and no warning. `assay_organism` is simply not a filterable field on the
`activity` endpoint. Only `target_organism` binds, yielding 81,387 genuine records.

A pipeline trusting the status code would have trained on the wrong species and
produced a plausible, meaningless model. `assert_filter_applied()` now verifies returned
data against the requested filter on every fetch, and the verified run logged
**100.00% organism match**.

### ⚠ Selection bias: every true inactive was excluded

`relation_counts` is **`{"=": 81387}`** — not one censored record. That is not because
the data is clean; it is because requiring `pchembl_value` to be non-null silently
dropped every `>10 µM, did not work` result, since ChEMBL assigns pChEMBL only to exact
measurements.

Consequence: the surviving set is **65% active at pChEMBL ≥ 6**, which is not a hard
screening problem. A model trained here will be over-optimistic and badly calibrated on
real screening data, where most compounds are inactive.

**Action for phase 2:** pull the censored records as well and label `> X` as inactive.
This is the single largest threat to external validity in the project.

---

## Q2 — Cleaning audit

| Step | Rows removed |
|---|---|
| Censored relation (C3) | 0 *(see selection bias above)* |
| Missing / out-of-range potency (C4) | 0 |
| Unparseable or non-standardisable structure (C1/C2) | 13,167 |
| Outside MW window 100–900 Da (C5) | 976 |
| Contradictory replicates discarded (C6) | 2,018 |
| Replicates merged (C6) | 13,205 |
| **Retained** | **34,728 of 81,387 (42.7%)** |

The 13,167 structure failures are 16% of the input and deserve investigation in phase 2
— that is higher than RDKit's usual failure rate and may indicate salt/mixture records
being lost by `FragmentParent` rather than genuinely malformed input.

### Threshold sensitivity

| pChEMBL cut | Actives | Positive rate | Imbalance |
|---|---|---|---|
| 5.0 | 31,235 | 0.899 | 0.11 |
| 5.5 | 27,086 | 0.780 | 0.28 |
| **6.0** | **21,268** | **0.612** | **0.63** |
| 6.5 | 11,234 | 0.323 | 2.09 |
| 7.0 | 6,386 | 0.184 | 4.44 |

The positive rate swings from 0.90 to 0.18 across a range every one of these papers
calls reasonable. **The threshold is a hyperparameter, not a constant**, and any
reported metric must state which cut produced it.

---

## Q3 — The accuracy ceiling

41.4% of molecules have replicate measurements. Among them:

- median spread **0.30** log units, mean **0.50**, 90th percentile **1.20**
- 13.3% of replicate sets disagree by more than tenfold in potency
- **pooled replicate SD = 0.45 log units**

**42.1% of molecules lie within one replicate-SD of the pChEMBL = 6 cut.** For those,
the binary label is partly a coin flip performed by whichever laboratory reported it.

No model can predict that. Any claim materially above this ceiling is a claim to have
fitted noise, and this number belongs in the report next to every accuracy figure.

---

## Q4 — Scaffold structure

34,728 molecules across **16,844 Bemis-Murcko scaffolds** (2.06 molecules each).

- largest scaffold: 452 molecules, only **1.3%** of the set
- **74.0% of scaffolds are singletons**; Gini 0.46; acyclic 0.7%
- 2,062 scaffolds cover 50% of the data; 9,899 cover 80%

Chemically diverse and not dominated by one congeneric series, so a scaffold split is
both meaningful and achievable. This is why the split costs 0.065 rather than 0.20.

---

## Q5 — Assay heterogeneity (the finding that changes the design)

5,329 assays; 117 with ≥ 50 records; the largest is 12.0% of all records.

- between-assay SD of mean potency: **0.823**
- within-assay SD: **0.715**
- **ICC ≈ 0.570**

**57% of potency variance is explained by which assay a record came from**, against a
~0.3 threshold for "serious confounder". Different laboratories, strains (3D7, K1, FCR3,
Dd2) and readouts put the same compound at materially different potencies.

A model given any signal correlated with assay identity can learn the assay instead of
the chemistry. Scaffold splitting does not prevent this, because one scaffold series is
typically tested within one assay.

**Action for phase 2:** add a grouped-by-assay split alongside the scaffold split and
report both. If performance collapses under the assay split, the headline number is
measuring laboratory provenance, not chemistry.

---

## Q6 — Baselines

| Split | Model | ROC-AUC | PR-AUC | Scaffold overlap |
|---|---|---|---|---|
| random | majority | 0.500 | 0.620 | 1,341 |
| random | logistic | 0.802 | 0.859 | 1,341 |
| random | **random forest** | **0.873** | 0.914 | 1,341 |
| scaffold | majority | 0.500 | 0.600 | **0** |
| scaffold | logistic | 0.728 | 0.798 | **0** |
| scaffold | **random forest** | **0.808** | 0.863 | **0** |

n_train 27,782 / n_test 3,473. Morgan fingerprints (r=2, 2048 bits) only — no
descriptors, no epidemiology, no tuning.

Two things follow:

1. **The 0.80 target is already met honestly.** Everything after this must beat 0.808
   on the scaffold split, and the bar for the Elephant/Goldfish fusion is that number,
   not the inflated 0.873.
2. **Logistic regression loses 0.074 under the scaffold split versus 0.045 for the
   random forest.** The linear model was leaning more heavily on memorised series, which
   is exactly what a scaffold split is designed to expose.

---

## What phase 2 must do

1. Pull censored records and label `> X` as inactive. *(external validity — highest priority)*
2. Add a grouped-by-assay split and report it beside the scaffold split. *(ICC 0.57)*
3. Investigate the 16% structure-standardisation failure rate.
4. Join the WHO epidemiology features and test whether they add anything, by DeLong on
   a shared test set — Model A (chemistry only) against Model B (joined).
5. Only then evaluate the dual-timescale fusion, against 0.808 and with a paired test.

Every number above is reproducible from the committed kernel and the published
snapshot.

---

## Appendix — deviation from the proposal: Python 3.11 minimum

The proposal (Table 4.7) specifies "Python 3.10 or newer". The project now requires
**3.11**, on security grounds.

RDKit pulls in Pillow. The newest Pillow that installs on Python 3.10 is **12.3.0**,
which carries **42 known CVEs**. They are fixed in Pillow **13.0.0**, which declares
`requires-python >= 3.11` and publishes **no cp310 wheels at all**.

Supporting Python 3.10 therefore means shipping 42 unpatched vulnerabilities
permanently, with no upgrade path. For a tool in a health domain that is not an
acceptable trade for one minor version of compatibility, so 3.10 was dropped from both
the metadata and the CI matrix, and `pillow>=13.0.0` is now pinned explicitly as a
security floor.

Found by the blocking runtime-dependency audit, which is exactly the job it exists to
do. Two Python 3.10 portability bugs (`datetime.UTC` and `tomllib`, both 3.11+) had
already been caught by the matrix before this; raising the floor removes that whole
class of problem as well.
