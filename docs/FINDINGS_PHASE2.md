# Phase 2 — Corrections and Censored-Record Recovery

Run: local (laptop CPU), 2026-12-12, against the published snapshot
`justtayyab/chembl-pf-bioactivity` (4 MB parquet, 81,387 records).
Reproduce: `python scripts/analysis/remeasure.py --input chembl_pf_raw.parquet`
and `python scripts/analysis/diagnose_standardisation.py --input chembl_pf_raw.parquet`.
Raw outputs: `artifacts/phase2/remeasured.json`,
`artifacts/phase2/standardisation_diagnosis.json`.

No network and no Kaggle quota were needed for any number on this page. That is the
point of having published the snapshot.

---

## Headline

| Finding | Phase 1 said | Actually | Why it changed |
|---|---|---|---|
| Rows lost to bad structures | **13,167 (16%)** | **107 (0.13%)** | A bug in our own analysis script, not the data |
| Molecules after cleaning | 34,728 | **42,507** | 7,779 valid molecules recovered |
| Assay-identity ICC | 0.570 | **0.466** | Phase 1's estimator was not an ICC |
| % within 1 SD of the activity cut | 42.1% | **46.3%** | Recomputed on the recovered dataset |
| Pooled replicate SD | 0.45 log units | **0.4533** | Unchanged — this one held up |
| Censored records in the dataset | **0** | present, and recoverable | Phase 1's query deleted them all |

Two findings survive phase 1 untouched and remain the most important things we know:
ChEMBL **silently ignores** `assay_organism` on the activity endpoint, and the
`pchembl_value__isnull=false` filter **deletes the entire inactive class**.

---

## 1 — The 16% was our bug, not their data

Phase 1 reported `dropped_unparseable_smiles = 13167` out of 81,387 rows and recorded a
42.7% retention rate. The molecules were valid. The pipeline was wrong.

`rdMolStandardize.FragmentParent` and `Uncharger` mutate a molecule **in place** and
leave RDKit's ring information and implicit valences stale.
`MurckoScaffold.GetScaffoldForMol` requires both and raises a bare `RuntimeError`
("Pre-condition Violation") when they are missing. The reconnaissance kernel computed
the scaffold *inside the same `try` block* as the standardisation:

```python
m = rdMolStandardize.FragmentParent(m)
m = rdMolStandardize.Uncharger().uncharge(m)
...
scaf = Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(m))   # <-- raises here
except Exception:
    return None                                                 # <-- molecule discarded
```

So every scaffold failure threw away a perfectly good measurement and counted it as an
unparseable structure. Nothing raised, nothing warned, and the retention rate simply
read 42.7%.

**Reproduced exactly.** Running the kernel's own function over the 45,762 distinct
structures in the snapshot:

| Variant | Failures (distinct structures) | Rows lost |
|---|---|---|
| Kernel's function, as written | **8,525** of 45,762 | **13,167** — matches the reported figure exactly |
| Same function, scaffold line removed | 1 | 107 |
| Hardened `murcko_scaffold_for_mol` | 0 | 107 |

Re-parsing through canonical SMILES rebuilds what the in-place edits invalidated, and
repaired **100%** of the sampled failures (529/529).

### Why this was not a harmless loss

The failures are not spread evenly. They concentrate in **charged species and salts** —
the first failing structure in the pull is a quaternary ammonium tosylate,
`C[n+]1ccc2c([nH]c3ccccc32)c1-c1ccccc1.Cc1ccc(S(=O)(=O)[O-])cc1`. The surviving
dataset was therefore systematically depleted of them, which makes every phase-1 model
number a measurement on a biased subsample. They are superseded, not adjusted.

### Where the rest of the "loss" actually goes

With the bug fixed, the retention rate is 52.2% — but that figure conflates two
completely different things, and should not be read as data loss:

| Rule | Rows |
|---|---|
| Input measurements | 81,387 |
| C1/C2 unparseable structures | **107** (0.13%) |
| C5 outside the 100–900 Da window | 1,007 |
| C6 replicate groups merged | 14,692 groups |
| C6 conflicting replicates discarded | 2,351 |
| **Output: unique molecules** | **42,507** |

The honest statement is: *81,387 measurements collapse to 42,507 unique molecules,
losing 0.13% to unreadable structures.* Most of the reduction is deduplication doing
its job, not attrition.

---

## 2 — A latent crash in our own fetch path

`RawBioactivitySchema` capped SMILES at `SMILES_MAX_LEN = 1000`. Real ChEMBL holds a
handful of glycoconjugates up to **1,038 characters** — 2 rows out of 81,281 — so
`fetch_bioactivity` would have raised and taken down **100% of the pull over a 0.002%
edge case**.

Phase 1 never hit this because the kernel issued its own HTTP requests and skipped the
contract, so the library's own ingestion path had never once been run against the full
dataset. It was found by doing exactly that.

Fixed by separating the two limits: ingestion uses `RAW_SMILES_MAX_LEN = 4000` and
lands the source faithfully; the curated clean table and user-facing `PredictionRequest`
keep the 1,000-character bound. Those structures are far above `MW_MAX` and are dropped
by rule C5 **with a counter attached**. That is the difference between a validation
error and a documented cleaning decision.

---

## 3 — Censored records: the inactive class, restored

### The mechanism

ChEMBL computes `pchembl_value` only for exact measurements. A screen reporting
`IC50 > 10 µM` has no point estimate, so the field is null, so
`pchembl_value__isnull=false` removed it. Those records are overwhelmingly the
**inactives**. Phase 1 saw `standard_relation` as 100% `=` and a 63.7% active rate and
concluded the data was active-heavy; in fact the query had deleted the misses.

### The arithmetic, and the trap in it

pChEMBL is `−log₁₀(C)`, so **larger means more potent**, and the inequality flips as it
crosses the logarithm:

```
IC50 > c   ⟺   pChEMBL < −log₁₀(c)
```

A `>` relation therefore bounds potency from **above** and can only ever prove
*inactivity*; a `<` relation can only ever prove *activity*. Getting this backwards
would relabel every inactive as active and **nothing downstream would complain** — the
dataset would stay exactly as broken as before, while every metric improved. The
direction is derived in one place (`dse/ingest/censoring.py`) and pinned from four
independent angles: worked numeric examples, exhaustive sweeps over the relation
vocabulary, boundary analysis at the threshold, and property tests asserting an upper
bound can *never* yield an active label.

### Only decisive bounds become labels

A bound is used only when the whole admissible interval falls on one side of the cut.
At a threshold of 6.0:

| Record | Implies | Verdict |
|---|---|---|
| `IC50 > 10 µM` | pChEMBL < 5.0 | **inactive** — usable |
| `IC50 < 10 nM` | pChEMBL > 8.0 | **active** — usable |
| `IC50 > 1 nM` | pChEMBL < 9.0 | **indeterminate** — straddles the cut, counted not guessed |
| `IC50 > 10 µg/mL` | needs a molecular weight | **unconvertible** — counted |

Strictness is honoured: `>` gives a strict inequality and `>=` does not, so they differ
exactly at the boundary — which is where 46% of this dataset sits.

### Live confirmation

A 300-record probe against ChEMBL with the filter removed:

| | |
|---|---|
| Records | 300 |
| `standard_relation` = `>` | **18** (6%) — invisible to phase 1 |
| Carrying a `pchembl_value` | 253 / 300 |
| Decisively inactive bounds | **9** |
| Unconvertible units (`ug.mL-1`, `ug well-1`) | 9 |

So roughly half of the censored records are immediately usable, and the other half are
limited by mass-concentration units. The full re-acquisition is running as Kaggle kernel
`justtayyab/malaria-chembl-censored-recovery`.

### Contract consequence

`pchembl_value` is now **nullable**. A compound known only through a bound has a label
and no point potency, and writing the bound into that column would be precisely the fake
precision the cleaning stage exists to prevent. Two dataframe-level checks keep the
widening honest — exactly one of value/bound per row, and `is_censored` in step with
`label_source` — and `measured_only()` is the supported way to ask for a numeric target.

---

## 4 — The assay ICC was overestimated (but the problem is real)

Phase 1 quoted an ICC of 0.570, computed as `b²/(b²+w²)` where `b` is the standard
deviation of per-assay means and `w` the mean of within-assay standard deviations.

**That ratio is not an ICC.** It ignores group sizes entirely, so a thousand singleton
assays inflate the between-group term exactly as much as a thousand well-replicated
ones. The proper one-way random-effects estimator for unbalanced groups is:

```
ICC(1) = (MSB − MSW) / (MSB + (n₀ − 1)·MSW),    n₀ = (N − Σnᵢ²/N) / (k − 1)
```

| Quantity | Value |
|---|---|
| MS between assays | 83.918 |
| MS within assays | 0.385 |
| Effective group size n₀ | 248.8 |
| **ICC(1)** | **0.466** |
| Phase-1 approximation | 0.568 |
| Assays with ≥50 records / total | 132 / 5,497 |
| Observations | 38,431 |

**The conclusion is unchanged and the correction does not weaken it.** At 0.466, nearly
half the variance in potency is explained by *which assay a record came from* rather
than by the compound — against a conventional threshold of ~0.3 for a serious
confounder. A scaffold split does nothing about this, so a grouped split is required.

---

## 5 — Scaffold structure, recomputed

| | Phase 1 | Corrected |
|---|---|---|
| Molecules | 34,728 | **42,507** |
| Scaffolds | 16,844 | **20,290** |
| Singleton scaffolds | 74.0% | **73.4%** |
| Gini concentration | 0.46 | **0.467** |
| Largest scaffold's share | — | 1.31% |
| Scaffold computation failures | *(8,525, uncounted)* | **0** |

The scaffold landscape is structurally unchanged: heavily singleton-dominated, no
dominant core. That conclusion was robust to the bug; the counts were not.

---

## 6 — The accuracy ceiling still binds

| | |
|---|---|
| Molecules with replicate measurements | 17,402 |
| Pooled replicate SD | **0.4533 log units** |
| Share within 1 SD of the pChEMBL = 6 cut | **46.3%** |

Nearly half of all molecules have a binary label that is partly a coin flip. This is the
irreducible noise floor and it bounds what any model can achieve. **It belongs next to
every accuracy claim in the final report.** The figure rose from 42.1% only because the
recovered molecules are included.

### The threshold is a hyperparameter, not a constant

| pChEMBL cut | Positive rate |
|---|---|
| 5.0 | 0.913 |
| 5.5 | 0.805 |
| **6.0** | **0.637** |
| 6.5 | 0.316 |
| 7.0 | 0.176 |
| 7.5 | 0.097 |

A 0.5-unit move around the cut swings the positive rate by over 30 points. Any reported
accuracy must state the threshold, and ideally report sensitivity to it.

---

## 7 — Four evaluation protocols

Phase 1 compared a random split against a scaffold split. That is necessary and not
sufficient, because a scaffold split still lets the **same assay** appear on both sides
of the boundary, and with an ICC of 0.466 that is a shortcut worth real AUC.

`dse/splits/grouped.py` adds grouping. "Group by assay" is not well defined — a compound
is screened in several assays and an assay holds many compounds, so assays-as-groups
overlap and cannot each be assigned to a fold. The atomic unit is the **connected
component of the compound–assay bipartite graph**, found with union-find: if compound A
appears in assays 1 and 2 and compound B appears in assay 2, then A and B must share a
fold or assay 2 straddles the boundary.

| Protocol | Controls for | Strictness |
|---|---|---|
| `random` | nothing | measures interpolation inside congeneric series |
| `scaffold` | chemical core | MoleculeNet convention |
| `assay_group` | laboratory provenance | new in phase 2 |
| `scaffold_assay_group` | both, simultaneously | strictest; closest to deployment |

Transitive closure can produce one giant component, in which case **no respecting
partition exists**. `InfeasibleGroupingError` reports the component size rather than
quietly falling back to a split that leaks, and `largest_group_fraction` is always
reported so the constraint is visible even when satisfied. An infeasible grouping is a
finding about how connected the data is, not a bug to work around.

### Measured split geometry (42,507 molecules)

| Protocol | Groups | Largest group | Group overlap |
|---|---|---|---|
| `scaffold` | 20,656 scaffolds | 1.3% | **0** |
| `assay_group` | 2,412 components | **30.1%** | **0** |
| `scaffold_assay_group` | 1,102 components | **73.1%** | **0** |

Two things follow, and both matter more than any AUC.

**Assay grouping is feasible but tight.** One component already holds 30% of the data,
so an 80/10/10 partition exists but the test fold is built from the remaining tail.

**Combined scaffold+assay grouping is effectively infeasible.** A single component holds
**73.1%** of all molecules: the compound-assay-scaffold graph is so connected that no
meaningful held-out set survives. It is admitted only because 73.1% still fits inside
the 80% train fold, which means the test fold is composed entirely of small leftover
components and is not a representative sample. **A number computed under this protocol
should not be quoted as a headline.** The connectivity itself is the result: public
antimalarial screening data cannot be partitioned to control for chemistry and
provenance at once.

> Baselines under these protocols are **not yet measured**. The run crashed after the
> first model on a scikit-learn API change (`LogisticRegression` no longer accepts
> `n_jobs`), which is fixed; the fits have not been re-run. No model number in this
> document is current, and the phase-1 figures remain superseded rather than replaced.

### A statistical caution

DeLong's test compares two models on **one** test set. It is therefore valid for
model-versus-model comparisons *within* a protocol and **invalid across protocols**,
which have different test sets. Cross-protocol differences are reported as differences
of independently bootstrapped estimates, each with its own interval. Running a paired
test across two different test sets would be meaningless, however tempting the symmetry.

---

## What phase 3 must do

1. **Finish the censored re-acquisition** and re-measure the class balance on the full
   pull. The positive rate is expected to fall substantially below 0.637; if it does
   not, that is itself a finding and needs explaining.
2. **Convert mass-concentration bounds** using the molecular weight we already compute
   during standardisation. `ug.mL-1` is convertible given MW and would recover roughly
   half the currently-unconvertible censored records. `ug well-1` is not, because it
   needs a well volume.
3. **Report every headline number under all four protocols**, with the strictest as the
   headline rather than the most flattering.
4. **Then, and only then**, test whether WHO epidemiology adds anything, via DeLong on a
   shared test set: chemistry-only versus chemistry-plus-epidemiology.
5. **Only after that**, evaluate the dual-timescale fusion architecture against the
   corrected scaffold-split baseline with a paired test.
6. **Cover `dse/ingest/chembl.py`** with a mocked-transport suite. It sits at 21%
   coverage and contains the organism-filter guard — the one piece of this project whose
   silent failure would be invisible. It should not be the least-tested module.

---

## Appendix — what this phase says about method

Three of the four defects found here were **silent**. None raised an exception, none
produced a warning, and every one of them made the numbers look *better* rather than
worse:

| Defect | How it presented | How it was caught |
|---|---|---|
| Censored records deleted | a clean 100% `=` relation column | asking why there were no inequalities at all |
| 13,167 rows discarded | a plausible 42.7% retention rate | refusing to accept a 16% loss without attribution |
| ICC overestimated | a number above the 0.3 threshold either way | recomputing with the textbook estimator |
| Ingestion contract too tight | *(would have been a loud crash)* | running the library against real data |

A pipeline that cannot say *why* each row left is a bias generator, and a counter named
`dropped_unparseable_smiles` that actually means "the scaffold call raised" is worse
than no counter at all. Every drop in the cleaning stage is now attributed to a named
rule, and the test suite asserts the counters account for every input row.
