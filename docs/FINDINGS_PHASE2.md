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

> **Withdrawn, 22 December 2026.** These component counts and group sizes were computed
> on a single *modal* assay identifier per compound, not on the full assay footprint, so
> they describe a grouping that does not hold assays out. The fix is recorded in
> `AUDIT_FINDINGS.md`; the real geometry is unmeasured, and is **provably** fewer and
> larger components than the figures below — modal components are a refinement of
> footprint components, so the largest group can only grow. Do not quote this table.
>
> Note also that `artifacts/phase3/baselines.json` reports a *different* geometry
> (48,932 molecules; 2,470 components at 26.1%; 1,084 at 75.1%) because it is a different
> and larger pull. Neither table is the corrected one.
>
> The "Reproduce" instructions in this document regenerate these numbers via
> `scripts/analysis/remeasure.py`. That script read the modal column until 22 December
> 2026; re-running it before that fix reproduced the withdrawn figures silently.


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

---

# Phase 2b — the censored re-acquisition, and the bias it uncovered

The full re-acquisition finished: Kaggle kernel
`justtayyab/malaria-chembl-censored-recovery`, 6,363 assays, 3,163 s of download,
**410,250 records** against the 81,387 phase 1 saw.

## The prediction, and what actually happened

Phase 2 predicted the positive rate would "fall substantially below 0.637" once
censored records were recovered, and said that if it did not, that would itself be a
finding needing explanation. **It did not.** The prediction was only partly right, and
the gap is the most useful thing this phase produced.

| | Phase 1 | Censored recovery | What was predicted |
|---|---|---|---|
| Molecules | 42,507 | 47,909 | — |
| Positive rate at 6.0 | 0.637 | **0.566** | "substantially below 0.637" |

A drop of 0.071 is real but modest, nothing like the inversion a 65%-active screening
dataset should show. So the explanation was owed, and looking for it found something
an order of magnitude larger than the problem phase 2 set out to fix.

## Where the inactives actually were

Of the 328,863 records phase 1 never saw, only 13,760 are censored. The relation
distribution of the full pull:

| `standard_relation` | Records |
|---|---|
| *(null)* | **308,702** |
| `=` | 87,788 |
| `>` | 13,253 |
| `<` | 407 |
| `>=` | 50 |
| `<=` | 17 |
| `~` | 33 |

The censored work was correct and worth doing — 12,364 of 13,760 censored records
yield a decisive bound, an 89.9% yield — but it was never going to move the headline,
because censoring is a 3% phenomenon in this dataset. The null-relation column is 75%.

Those 308,702 records are **not** missing data. 305,770 of them carry a
`standard_value` in nanomolar, 302,506 of them under `standard_type = Potency`. They
are exact measurements for which ChEMBL simply never populated `pchembl_value` — it
does not compute that field for most high-throughput screening readouts. Phase 1
filtered on the field being present, so it deleted them.

| Population | Records |
|---|---|
| `pchembl_value` present (all phase 1 ever saw) | 81,387 |
| Censored, recoverable from a bound | 13,760 |
| **Exact, nanomolar, pChEMBL simply not set** | **306,889** |

**That population is 10.9% active at a 6.0 cut, against 63.7% in the subset ChEMBL
happened to convert.** 217,839 molecules. This is where the inactive compounds were.
The phase-1 class balance was not a property of antimalarial chemistry and not mainly
an artefact of censoring; it was an artefact of a quality filter that correlates almost
perfectly with experimental regime.

## The conversion was validated, not assumed

Deriving potency where the source left it blank is the kind of step that can silently
invent data, so it was checked against ChEMBL's own arithmetic rather than reasoned
about. On **all 81,387 records where ChEMBL supplies both** a `pchembl_value` and a
nanomolar `standard_value`:

| Statistic | Value |
|---|---|
| Records compared | 81,387 |
| Maximum absolute error | **0.0055** |
| Mean absolute error | 0.0023 |
| Within 0.01 | **100.0%** |
| Within 0.005 | 95.5% |

The residual is ChEMBL storing `pchembl_value` rounded to two decimals. So this is not
a substitute for ChEMBL's number — it is ChEMBL's number, recomputed. Where ChEMBL has
an opinion it always wins; the derivation only fills nulls.

A null `standard_relation` is treated as exact, which is what it means in ChEMBL's
schema. Reading it as "unknown, therefore skip" would have left all 306,889 rows on the
floor — the phase-1 mistake wearing a different hat.

## What this does not settle

The recovered records are overwhelmingly `Potency` from screening campaigns, a
different experimental regime from the curated IC50 literature. Pooling them roughly
quintuples the dataset and changes its character, and with an assay ICC of 0.466
already measured, regime is not a nuisance variable here.

So they are **not pooled silently**. Every row carries `potency_derived` and
`standard_type`; `CleaningConfig.recover_exact_pchembl` switches the behaviour; and
`remeasure.py` takes `--no-recover-exact` and `--curated-endpoints-only`. Every
headline must be reported both ways. A single number that quietly averages a
literature IC50 and an HTS `Potency` readout is not a better number for being bigger.

## Status of the phase-3 list above

| Item | Status |
|---|---|
| 1. Finish censored re-acquisition, re-measure balance | **done** — and it redirected the phase |
| 2. Convert mass-concentration bounds (`ug.mL-1`) | in progress; 491 of 502 unconvertible records are `ug.mL-1` |
| 3. Report every number under all four protocols | pending the baseline re-run |
| 4. WHO epidemiology via DeLong on a shared test set | pending |
| 5. Dual-timescale fusion against the corrected baseline | pending |
| 6. Cover `dse/ingest/chembl.py` | **done** — 21% to 98%, and it found a real bug |

Item 6 is worth a note, because it was listed as housekeeping and was not. The mocked
transport suite found that `_normalise_record` resolved the organism as
`assay_organism or target_organism`, while the endpoint filters on `target_organism`
and accepts-then-ignores `assay_organism` — the exact trap the module's own docstring
warns about. The guard was verifying a field that had never been filtered on. It worked
only because `assay_organism` is null on every record the endpoint returns, verified
over 1,000 live records and all 410,250 of this pull, so the `or` always fell through to
the right field. That is four silent defects in this phase, not three, and like the
others it made nothing look worse.

## A note on what kept being true

Every defect in both phases shares a shape: **a filter that looks like a quality
control and is actually a sampling decision.** `pchembl_value__isnull=false`,
`drop_censored`, a scaffold call inside the standardisation `try`, an organism check
pointed at the wrong column. None raised an exception. Each one made the dataset look
cleaner and the model look better. The counter that would have caught the largest of
them — attribute every input row to a named rule — is now enforced in
`CleaningReport.rows_unaccounted`, and it is the single most valuable line of code
written in this phase.

---

# Phase 2c — what the recovered data actually measures

Phase 2b recovered 306,781 exact measurements and reported the dataset as 249,888
molecules at a 17.6% positive rate. The recovery arithmetic was right and remains
right. **The interpretation was wrong, and this section corrects it.**

A literature review raised one question phase 2b had not asked: are the recovered
`Potency` records single-point hit calls or dose-response values? Answering it from the
data produced something more consequential than the answer.

## The recovered data is one screening campaign

| | Records | Assays | Molecules |
|---|---|---|---|
| `Potency` (recovered) | 302,506 | **4** | 215,813 |
| Everything else | 107,744 | 6,359 | 57,869 (withdrawn, see 2d: 56,219) |

Four assays. All four share one ChEMBL document, `CHEMBL1201862`, and all four are the
same campaign at two incubation times:

> PUBCHEM_BIOASSAY: Primary qHTS for **delayed death inhibitors of the malarial
> parasite plastid**, 48 / 96 hour incubation.

Two facts follow, and both matter more than the class balance.

**It is qHTS, so it is dose-response, not single-point.** That is the good news: these
are titrated concentrations, not a percentage at one dose. The 219 distinct values over
302,506 records are the signature of a qHTS curve fit onto a fixed titration series,
not of a binary hit call.

**It measures one mechanism, not antimalarial activity.** "Delayed death" is the
apicoplast phenotype — the slow kill seen with azithromycin and the tetracyclines, where
the parasite dies in the *second* life cycle. It is a specific and unusual mode of
action. It is not general antiplasmodial potency, which is what almost all of the 6,359
other assays measure and what this project set out to predict.

## And it is 79% of the molecules

| | Molecules |
|---|---|
| In the qHTS campaign **only** | **214,163** |
| In other assays only | 54,569 |
| In **both** | 1,650 |
| Total | 270,382 |

**79.2% of molecules are measured only by that one campaign, and only 0.6% bridge the
two regimes.** This also explains, mechanically, a geometry phase 2 reported as a
puzzle: the giant connected components in assay-grouped splitting (30.1%) and in
scaffold-plus-assay splitting (73.1%) are that campaign. The grouping was not
mysteriously degenerate; it was correctly reporting that most of the data is one assay.

## The cost of pooling, measured

The 1,650 overlapping molecules are a natural experiment, and the review found no
published measurement of this specific cost. On the 1,442 of them with an exact value in
both regimes:

| Statistic | Value |
|---|---|
| Mean bias (curated − qHTS) | **+0.137** log units |
| SD of the difference | 0.749 |
| \|difference\| > 0.3 log | 53.9% |
| \|difference\| > 1.0 log | 14.5% |
| Pearson r | 0.519 |
| **Kendall tau** | **0.398** |
| **Binary labels agree at 6.0** | **73.2%** |

Set against the published within-literature noise (Landrum & Riniker 2024, as retrieved:
65% of same-compound ChEMBL IC50 pairs differ by >0.3 log, 27% by >1 log, tau 0.51):

The *magnitudes* disagree less than two literature measurements of the same compound do.
The **ranking disagrees more** — tau 0.398 against their 0.51. For virtual screening,
which is a ranking problem, rank disagreement is the one that costs you. A mean bias of
+0.137 log units would be reassuring on its own and is close to meaningless next to a
tau of 0.398: the two regimes agree about the average compound and disagree about which
compound is better.

The binary disagreement is also **asymmetric**, and in the direction the mechanism
predicts: 295 molecules the curated literature calls active are inactive in the qHTS
screen, against 91 the other way. A compound that kills *P. falciparum* by any route
other than the apicoplast is genuinely inactive in a delayed-death assay and genuinely
active in a growth-inhibition assay. Both numbers are correct. They are answers to
different questions.

## A convenient equivalence, verified

The regime boundary coincides exactly with a field already in the data:

| Set | Records |
|---|---|
| In the four campaign assays | 302,506 |
| With `standard_type == "Potency"` | 302,506 |
| Campaign assays but **not** `Potency` | **0** |
| `Potency` but **not** campaign assays | **0** |

So `standard_type != "Potency"` selects the curated regime exactly, with no contamination
in either direction. This is luck rather than design -- ChEMBL uses `Potency` for
PubChem-deposited screening readouts and the curated literature uses IC50/EC50/Ki/Kd/XC50
-- and it should not be relied on for a different organism or a later pull without
re-checking. It does mean the existing `--curated-endpoints-only` flag already produces
the correct headline task, and that `dse.ingest.regimes` can cross-check its
document-based classification against this field and complain if the two ever disagree.

## What this means for the project

The 17.6% pooled positive rate is a weighted average of two incomparable quantities:
8.7% in one mechanism-specific screen and 57.6% across the curated literature. It is
not an estimate of how many antimalarial compounds are active, and it should not be
quoted as one.

**A model trained on the pool, labelled "antimalarial efficacy", would be about 80% a
model of one NCATS delayed-death screen.** It could score well and mean little. With
only 0.6% compound overlap there is no shared subset large enough to calibrate one
regime onto the other, so pooling cannot be repaired by a regime offset.

Revised plan:

1. **The headline task is the curated set**: 57,869 molecules over 6,359 assays (withdrawn; see phase 2d -- the verified figure is 56,219),
   measuring general antiplasmodial activity. Smaller than 249,888, and the right
   question. `--curated-endpoints-only` already produces it.
2. **The qHTS campaign is a second, separately named task**, not a contribution to the
   first. It may also serve as auxiliary signal — multi-task or pretraining — but any
   gain must be demonstrated on the curated task's held-out data, not assumed.
3. **Never report one pooled number as "antimalarial efficacy."** Report both tasks and
   the 73.2% cross-regime label agreement that justifies keeping them apart.
4. **Assay-grouped splitting stays**, and its degenerate component is now explained
   rather than merely flagged.

## Was the recovery worth doing?

Yes, and the reason is worth stating precisely. Phase 1's filter was still a bug: it
discarded 306,781 usable measurements for a reason unrelated to their quality, and it
did so silently. Recovering them is what made the structure of this dataset visible at
all. Phase 1 could not have discovered that 79% of available *P. falciparum* potency
data is one apicoplast screen, because it had deleted that data and was measuring the
leftovers while believing it was measuring the field.

The correction is not "the recovery was a mistake". It is that **recovering data and
pooling it are separate decisions**, and phase 2b made the first correctly and the
second by default. The switch (`recover_exact_pchembl`) and the per-row provenance
(`potency_derived`, `standard_type`) were built on the suspicion that the regimes might
not be poolable. They are what made this measurable. The suspicion was right, and the
honest conclusion is stronger than the one it replaced.

> **A note on method.** This finding came from a literature review asking a question the
> project had not thought to ask, then answered against the project's own data rather
> than from the review. Neither alone would have found it: the review had no access to
> these 410,250 records, and the pipeline had no reason to doubt a `standard_type` field
> it was faithfully recording. Four defects in phase 2 were silent and flattering. This
> one was not a defect at all — it was a true number answering a question nobody had
> checked was the right one.

---

# Phase 2d — the regime split, implemented and checked against the hand measurement

`dse.ingest.regimes` now performs the separation described in §2c. Running it on the full
410,250-record pull reproduces the figures measured by hand, and **corrects two of them**.

| Quantity | Hand measurement (§2c) | Module, on the full pull | |
|---|---|---|---|
| Screen records / assays | 302,506 / 4 | 302,506 / 4 | ✓ |
| Curated records / assays | 107,744 / 6,359 | 107,744 / 6,359 | ✓ |
| Screen molecules | 214,163 only-screen | 215,813 total | ✓ consistent |
| Overlap molecules | 1,650 | 1,650 | ✓ exact |
| Paired exact values | 1,442 | 1,442 | ✓ exact |
| Mean bias (curated − screen) | +0.137 | +0.1374 | ✓ |
| SD of difference | 0.749 | 0.7487 | ✓ |
| Pearson r | 0.519 | 0.5189 | ✓ |
| Kendall tau | 0.398 | 0.3983 | ✓ |
| Fraction \|diff\| > 1.0 | 14.5% | 14.49% | ✓ |
| Fraction \|diff\| > 0.3 | 53.9% | **54.02%** | corrected |
| Curated-active / screen-inactive | 295 | **297** | corrected |
| Curated-inactive / screen-active | 91 | 91 | ✓ exact |
| Binary agreement at 6.0 | 73.2% | 73.09% | corrected |

**Why the hand figures were wrong, and how far we can actually say why.** The module's four
confusion cells sum to 1,442, exactly the number of paired molecules. The hand figures
summed to 1,440 — two molecules short. That arithmetic is the reason to prefer the module's
numbers: a confusion matrix that does not sum to its own sample size has lost rows
somewhere, and the module's does sum.

**The cause is not established.** An earlier draft of this section attributed the gap to
molecules sitting exactly at the pChEMBL 6.0 cut, where "active" depends on whether the
comparison is `>=` or `>`. That attribution was a guess and it does not survive checking:
in the pairing reconstructed independently, **no** paired molecule has a median of exactly
6.0 in either regime, and the inclusive and exclusive conventions give **identical**
confusion counts. The reconstruction also produced only 169 paired molecules against the
module's 1,442, so it is not reproducing the module's pairing rule and cannot settle the
question either way.

What remains true: the module is internally consistent and the hand count was not, so the
module's figures are the ones of record. *Why* the hand count lost two molecules is open,
and is recorded as open rather than explained. It changes no conclusion — the asymmetry is
still about 3.3:1 in the direction the apicoplast mechanism predicts — but an unexplained
gap should not be dressed up as an explained one.

It is recorded because an unexplained two-row gap in a confusion matrix is exactly the kind
of thing that turns out to matter later, and because a reconciliation of the module's
pairing rule against an independent one is still owed.

**Unknown is empty, which is itself a result.** All 410,250 records classified, none
`UNKNOWN`. The raw contract carries no document column, so classification fell to the
four-assay list; the document path is exercised only by a synthetic test, where a *new*
assay under `CHEMBL1201862` is correctly called `SCREEN`. That test is what stops the
staleness bug if ChEMBL adds a fifth assay to the campaign.

**One figure I quoted earlier does not reproduce, and I should not have stated it.** §2c and
the first draft of the evaluation protocol described the curated task as "57,869 molecules".
The raw pull gives **56,219** distinct curated molecules. I cannot reconstruct where 57,869
came from, so it is withdrawn rather than explained. The headline task size is 56,219
distinct molecules before cleaning; the figure after standardisation and deduplication will
come from the final measurement run and is not yet known.

---

# Phase 3 — the baselines, and the regime split pays for itself

Kernel `malaria-baselines-curated-and-delayed-death-qhts`, **2.47 hours** (my 6–8.5 h
estimate was pessimistic; feature caching across protocols is why). Full results in
`artifacts/phase3/baselines.json`. Fold 0 train, fold 1 threshold, fold 2 evaluated once.

## The headline task: curated literature, 48,932 molecules

> **`assay_group` and `scaffold+assay` rows withdrawn, 22 December 2026.** Both were
> produced by a grouping built on a modal assay identifier and are not assay-disjoint.
> See `AUDIT_FINDINGS.md`.
>
> **Corrected the same day:** an earlier version of this banner said "The `scaffold` and
> `random` rows are unaffected". That holds for the **point estimates** only. The
> bootstrap's `group_column` is one study-level setting applied to every protocol, so
> every interval in this document — including the scaffold AP intervals quoted further
> down, [0.653, 0.825] and its neighbours — was clustered on the withdrawn modal
> identifier (`n_clusters` 926 for scaffold, 1,227 for random). The conclusion those
> intervals support, that no model ranking is justified, survives: wider intervals
> overlap more. The evidence quoted for it does not.


| Protocol | Role | *n* test | Prev. | Best model | AP | AUROC | MCC |
|---|---|---|---|---|---|---|---|
| scaffold | reported | 4,894 | 0.344 | LightGBM | **0.752** | **0.827** | 0.439 |
| assay_group | reported | 4,893 | 0.459 | LightGBM | **0.793** | **0.816** | 0.510 |
| random | *leakage reference* | 4,894 | 0.538 | XGBoost | 0.886 | 0.872 | 0.577 |
| scaffold+assay | *appendix only* | 4,893 | 0.505 | RF | 0.792 | 0.771 | 0.401 |

Majority-class dummy sits at AP = prevalence and AUROC = 0.500 everywhere, as it must.

**Four things this says.**

**1. It beats phase 1 on a harder test.** Phase 1 reported AUROC 0.808 on a *random* split.
We now have **0.827 on a scaffold split** — a split that withholds whole chemical families.
Better score, harder exam. That is the first result in this project that is an improvement
rather than a correction.

**2. We can finally quote our own optimism gap.** Random 0.872 against scaffold 0.827 is a
gap of **0.045 AUROC**. `EVALUATION_PROTOCOL.md` forbade quoting a gap from the literature
because no comparable published number exists; this is ours, measured, and it is *modest* —
smaller than the collapses reported elsewhere. Worth saying plainly: on this dataset,
random splitting flatters a model by about 4.5 AUROC points, not by tens.

**3. No model beats another.** Random forest, XGBoost and LightGBM are statistically
indistinguishable — on scaffold their AP intervals are [0.653, 0.825], [0.651, 0.829] and
[0.664, 0.832]. Per `EVALUATION_PROTOCOL.md` §2 **no model-ranking claim may be made**, and
none is. This is exactly what ADR-001 predicted from nine prior sources: at this scale the
representation matters and the learner does not.

**4. The ceiling is not 1.0.** The simulated label-noise ceiling is AUROC **0.944** on
scaffold. So 0.827 is 88% of what is achievable given the data's own measurement noise, not
83% of perfection.

## The screening task: and here the separation earns its keep

| Protocol | *n* test | Prev. | Best AP | Best AUROC | Bootstrap clusters |
|---|---|---|---|---|---|
| scaffold | 20,309 | 0.097 | 0.134 | **0.592** | **2** |
| assay_group | 385 | 0.094 | 0.405 | 0.740 | **2** |
| random | 20,309 | 0.089 | 0.144 | 0.606 | **4** |
| scaffold+assay | — | — | — | — | *infeasible* |

**The delayed-death campaign is close to unlearnable from structure.** AUROC **0.592** on a
scaffold split, against 0.827 for curated literature. The models find almost nothing.

This is the strongest vindication the regime split could have got, and it is worth being
precise about why. The two tasks are not merely *differently calibrated* — one is
predictable and the other is barely predictable at all. **Pooling them would have produced a
weighted average dominated by the 79% of molecules that carry almost no learnable signal**,
and the resulting mediocre number would have looked like a modelling failure rather than a
dataset-composition artefact. We would have spent the project tuning models against noise.

Two further confirmations that the honesty machinery works:

- **`n_clusters` = 2.** The cluster bootstrap reports that every screening interval rests on
  *two* independent assay clusters. A molecule-level bootstrap would have produced tight,
  confident-looking intervals on what is effectively a sample of two. The assay-grouped
  interval [0.255, 0.525] around a point estimate of 0.405 is the honest picture.
- **`scaffold_assay_group` returned `infeasible`**, reason: "the largest group holds 203,090
  of 203,090 items (100.0%)". Predicted in advance — the campaign is four assays, so there is
  no way to hold assays out. It recorded the reason and continued instead of crashing.

## What this does and does not settle

It does **not** let us position against MalariaFlow's 0.900: our scaffold 0.827 and even our
leakage-reference 0.872 are below it, but their split protocol is still unretrieved, and a
random-split 0.900 would not be comparable to our 0.827. That remains the open question.

It does mean the **curated task is the right headline**, that **the representation choice in
ADR-001 is doing the work**, and that the next gain has to come from a better representation
or a hybrid model — not from a different tree library.
