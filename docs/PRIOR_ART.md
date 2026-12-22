# Prior art: antimalarial activity prediction

What already exists, what it scores, and what that means for this project. Retrieved this
session; items that could not be retrieved are marked, and nothing here is filled in from
recollection.

---

## 1. An independent confirmation of the regime finding

The prior-art review queried the **live ChEMBL API** for `target_organism=Plasmodium
falciparum` without knowing what this project had measured, and the standard-type counts
sum to exactly our pull:

| Type | Records |
|---|---|
| Potency | 302,506 |
| IC50 | 66,597 |
| EC50 | 26,674 |
| XC50 | 13,551 |
| Ki | 803 |
| Kd | 119 |
| **Total** | **410,250** |

All 302,506 `Potency` records belong to one document, `CHEMBL1201862`, `src_id` 7,
`PUBCHEM_BIOASSAY`. The assay inspected (`CHEMBL1614221`) is PubChem's *"qHTS for delayed
death inhibitors of the malarial parasite plastid, 96-hour incubation (confirmatory)"*.

This was reached by a different route — the ChEMBL REST API and the ChEMBL blog on the
PubChem integration — and it agrees exactly with §2c/§2d. The regime split is now confirmed
from two independent directions.

## 2. A hypothesis of mine, refuted

I had assumed the large screening block was the famous pharma releases — GSK TCAMS,
Novartis GNF, St. Jude. **It is not.** ChEMBL loaded only PubChem *confirmatory* assays
carrying an "Active Concentration" result, so the block is a PubChem dose-response
deposition, unrelated to those three.

The real pharma depositions in our pull are *small*:

| Source | Type | Records | Molecules |
|---|---|---|---|
| GSK TCAMS (src 2) | XC50 | 13,533 | ~13,467 |
| Novartis (src 3) | EC50 | 11,394 | 5,614 |
| St. Jude (src 4) | EC50 | 4,252 | 1,524 |
| Literature (src 1) | IC50 + EC50 | 68,890 | ~34,978 |
| MMV / OSM / Gates / Pathogen Box | various | ~7,300 | |

**And they are near-100% actives by construction** — they are the *hit sets* of screens, not
the screens. GSK screened nearly 2 million compounds and released 13,533 hits; Novartis
released about half its hits. The inactives are proprietary and are not in ChEMBL.

Two consequences, both of which constrain what we may claim:

- **Our 17.6% positive rate is not a screening hit rate.** It is an artefact of pooling
  hit-enriched deposits with a confirmatory screen. A real primary-screen hit rate is well
  under 1% — MAIP's own prospective control draw came in at **0.67%**.
- Any claim that this work is novel *because it includes HTS data* must be about the
  PubChem confirmatory pool, not the pharma primary screens. We do not have those.

## 3. MAIP — the baseline that actually matters

Bosc et al., *J. Cheminform.* 2021 ([PMC7898753](https://pmc.ncbi.nlm.nih.gov/articles/PMC7898753/));
prospective follow-up *ACS Med. Chem. Lett.* 2023 ([PMC10726451](https://pmc.ncbi.nlm.nih.gov/articles/PMC10726451/)).

A consensus of Naive Bayes models, each trained by a different partner on its own private
data and returned to EMBL-EBI — over **6.5 million** malaria bioactivity values, including
Novartis (2,700,975 molecules) and GSK (2,006,390). Features are unhashed RDKit Morgan
count fingerprints at radius 3. **Its labels are primary-screen inhibition thresholds, not
pChEMBL ≥ 6.**

External validation (Table 3, consensus MeanScore):

| Test set | AUC | EF1% |
|---|---|---|
| MMV (5,869 cpds, 1,198 active) | **0.71** | 2.5–3.3 |
| PubChem (91,796 cpds, 384 active) | **0.78** | 7–12.8 |
| St. Jude (220,691 cpds, 9,082 active) | **0.80** | 10.9–16.8 |

Prospectively, 5,810 compounds screened at 2 µM against NF54: primary hit rate **4.65%**
(215/4,623) against **0.67%** for a score-blind random draw — about **7×** — and
confirmatory 3.07% against 0.25%, about 12×.

**How we may and may not use it.** MAIP is a black-box scorer: the web service takes SMILES
and returns a score with no active/inactive flag, and the trained models are not
downloadable. So:

- It **cannot be retrained** on our data, so no like-for-like comparison is possible.
- Scoring our molecules with MAIP would be **partly in-sample**, because MAIP trained on the
  GSK/Novartis/St. Jude primary screens whose hit sets sit inside our pull.
- The one defensible use is as an **external comparator on a held-out curated scaffold test
  set**, reporting AUC only, with the in-sample contamination stated.

Its prospective 7× enrichment is the number this field actually respects, and it is a far
more meaningful target than any AUC.

## 4. Published numbers, and why most are not comparable

| Paper | Data | Method | Number | Split |
|---|---|---|---|---|
| Kore et al., *BMC Chem.* 2025 ([PMC11783816](https://pmc.ncbi.nlm.nih.gov/articles/PMC11783816/)) | 15,118 cpds; active < 200 nM, inactive > 5 µM | RF / Avalon FP | AUROC **0.973**, MCC 0.834 | 20% stratified **random** |
| Lane et al., *ACS Med. Chem. Lett.* 2024 ([PMC11318017](https://pmc.ncbi.nlm.nih.gov/articles/PMC11318017/)) | ABS-3D7 35,943 | RF / ECFP4 | balanced acc **0.79** | 80/20 + 5-fold, type not stated |
| Emmanuel et al. ([PMC8698534](https://pmc.ncbi.nlm.nih.gov/articles/PMC8698534/)) | 4,794 cpds | XGB / PaDEL | accuracy **0.83** | 10-fold stratified random |
| **MalariaFlow**, *Eur. J. Med. Chem.* 2024 | **410,654 records / 407,404 cpds, ChEMBL + PubChem** | FP-GNN best | **not retrieved** | **not retrieved** |
| DeepMalaria, *Front. Pharmacol.* 2020 | GSK TCAMS 13,533; prospective 2,400 macrocycles | DeepChem GCN | prospective ROC-AUC **0.69** vs RF-ECFP4 0.51 | fully external, prospective |

**Kore et al.'s 0.973 must not be cited as a target.** It deletes the 0.2–5 µM band —
exactly the borderline molecules that make the task hard — and then splits randomly. It is
an easy-task number twice over.

**DeepMalaria's 0.69 is the most honest figure in the table**, because it is prospective,
and it is also the lowest. Its RF-ECFP4 comparator scored 0.51, i.e. chance.

**The credible target for our scaffold and assay-grouped splits is roughly 0.85–0.91
AUROC** — this is the reviewer's synthesis of the above, not a published figure, and it is
recorded as such.

### A sobering recalibration of our own phase 1

Phase 1 reported **AUC 0.808 on a random split**. Against the literature's random-split
range of roughly 0.80–0.97, that is **at the bottom of the range**, not above it. The
project's working assumption — that the proposal's numbers were a floor we had already
cleared — does not survive contact with this table. Phase 1's number was unremarkable, and
it was measured on a dataset we now know was mis-specified.

## 5. MalariaFlow — retrieved, and it settles the question

Retrieved from Crossref and the Europe PMC REST API (PMID **39173285**, DOI
10.1016/j.ejmech.2024.116776, *Eur. J. Med. Chem.* Nov 2024, Lin, Cai, Wei, Peng, Luo, Li,
Chen, Wang). **Not open access**, no PMC full text; the abstract is complete and is quoted
from below, so the method detail that matters most — the split protocol — is still missing.

**It is our dataset.** "We manually curated a benchmark antimalarial activity dataset
comprising **407,404 unique compounds and 410,654 bioactivity data points** across **ten
Plasmodium phenotypes and three stages**" (liver, asexual blood, gametocyte). Ours is
410,250 records. The same source databases, the same scale, the same purpose, published
November 2024.

### What this costs us

**The dataset is not a contribution.** Neither is the observation that these data cover
multiple phenotypes and life stages — they model ten phenotypes separately and we had
planned a two-regime split. Any framing of this project as "the first large pooled
antimalarial activity dataset" is dead, and should not appear in the report.

Their headline is **AUROC 0.900** for FP-GNN. That lands inside the 0.85–0.91 band §4
predicted for a hard split, which is reassuring about the estimate but tells us little until
we know what they split on.

### What it does not cost us

**Nothing in the abstract addresses assay heterogeneity, inter-assay noise, or the cost of
pooling.** No ICC, no inter-regime agreement, no bias measurement. Their separation is by
*phenotype* — a biological label — not by *measurement regime*, and those are different
cuts: our 302,506-record block is one qHTS campaign measuring one mechanism, and whether
their phenotype taxonomy isolates it is not stated.

So the specific measurements this project has made appear to remain unpublished:

- assay **ICC(1) = 0.466** on antimalarial data (the prior-art review found no comparable
  figure for this domain at all);
- the **cost of pooling two measurement regimes**: Kendall tau 0.398, binary agreement
  73.1% at a 1 µM cut, mean bias +0.137, and an asymmetry of 297 against 91 in the
  direction the apicoplast mechanism predicts;
- the demonstration that 79.2% of molecules in this widely-reused dataset come from a single
  campaign, and that `standard_type != "Potency"` separates it exactly.

That is a narrower claim than "we built the dataset", and a more defensible one: it is a
measurement about a dataset other people are already using.

### And it independently corroborates the architecture evidence

The most useful sentence in the abstract, given what §4 of `EVALUATION_PROTOCOL.md` already
concluded from generic benchmarks:

> "Fingerprint-based ML models outperformed graph-based DL models on large datasets (>1000
> compounds), but the three co-representations DL models were able to incorporate
> domain-specific chemical knowledge to bridge this gap"

They compared RF::Morgan and XGBoost::Morgan against GCN, GAT, MPNN and Attentive FP, plus
three hybrids (FP-GNN, HiGNN, FG-BERT). **On this exact domain and this exact dataset,
fingerprint-based trees beat the pure graph networks at our data scale.** That is the same
conclusion Sieben & Zimmermann and Praski et al. reached on generic benchmarks, now
confirmed in-domain — and it was reached by authors with no stake in our argument.

It also tells us where the remaining headroom is: not in a pure GNN, but in *hybrid*
representations that combine a fingerprint with a learned graph encoding. FP-GNN is the
specific model to beat, and the gap it closed was closed by adding fingerprint information
to a graph model, not by replacing fingerprints.

### Still unretrieved, and it matters

The **split protocol**. Random, scaffold, cluster or time-based is not in the abstract, and
0.900 means very different things across those. Given §3's finding that random splits of
ChEMBL datasets give AUROC above 0.8 almost regardless of method, a random-split 0.900 would
be unremarkable and a scaffold-split 0.900 would be strong. **We cannot position our numbers
against theirs until this is known**, and we must not quote 0.900 as a target without it.
Also unretrieved: whether they pooled or separated the qHTS campaign, their activity
threshold, and their per-phenotype dataset sizes.

Getting this needs the PDF — institutional access through ITU, or the corresponding author.
It is the single highest-value missing fact in this document.

---

## 5b. Original note, superseded by the retrieval above

**MalariaFlow** (*Eur. J. Med. Chem.* 2024, DOI 10.1016/j.ejmech.2024.116776) used
**410,654 records over 407,404 unique compounds from ChEMBL + PubChem**, across 10
phenotypes and 3 life stages, as of April 2023.

Our pull is **410,250 records**. That is a 0.1% difference.

This is almost certainly the same dataset, assembled for the same purpose, and already
published. The paper is behind ScienceDirect (403 to the reviewer), so its method, split
protocol and numbers are all **unretrieved**.

**This must be read before this project claims novelty of dataset or scope.** Not as a
formality — if MalariaFlow already pools these two regimes and reports per-phenotype
results, then our contribution is not the dataset but something narrower and more specific:
the measurement that pooling the regimes costs 27% of binary label agreement and drops
Kendall tau to 0.398, and the argument that they should be kept apart. That is still a real
contribution, and arguably a better one than "we built a big dataset", but it is a different
claim and it has to be made deliberately.

A related gap, which cuts the other way: the reviewer found **no paper** fusing PubChem
confirmatory Potency with curated ChEMBL IC50/EC50 for *P. falciparum* and reporting the
cost. MAIP combines *models*, not data. Kore et al. deliberately excluded HTS. And no
comparable assay-noise ICC figure was found for antimalarial data at all. So the
*measurement* may well be novel even if the dataset is not.

## 6. Epidemiology features: no prior art, in either direction

The planned WHO-epidemiology signal test (Task C) has **no precedent the reviewer could
find**. No paper was located in which epidemiology or resistance data were used as features
in a molecule-activity model, nor one showing it fails.

The nearest work is parasite-side and uses no compound features at all: a transcriptomics
voting ensemble for artemisinin resistance on the 2019 DREAM Malaria Challenge data
(normalised RMSE 0.1228 for IC50, weighted AUC 0.87 for clearance rate —
[PMC9274019](https://pmc.ncbi.nlm.nih.gov/articles/PMC9274019)), and a *Science* study
mapping resistance mutations across 724 evolved parasites for 118 compounds, which states
ML as future work.

So Task C is genuinely open. That is a reason to run it carefully with a falsifiable null,
not a reason to assume it will work: a molecule's structure does not plausibly know a
country's incidence rate, and the obvious failure mode is that any apparent signal is
confounded by *which compounds get studied where*. The honest framing is a negative-result
test with the confound named in advance.

## 7. Not retrieved

MalariaFlow's and Mal-Predict's methods and numbers (paywall, preprint). OSM Series 4
scores, metric and split — only abstract-level material was reachable. MAIP's
individual-model figures (in unreadable figures). Per-AID composition of the 302,506
PubChem Potency records (the tally script was still running). PubChem assay pages, which
served a bot wall. Two anonymous GitHub benchmarks reporting scaffold-split AUROC
0.906–0.911 and a graph-model gain of +0.041 AUPRC are **unreviewed README claims** and are
not treated as evidence, though the second is a useful illustration that 34.8% of
random-split test actives had a near-duplicate in training against 3.0% on its hardest
split.

---

## MalariaFlow's split protocol, retrieved (2026-12-18)

The SSRN preprint (DOI 10.2139/ssrn.4828120) was obtained by the user and read. The split
protocol, unavailable from the abstract and the blocker on this comparison since phase 2,
is stated at lines 354–357:

> The model performance of the best algorithm was further evaluated using 10-fold
> cross-validation, where the dataset was randomly divided into 10 equal-sized subsets

**MalariaFlow is a random split.** There is no scaffold split, no assay-grouped split and no
temporal split anywhere in its methods. The 0.900 AUROC is therefore a *random-split* number.

### What this does to the comparison

> **The assay-grouped row is withdrawn, 22 December 2026** — it was not assay-disjoint;
> see `AUDIT_FINDINGS.md`. The scaffold and random point estimates stand, and the
> argument below rests on those; their *intervals* were clustered on the same withdrawn
> identifier and are too narrow.
>
> The random-split row also said LightGBM. It is **XGBoost** (0.87207; LightGBM scored
> 0.86279 on that split), corrected the same day. The number was right, the attribution
> was not — and this is the row the whole comparison below rests on.


| | Protocol | AUROC |
|---|---|---|
| MalariaFlow, best model (FP-GNN) | random 10-fold | 0.900 |
| Ours, best model (XGBoost) | **random** (leakage reference) | 0.872 |
| Ours, best model (LightGBM) | **scaffold** | 0.827 |
| Ours, best model (LightGBM) | **assay-grouped** | 0.816 |

Their 0.900 may be set beside our 0.872 and must **not** be set beside our 0.827. Per
`EVALUATION_PROTOCOL.md` §4, our random-split figure is a leakage reference and is not
reportable as a result; so the honest statement is that **the only number of ours comparable
to theirs is one we decline to report as a result**, and we are 0.028 below it there.

Three further differences matter more than the gap.

**1. Their 0.900 is not one model over 410k molecules.** They partition into **15 screening
datasets** by parasite strain (*P. yoelii*, *P. berghei*, wild-type *Pf.*, and seven *Pf.*
mutants: Dd2, 3D7, K1, NF54, FcB1, W2, D6) and life-cycle stage (ABS / LS / SGS), and train
per dataset. Each model therefore sees far fewer molecules than ours, and the headline is an
aggregate across small, homogeneous tasks. That is a different problem from the single
pooled task we report, and it is a defensible design — but it is not our design, and the
numbers are not interchangeable.

**2. They select on the evaluation metric.** Line 347: "All models were optimized and
selected based on the AUROC." With no held-out selection fold described, the reported AUROC
is the quantity the model was chosen to maximise. Our kernel fixes the fold roles before
splitting — fit on fold 0, threshold on fold 1, evaluate once on fold 2 — precisely to avoid
this.

**3. Their applicability domain is calibrated on the test set.** Lines 387–389: "the test
set was employed to ascertain acceptable values for the parameters *k* and *Z*, which were
subsequently used to calculate the model's AD threshold." The domain that decides which
predictions are trustworthy is tuned on the data used to measure trustworthiness.

### The standing judgement, revised

Our earlier position was that we could not tell whether MalariaFlow beat us. We now can, and
the answer is: **not on a comparable protocol, because they did not run one.** This removes
MalariaFlow as a target to chase and converts it into the central motivation for the work —
the largest antimalarial ML resource published to date reports a random-split headline, and
random splitting on this very data flatters a model by 0.045 AUROC (measured, phase 3).

It also sharpens the regime finding. MalariaFlow's sources include the MMV St. Jude set
(309,474 compounds at a **single fixed concentration**, line 209) alongside curated IC50/EC50
literature, with per-compound activity values averaged across records (line 193). That is the
same mixing of screening and curated regimes we found in our own pull — kept in separate
datasets by subject, but not separated by *measurement regime* within a subject. Whether
their per-dataset partition happens to separate the regimes is now a concrete, answerable
question, and is the strongest remaining novelty claim we have.

**Still unverifiable:** no public MalariaFlow repository exists (GitHub search, phase 2d), so
the 0.900 cannot be reproduced independently. The platform at malariaflow.idruglab.cn serves
predictions but not training code.
