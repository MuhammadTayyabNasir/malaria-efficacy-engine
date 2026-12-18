# ADR-001 — Model architecture for the curated antimalarial task

**Status:** accepted · **Date:** 2026-12-12 · **Supersedes:** the proposal's model plan

## Decision

**ECFP4 count fingerprints (2,048) concatenated with 217 RDKit 2D descriptors, fed to
gradient-boosted trees (XGBoost and LightGBM), is the primary model.** A fingerprint-plus-
graph hybrid in the style of FP-GNN is the one learned challenger worth building. Pure
graph neural networks and pretrained chemical language models are **not** prioritised.

No class resampling. No censored-regression loss. No assay-identity features. The headline
task is the **curated regime** (56,219 molecules, 6,359 assays); the qHTS campaign is a
separate, separately named task and the two are never pooled into one reported number.

## Why — the in-domain evidence first

The strongest evidence is from the paper that used our own dataset. **MalariaFlow**
(*Eur. J. Med. Chem.* 2024, PMID 39173285) assembled 407,404 compounds and 410,654
bioactivity points from ChEMBL and PubChem — a 0.1% difference from our 410,250 — and
compared RF and XGBoost on Morgan fingerprints against GCN, GAT, MPNN and Attentive FP,
plus three hybrids. Their finding, verbatim:

> "Fingerprint-based ML models outperformed graph-based DL models on large datasets (>1000
> compounds), but the three co-representations DL models were able to incorporate
> domain-specific chemical knowledge to bridge this gap"

Their best model, FP-GNN, reached **AUROC 0.900** — and it is a *hybrid*, which closed the
gap by adding fingerprint information to a graph encoder rather than by replacing
fingerprints. So in this exact domain, at this exact data scale, fingerprints win outright
against pure graph models, and the only thing that beat them was fingerprints plus a graph.
That is the decision, stated by authors with no stake in our argument.

**Their split protocol is unretrieved** (paywalled), so 0.900 is not yet a target we can
position against. See `PRIOR_ART.md` §5.

## Why — the generic benchmark evidence agrees

| Source | Finding |
|---|---|
| Sieben & Zimmermann, arXiv 2610.18651 | XGBoost on ECFP4 + 217 RDKit descriptors "dominated on virtually all datasets" across 64 benchmark sets under 5-fold scaffold CV |
| Praski et al., arXiv 2508.06199 | ECFP **count** fingerprints mean AUROC 79.89% across 25 scaffold-split datasets, beating 24 of 25 pretrained embeddings; only CLAMP was significantly better, and CLAMP is likely ChEMBL-trained, so leakage is a live risk |
| Jiang et al., *J. Cheminform.* 13:12 (2021) | Descriptor-based models took 24 of 33 top-3 places against four GNN families; HIV AUC: GCN 0.834, GAT 0.826, SVM 0.822, RF 0.820 |
| Deng et al., *Nat. Commun.* 14:6395 (2023) | RF ranked top in 23/20/30/30 of 30 splits across four datasets, from 62,820 models |
| van Tilborg et al., *JCIM* 62:5938 (2022) | SVM + ECFP best on average; ChemBERTa did not beat small LSTMs. *Two published corrections exist, one a train/test split bug* |
| WelQrate, arXiv 2411.09820 | The graph-model advantage "largely disappeared" under scaffold splitting |
| ChemBERTa v1, arXiv 2010.09885 | HIV ROC-AUC 0.622 against RF 0.780 |
| Yang et al. (Chemprop), arXiv 1904.01561 | D-MPNN better/same/worse 14/5/0 against FFN-Morgan — but appending RDKit descriptors to the learned representation "yields higher performance and generalizes better" |

Eight independent sources, one conclusion. The Chemprop result is the reason the hybrid is
the challenger rather than a pure D-MPNN: the descriptors carry information the learned
representation does not.

### The counter-evidence, which we take seriously

Guo et al. (arXiv 2406.00873, preprint) found the opposite under an *extreme*
out-of-distribution split: on one NCI-60 dataset, RF and logistic regression fell from
roughly 80% hit rate under a scaffold split to **0%** under a UMAP-cluster split, while a
GNN still reached 11.9%. If true generally, tree models are brittle exactly where it
matters. Three reasons this does not change the decision, but does change what we measure:
it is a single data family (cancer cell lines), the UMAP split is itself contested, and the
same paper reports scaffold and Butina splits *both* selecting the wrong model — which
argues for reporting several protocols, not for picking a GNN. **Action:** report the
nearest-neighbour similarity distribution per protocol, so if our tree models degrade with
distance from training we will see it rather than infer it.

## Why — count fingerprints, not binary

The project currently uses binary ECFP4 at 2,048 bits. Praski et al.'s benchmark is on
**counts**, and counts retain substructure multiplicity that binary folding discards. The
featuriser is built on counts and a test asserts a repeated substructure yields a count
above 1, so this cannot silently regress.

## Decisions on the data, each with its evidence

**No class resampling.** At 17.6% positives (and ~38% on the curated overlap), SMOTE and
friends are not indicated. Elor & Averbuch-Elor ("To SMOTE or not to SMOTE?",
arXiv 2201.08528) tested 73 datasets and found XGBoost and CatBoost gained **nothing** in
AUC from balancing. Worse, van den Goorbergh et al. (*JAMIA* 2022, PMC9382395) and Carriero
et al. (arXiv 2404.19494) show imbalance corrections cause risk overestimation and damage
calibration — which matters because this is a health prediction. **Instead:** tune the
decision threshold on the validation fold and report MCC and balanced accuracy at it.

**No censored-regression loss.** Svensson et al. (arXiv 2409.04313) find Tobit-style
censored likelihoods help mainly **above roughly 35% censoring**. Our pull is 13,760
censored records out of 410,250 — **3.4%**. The machinery is not justified by our censoring
rate. The censored bounds remain valuable for a different reason: a `>` bound is proof of
inactivity and belongs in the label set, which `dse.ingest.censoring` already handles. We
will revisit this if a future pull is more heavily censored.

**No assay-identity features.** Assay ICC(1) is 0.466, so assay identity is highly
predictive — and therefore a shortcut that cannot transfer. On a held-out-assay split the
test assays are unseen by construction, so an assay-ID feature is unusable at inference.
Schoenmaker et al. (*JCIM* 2025) instead encode assay *descriptions*: log MAD between
assays is 0.83 against 0.66 within, and BioBERT description embeddings moved R² from 0.67
to 0.69. That is a small gain for substantial complexity. **Deferred, not rejected** —
worth trying only after the baseline is established, and only as assay-*describing*
features.

**Never a pooled headline number.** `PRIOR_ART.md` §2 adds a reason beyond the regime
mismatch: the GSK, Novartis and St. Jude deposits in our pull are *hit sets*, near-100%
active by construction, so their pChEMBL values are biased high. Our 17.6% is an artefact
of pooling hit-enriched deposits with a confirmatory screen, not a hit rate. MAIP's own
score-blind control came in at 0.67%.

## What we are measuring against

| Comparator | Number | Caveat |
|---|---|---|
| Majority-class dummy | — | the floor, reported always |
| Label-noise ceiling | from pooled replicate SD 0.4533 | a perfect model cannot reach 1.0 |
| MAIP consensus | external AUC 0.71 / 0.78 / 0.80; EF1% 2.5–16.8 | black-box scorer, partly in-sample on our data, AUC only |
| MAIP prospective | 4.65% hit rate vs 0.67% random (~7×) | the number this field respects |
| MalariaFlow FP-GNN | AUROC 0.900 | **split protocol unknown — not yet a valid target** |
| DeepMalaria | prospective AUROC 0.69 (RF-ECFP4 0.51) | the honest OOD floor |
| Phase 1 of this project | AUC 0.808, random split | superseded; at the *bottom* of the literature's random-split range |

**Not a comparator:** Kore et al.'s AUROC 0.973. It deletes the 0.2–5 µM band — precisely
the borderline molecules that make this hard — and then splits randomly.

## Consequences

- Build the XGBoost/LightGBM baseline on `dse.features.descriptors` and evaluate it under
  `EVALUATION_PROTOCOL.md`, cluster bootstrap included.
- The featuriser costs ~40 min for the curated task and ~3 h for the full pool; the matrix
  is 2.27 GB at 250k rows in float32. Acceptable on Kaggle's 9-hour CPU limit, but it must
  be cached, not recomputed per protocol.
- An FP-GNN-style hybrid is the stretch goal, and the thing to beat is FP-GNN's 0.900 once
  we know its split.
- If the hybrid does not beat the trees on our splits, that is a **publishable result**
  consistent with eight prior sources, not a failure.

## Revisit this if

MalariaFlow's split protocol turns out to be scaffold or harder *and* 0.900 is well above
our tree baseline; or the similarity-distance analysis shows tree performance collapsing
with distance from training, as Guo et al. report; or a future pull pushes censoring above
roughly 35%.
