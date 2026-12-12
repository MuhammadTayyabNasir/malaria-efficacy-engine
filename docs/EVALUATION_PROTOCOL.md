# Evaluation protocol

Every choice here is backed by a retrieved citation or by an explicit derivation, and the
places where the literature is **divided** are marked as such rather than resolved by
preference. Where a decision rests on my own reasoning with no supporting source, it says
so. This document is binding: deciding metrics and splits *after* seeing results is one of
the indefensible practices listed at the end.

Dataset this applies to: *P. falciparum*, ChEMBL. Headline task is the **curated** regime,
56,219 molecules over 6,359 assays (before cleaning). See `FINDINGS_PHASE2.md` §2c for why the 215,813
screening molecules are a separate task and not part of this one.

---

## 1. Metrics

### Primary: average precision, reported with ROC-AUC

**Average precision**, computed with the step-wise estimator. Linear interpolation in
precision-recall space is incorrect (Davis & Goadrich, ICML 2006; Saito & Rehmsmeier,
PLOS ONE 2015). Always report alongside it the **prevalence of that fold**, because the AP
of a random ranker equals prevalence (Saito & Rehmsmeier) — an AP of 0.30 is excellent at
5% prevalence and worthless at 38%.

**ROC-AUC is reported too, not instead.** Two reasons:

- McDermott et al. (NeurIPS 2024, arXiv 2401.06091) specifically **refute the blanket
  claim** that AUPRC is superior under imbalance — they found 424 papers asserting it, 167
  with no citation at all. AUROC weights all ranking errors equally; AUPRC weights errors
  in the high-score region more. Neither is universally better. They recommend reporting
  both.
- ROC-AUC is prevalence-insensitive (Saito & Rehmsmeier demonstrate ROC curves unchanged
  between balanced and 1:10 simulations while PR curves moved markedly). Prevalence will
  differ between our folds and protocols, so we need one metric that is comparable across
  them and one that is sensitive to the operating regime.

What makes AUPRC the *primary* one here is narrower and better evidenced than "imbalance":
McDermott et al. recommend it precisely when false positives are costly and only
top-ranked candidates proceed, naming *"selecting candidate molecules from a fragment
library for drug development"*. That is this task.

**A correction to an earlier claim in this project.** Previous notes said AUC "flatters a
model that predicts almost nothing positive". That is too glib. The defensible version is
Deng et al. (Nature Communications 14:6395, 2023): models at ROC-AUC ≈ 0.80 whose best
positive predictive value was below 0.25. ROC-AUC is not wrong; it is global, and a global
summary can be respectable while the top of the list — the only part anyone screens — is
mostly wrong.

**Do not compare raw AP across folds or protocols with different prevalence.** Report
AP and AP ÷ prevalence.

### Early recognition, at fractions declared in advance: 1% and 5%

- **Precision (hit rate) in the top 1% and top 5%**, with the absolute number of molecules
  selected. This is the number a chemist actually experiences.
- **TPR at fixed FPR of 1% and 5%** (Jain & Nicholls, JCAMD 2008), which removes the
  dependence on the active:inactive ratio that they criticise in enrichment.
- **Enrichment factor only with its cap stated.** *Derivation, not a citation:* EF at
  fraction *x* with prevalence *π* is bounded by min(1/*x*, 1/*π*). At 17.6% prevalence
  that is **5.68 for both EF1% and EF5%**, so EF has almost no dynamic range on this data
  and a "good" EF is close to the ceiling by construction. Precision@top-k carries the same
  information on an interpretable scale. EF is reported for comparability with prior work,
  not as a discriminating metric.
- **BEDROC and RIE are supplementary, in an appendix.** Three retrieved reasons: Zhao et
  al. (BMC Bioinformatics 2009) find BEDROC at α=20 the *least* statistically powerful
  metric they tested — overweighting early recognition costs power, their "seesaw effect";
  Ash & Hughes-Oliver (arXiv 1912.09526) show BEDROC overstating an early-enrichment gain
  that paired inference at a declared fraction found insignificant; and the commonly quoted
  0.5 "usefulness" threshold is far too stringent as a null — the 95% null threshold at
  α=20 is roughly 0.14–0.20 depending on the number of actives (Zhao et al.). If reported,
  BEDROC must carry its null threshold. RIE and BEDROC are perfectly linearly related
  (Zhao et al.), so reporting both adds nothing.

### Threshold metrics: secondary, and the threshold is never tuned on test

Report **MCC and balanced accuracy together**, with the confusion matrix and the fold
prevalence. Reporting both is deliberate: the literature is genuinely divided. Chicco &
Jurman (BMC Genomics 2020) prefer MCC over accuracy and F1 — F1 ignores true negatives and
changes when the class labels are swapped, and they give worked cases of accuracy 0.90 with
MCC −0.03. But Chicco, Tötsch & Jurman (BioData Mining 2021) show MCC is prevalence-
dependent while balanced accuracy measures distance from random guessing, so the two
"answer different questions", and MCC can be low under imbalance even when both TPR and
TNR are high. Neither subsumes the other.

**F1 and accuracy are not headline metrics** (Chicco & Jurman). The threshold is fixed on
training or validation data only.

### Calibration

Irrelevant to a pure ranking claim: ROC-AUC, AP and EF are invariant to any strictly
monotone recalibration (*my derivation; no citable source retrieved*). The moment a
probability is reported as a confidence, report calibration intercept, slope and a flexible
calibration curve (Van Calster et al., BMC Medicine 2019), and never recalibrate on the
test set. Expect calibration to degrade on the harder splits — Tossou et al. (JCIM 2024)
measured up to 40% degradation under distribution shift.

---

## 2. Uncertainty and model comparison

### Bootstrap must resample clusters, not molecules

**This corrects an error in this project's first implementation.** The measured assay
ICC(1) is **0.466**, so molecules sharing an assay are strongly correlated. A
molecule-level bootstrap treats them as independent and therefore produces intervals that
are **too narrow** — it would overstate our confidence by construction. Resample whole
clusters (assay, or scaffold/series group) whenever the test set contains correlated
molecules. Obuchowski (Biometrics 1997) extends AUC variance to clustered data and is the
only retrieved support for this; *I read only its software documentation, not the paper.*

**The size of the error, measured.** On a synthetic fixture with 20 assays of 50 molecules
each, where the assay mean drives the score and the class distributions overlap (true AUC
0.6945), the two bootstraps give:

| Bootstrap | 95% interval | Width |
|---|---|---|
| Row-level (molecules i.i.d.) | [0.6592, 0.7282] | 0.0690 |
| Cluster-level (assays) | [0.4331, 0.9310] | **0.4979** |

A **7.2× widening**. The naive interval would have reported AUC 0.69 ± 0.035 where the
honest answer is ± 0.25 — the difference between "this model beats the baseline" and "we
cannot tell from this test set". As a control, giving every molecule its own cluster
reproduces the row-level width to four decimal places (0.0690 against 0.0690), confirming
the two paths agree when the data really are independent. This fixture is deliberately more
clustered than our data, so 7.2× is an upper bound on the effect, not an estimate of it;
the point is the direction and the order of magnitude.

Percentile bootstrap, stratified (the `pROC` default), at least **10,000 replicates** — the
`pROC` case study notes 10,000 gives roughly the second significant digit. Skip resamples
that come out single-class rather than scoring them zero: a degenerate resample carries no
information about the model.

### DeLong's test: narrow scope, and we have already misused it once

Valid for: the difference between **two correlated ROC-AUCs on the same test set**, for
**non-nested** models (Robin et al., *pROC*, 2011; Demler, Pencina & D'Agostino, Statistics
in Medicine 2012).

Invalid for, and we will not use it for:

- **Different test sets.** Our four protocols have different test sets. An earlier
  write-up in this repo made exactly this comparison; it is meaningless.
- **Nested models fitted and tested on the same data** (Demler et al.): the null becomes a
  degenerate U-statistic and the test turns conservative — they report power 0.243 for
  DeLong against 0.927 for an F-test in one scenario.
- **Partial AUC, AP, EF or BEDROC** (`pROC` states DeLong cannot handle pAUC).
- **Clustered observations without cluster-aware variance**, which is our situation.

For everything else: paired cluster-level bootstrap on the same test set, the Zhao et al.
permutation test, or Ash & Hughes-Oliver's paired inference for enrichment at pre-declared
fractions with Benjamini–Hochberg correction across the fractions tested.

### One split is not a result

Ash et al. (JCIM 65:9398, 2025 — the Polaris method-comparison protocol) state that method
comparison must not rest on a single replicate, and recommend **5×5 repeated
cross-validation** (25 samples) with repeated-measures ANOVA followed by Tukey HSD, plus
**effect sizes with confidence intervals**, not p-values alone. Their stated size guidance
covers 500–100,000 compounds; *the curated task at 56,219 is inside that range, the pooled
set at 249,888 is outside it and the paper's guidance for larger sets was not retrieved.*

They also require folds of "roughly equally sized groups" with similar target
distributions — a requirement our degenerate protocol fails (§3).

**At this sample size, statistical significance is nearly free.** Report the difference with
its interval and argue practical significance. Include a **null model as a floor** and a
**label-noise ceiling** (Ash et al.): with a pooled replicate SD of 0.4533 log units, a
perfect model cannot reach AUC 1.0, and the achievable maximum is the honest comparator.

---

## 3. Splits

| Protocol | Status | Why |
|---|---|---|
| Random | **Leakage reference only** | Landrum et al. (SIMPD, J. Cheminform. 2023) found random splits of 99 ChEMBL Ki datasets gave AUC > 0.8 for the vast majority, calling them "too easy", and overoptimistic against real temporal splits on 138 industrial datasets |
| Bemis-Murcko scaffold | **Reported** | Standard; Yang et al. (arXiv 1904.01561) find scaffold performance on average closer to chronological than random, though "noisy" |
| Assay-grouped | **Reported** | ICC(1) = 0.466 means assay identity carries nearly half the label variance; ignoring it leaks laboratory provenance |
| Scaffold + assay | **Appendix, descriptive only** | Degenerate here — see below |

Report for **each** protocol the train-to-test nearest-neighbour similarity distribution
(Tossou et al. 2024; SIMPD use distance distributions this way), so the reader can see how
hard each split actually is rather than trusting its name.

**Report our own random-minus-scaffold gap with paired intervals.** There is no
authoritative published number for the optimism gap — retrieved figures are not mutually
comparable (a hit-rate collapse in Guo et al., arXiv 2406.00873; a median +87% error
inflation in Zheng et al., arXiv 2607.10729, which is regression on ADMET; SIMPD's
qualitative ordering). Citing a number from the literature here would be indefensible;
measuring our own is the contribution.

**Scaffold splitting is not a clean bill of health.** Guo et al. (preprint) show molecules
with different scaffolds are often highly similar, and report hit rate falling from ~80%
under a scaffold split to 0% under a UMAP-cluster split on one NCI-60 dataset, with
scaffold and Butina splits both selecting the *wrong* model. That is a single data family
and the UMAP split is itself contested, so it is a caution, not a verdict. Assay-grouped
splitting likewise does not prevent chemical-series overlap.

*My suggestion, not a literature requirement:* add a similarity-based protocol (Lo-Hi,
Steshin NeurIPS 2023; or DataSAIL, Joeres et al., Nature Communications 2025) as a
sensitivity check. DataSAIL is relevant on its own terms — it shows leakage-reduced
splitting is NP-hard, and warns that unstratified similarity splits can be imbalanced in
the response and so give *overly pessimistic* estimates.

**A true time split is not available.** SIMPD notes ChEMBL publication dates lack the
design link between early and late compounds. A document-year split may be reported only
as a labelled *pseudo-temporal sensitivity check*.

### The degenerate scaffold+assay protocol

One connected component holds **73.1%** of molecules — it is the screening campaign
(§2c). No retrieved source gives guidance for reporting such a protocol. What is on record:
Yang et al.'s standard scaffold split *also* assigns oversized bins to training, so the
pattern itself is conventional; but Ash et al. require roughly equal groups and similar
target distributions for their repeated-CV inference, which this fails.

*Recommendation, reasoning not citation:* appendix only, labelled **descriptive**. Never a
headline, never used for model ranking or significance tests. State the held-out size,
scaffold and assay counts, prevalence, and that the held-out set is a **leftover of small
components**, not a deliberately constructed out-of-distribution set. Do not call it the
hardest or most realistic split.

---

## 4. Borderline labels

18% of molecules lie within one pooled replicate SD (0.4533 log units) of the pChEMBL 6.0
cut, so a share of labels is genuinely uncertain.

**The headline is reported on all labels.** Then a **pre-declared sensitivity analysis**
excluding test molecules within 1 SD of the threshold, stating how many were removed, how
many were positives, and the change in each metric.

The excluded-set number is **never** the main result. Mervin et al. (J. Cheminform. 2021)
state that removing near-threshold edge cases discards valuable minority-class instances
and is "not common practice" for highly imbalanced data; they instead convert labels to
probabilities with a normal CDF around the threshold (σ = 0.3 in their example). No
standard rule for test-set buffer exclusion was found — **practice is divided**, which is
exactly why the exclusion is declared in advance and reported as a sensitivity analysis.

A label-noise ceiling can be simulated by resampling labels from a normal distribution with
that SD, giving the maximum achievable metric (Mervin's CDF approach; Ash et al. on the
upper limit).

---

## 5. Indefensible — do not do these

1. Reporting a random split, or only a random split, as the generalisation estimate.
2. Reporting ROC-AUC alone, or accuracy or F1 as a headline, at this prevalence.
3. Comparing raw AP or MCC across folds or protocols of different prevalence without
   stating the baseline.
4. Computing EF without its cap, or choosing BEDROC's α or the early fraction after seeing
   results.
5. Tuning the threshold, hyperparameters, or model choice on the test fold.
6. DeLong for AP/EF/BEDROC/pAUC, on nested models, or on clustered molecules without
   cluster-aware variance.
7. Claiming one model beats another from a single split, a single seed, or a
   molecule-level bootstrap on assay-clustered data.
8. Calling a p-value on ~250k molecules practical significance.
9. Presenting the degenerate scaffold+assay result as a headline or "hardest" split
   without disclosing the 73.1% training component.
10. Silently dropping near-threshold molecules from the test set.
11. Quoting an optimism gap from the literature instead of measuring ours.
12. Reporting any pooled curated+screening number as "antimalarial efficacy" (§2c).

---

## 6. What could not be verified

Recorded so no one treats these as firmer than they are. Truchon & Bayly (2007) is
paywalled — BEDROC's parameters here come from Zhao et al. and Liu et al. (2019) as
secondary sources. Sheridan (JCIM 2013) on time-split CV: abstract only, no numbers. Davis
& Goadrich (2006): abstract only. DeLong (1988) itself was not retrieved; its independence
assumption comes from `pROC` and the Obuchowski extension. Obuchowski (1997): software
documentation only. Ash et al.'s guidance above 100,000 compounds: not found. A citable
source for the monotone-invariance of rank metrics: not found. Several 2026 items (Zheng;
Seal et al.) are preprints whose peer-review status is unconfirmed, and Seal et al.'s five
recommendations could not be retrieved at all.
