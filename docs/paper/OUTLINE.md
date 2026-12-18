# One arrow, two prey: the paper and the FYP report as one artifact

The FYP report and the journal paper are **the same work at two lengths**. Nothing is
written twice. Every row below names the repo artifact that is the evidence, so neither
document ever contains a number that is not reproducible from this repository.

**Target venue:** *Journal of Cheminformatics* (gold OA, BMC; publishes exactly this genre
— Landrum & Riniker's noise papers, Papyrus, SIMPD and the UMAP-split paper are all there,
so the reviewers will be the right ones). **Faster route:** a NeurIPS AI4Science or ICLR
MLDD workshop paper from the same text.

**Working title:** *Two regimes in one dataset: the ordinal cost of pooling
high-throughput and literature potency data in public antimalarial bioactivity.*

## The claim, in one paragraph

The standard *P. falciparum* pull from ChEMBL — used at essentially this exact size by at
least one published deep-learning platform — is not one dataset. 73.7% of its records come
from a single qHTS campaign measuring one mechanism (apicoplast "delayed death"), 79.2% of
its molecules appear only there, and 0.6% bridge the two regimes. On the molecules that do
bridge, the *magnitude* of disagreement is unremarkable — indistinguishable from ordinary
uncurated ChEMBL inter-assay noise — but the *ranking* collapses (Kendall tau 0.398) and
the binary labels at a 1 µM cut agree only 73.1%, with a 3.3:1 asymmetry in the direction
the mechanism predicts. Virtual screening is a ranking task at a threshold, so a pooled
model is reporting a weighted average of two incomparable quantities.

## Section map

| Paper section | FYP chapter | Evidence in this repo | Status |
|---|---|---|---|
| Abstract | Abstract | — | after results |
| Background | Ch. 1 Introduction + Ch. 2 Literature Review | `PRIOR_ART.md`, `LITERATURE_GRAPH.md` | **done** |
| Methods — data & recovery | Ch. 3 Methodology | `src/dse/ingest/`, `FINDINGS_PHASE2.md` §2b | **done** |
| Methods — regime separation | Ch. 3 | `src/dse/ingest/regimes.py`, §2c/§2d | **done** |
| Methods — features & models | Ch. 4 Implementation | `src/dse/features/descriptors.py`, `adr/ADR-001` | **done** |
| Methods — evaluation protocol | Ch. 3 | `EVALUATION_PROTOCOL.md`, `src/dse/eval/` | **done** |
| Results — dataset composition | Ch. 5 Results | §2c, §2d tables | **done** |
| Results — cost of pooling | Ch. 5 | `compare_regimes` on the full pull | **done** |
| Results — model performance | Ch. 5 | Kaggle kernel `results.json` | **running** |
| Results — interval widening | Ch. 6 Evaluation | measured 7.2x | **done** |
| Discussion | Ch. 6 | — | needs results |
| Limitations | Ch. 6 | the four open items below | **done** |
| Conclusions | Ch. 7 | — | last |
| Availability | Appendix | public repo, pinned commit, CI | **done** |

## Figures and tables, planned

1. **Fig 1** — record and molecule composition by regime; the 73.7% / 79.2% / 0.6% picture.
   *Data: `regime_summary`.* The paper's whole argument in one panel.
2. **Fig 2** — scatter of curated vs screen pChEMBL on the 1,442 bridging molecules, with
   the 1 µM quadrants marked, so the asymmetry is visible rather than tabulated.
   *Data: `compare_regimes`.*
3. **Table 1** — our disagreement statistics beside the matched-pairs 2025 benchmark. This
   is the table that makes the honest point: magnitudes typical, ranking not.
4. **Fig 3** — train-to-test nearest-neighbour similarity per split protocol, which shows
   what each protocol actually tests. *Data: kernel `results.json`.*
5. **Table 2** — model results per task and protocol, AP with prevalence, cluster-bootstrap
   intervals with `n_clusters`.
6. **Fig 4** — row-level vs cluster-level bootstrap intervals, the 7.2x widening.

## What must happen before submission

Four items, in priority order. Each is a measurement or a retrieval, not an opinion.

1. **Read MalariaFlow's split protocol.** Free at
   `https://papers.ssrn.com/sol3/papers.cfm?abstract_id=4828120` — the authors' own
   preprint; it needs a human to clear the bot check. Determines whether their 0.900 is a
   target or a footnote, and whether they already separate regimes.
2. **Determine whether Papyrus separates screening from literature regimes.** Toolkit is
   public (`OlivierBeq/Papyrus-scripts`). Answerable by measurement. If it does not, a
   60-million-point benchmark used by 105 papers shares the defect and this paper gets
   substantially more important.
3. **Reconcile the pairing count.** `compare_regimes` reports 1,442 bridging molecules; an
   independent reconstruction gave 169. Contribution 2 rests on that number, so the
   discrepancy must be explained, not noted. **This is a debt, not a task.**
4. **Confidence intervals on our own agreement statistics.** 1,442 molecules is a modest
   sample and the central claim depends on it. The cluster bootstrap applies to our numbers
   too — it would be indefensible to demand it of others and skip it here.

## Objections we must answer in the text, not hope nobody raises

- **"Matched pairs showed assay offsets cancel, so pooling is fine."** They cancel in a
  *paired difference*. A classifier at a fixed threshold consumes absolute labels, where a
  systematic offset moves molecules across the boundary. Different task, compatible results.
  Also: they compare same-type assays within curated literature; we compare two
  mechanistically different regimes.
- **"Your disagreement magnitudes are just normal ChEMBL noise."** Correct, and we say so
  ourselves. The finding is ordinal and asymmetric, not magnitudinal.
- **"Why not use an established benchmark?"** Open item 2. Must be answered with a
  measurement.
- **"1,442 molecules is a small sample."** Open item 4.
- **"This is one organism and one database."** Conceded in Limitations. The mechanism —
  a dominant single-mechanism screening campaign silently pooled with curated literature —
  is general, and we say that it is a hypothesis for other targets rather than a result.

## Authorship and scope

Group 16, ITU Lahore. The FYP report is the long form and carries full implementation
detail, the testing strategy (boundary, FSM, Markov, data-flow coverage) and the CI/CD
engineering. The paper carries only what is needed for the claim. **The testing and
infrastructure work belongs in the FYP report and in `Availability`, not in the paper's
Methods** — it is what makes the numbers trustworthy, not what makes them novel.
