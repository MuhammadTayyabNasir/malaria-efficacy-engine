# Citation-graph review and novelty assessment

A second literature pass, done through citation graphs rather than keyword search, aimed at
one question: **has anyone already published what we are claiming?** The answer is mostly
no, but one 2025 paper lands squarely on our central measurement and both supports and
challenges it. That paper is the most important thing in this document.

## Method, and what was not used

Worked: **OpenAlex** (`api.openalex.org`) for citation graphs and open-access locations,
**Semantic Scholar Graph API** for forward and backward citations, **Europe PMC REST** for
full text and abstracts, **arXiv API** for preprints, **GitHub search API** for companion
code.

Did not work or was not used:

- **Google Scholar** has no API and blocks automated access. OpenAlex and Semantic Scholar
  index the same corpus *and* expose the citation edges Scholar only renders as a link, so
  they are strictly better for this purpose.
- **Sci-Hub was not used.** It distributes paywalled papers without the publishers'
  authorization. Where a paper is paywalled this document says so and names a legitimate
  route instead.
- **ChemRxiv's public API returned 403** to automated requests. Its contents are therefore
  not covered here, which is a real gap in the preprint sweep.
- **SSRN is behind a bot wall** and no attempt was made to defeat it.

## MalariaFlow: access, and who has built on it

**There is a legal open-access copy.** OpenAlex reports MalariaFlow as green OA, and the
single OA location is the authors' own SSRN preprint:

> `https://papers.ssrn.com/sol3/papers.cfm?abstract_id=4828120` (DOI 10.2139/ssrn.4828120)

Automated fetching hits SSRN's bot check, but **it opens normally for a person**. This is
the cheapest route to the split protocol — the highest-value unknown in this project — and
it needs a human click, not institutional access.

**Its forward citations are reassuring.** 23 citing works, and essentially all of them are
reviews, unrelated parasitology, or adjacent applications: antimalarial drug-repurposing
reviews, a *Cryptosporidium* screening workflow, natural-products and XAI reviews. **No
paper has built a competing model on that dataset**, and none re-examines its composition.
The dataset is published; the audit of it is not occupied.

Two citing works are worth retrieving when possible: *Foundation models for low-data drug
discovery: mining heterogeneous public and proprietary data in neglected diseases* (Expert
Opinion on Drug Discovery, 2026, paywalled — OpenAlex has no record of the DOI tried), and
*Harnessing antimalarial chemical space: the way forward* (2025, paywalled). Both are
topically adjacent to data heterogeneity in exactly our disease area.

## The paper that matters: matched pairs and inter-assay variability

**Matched pairs demonstrate robustness against inter-assay variability**, *J. Cheminform.*
2025, [PMC11748845](https://pmc.ncbi.nlm.nih.gov/articles/PMC11748845), DOI
10.1186/s13321-025-00956-y, gold OA.

It measures inter-assay agreement on ChEMBL directly. Its numbers, beside ours:

| Quantity | Their minimally curated | Their curated | **Ours, cross-regime** |
|---|---|---|---|
| Agreement within 0.3 pChEMBL | 44–46% | 66–79% | **46.0%** (i.e. 54.0% exceed) |
| Differences exceeding 1.0 pChEMBL | 12–15% | 6–8% | **14.5%** |

**Our cross-regime disagreement is statistically indistinguishable from their
within-literature, minimally-curated baseline.** That is a genuinely useful calibration: it
means the magnitude of our regime mismatch is ordinary ChEMBL noise, not something
exceptional. It also means **we must stop implying the magnitudes are alarming** — they are
average. The earlier observation in `FINDINGS_PHASE2.md` §2c that "magnitudes agree better
than published noise, rankings agree worse" survives, and this paper sharpens it: the
magnitudes are not better, they are *typical*, and the ranking collapse is the whole story.

**And it challenges our thesis, which we must engage rather than bury.** Their headline is
that potency *differences between matched pairs* vary less than individual measurements —
systematic assay offsets partially cancel in paired data. If offsets cancel for pairs, a
reviewer will reasonably ask why pooling is harmful for a model that effectively learns
relative structure-activity trends.

Our answer, and it has to be made explicitly in the paper: a **classification** model at a
fixed threshold does not consume paired differences. It consumes absolute labels. A
systematic +0.137 offset that cancels in a difference does **not** cancel when each
molecule is independently thresholded at pChEMBL 6.0 — it moves molecules across the
boundary, which is exactly what our 73.1% binary agreement and the asymmetric 297-vs-91
confusion measure. Their result and ours are compatible and apply to different tasks.
Theirs also compares assays of the *same type* within curated literature; ours compares two
*mechanistically different* regimes. Both distinctions must be stated, not assumed.

This paper is now a required citation, a required comparator, and the strongest single
objection to our framing. Better to find it now than in review.

## Papyrus: the "why didn't you just use this" question

**Papyrus**, *J. Cheminform.* 2023, [PMC9824924](https://pmc.ncbi.nlm.nih.gov/articles/PMC9824924),
105 citations, gold OA, with an official toolkit at `OlivierBeq/Papyrus-scripts` (29 stars).
Around 60 million datapoints from ChEMBL and ExCAPE-DB, "standardised and normalised in a
manner that is suitable for machine learning".

A reviewer will ask why we curated our own pull instead of using an established benchmark.
**We do not yet know whether Papyrus's curation separates screening from literature
regimes**, and that is a question we must answer before submitting, because there are only
two outcomes and both are informative: if it does separate them, we should use it and our
contribution narrows to the antimalarial-specific measurement; if it does not, then a
60-million-point benchmark used by 105 papers has the same latent defect, which makes our
finding considerably more important than a note about one organism.

**This is the single highest-value open task in the literature work**, and the toolkit is
public and installable, so it is answerable by measurement rather than reading.

## Corrections to earlier records in this repo

Two items `EVALUATION_PROTOCOL.md` recorded as unreviewed preprints are in fact
peer-reviewed, and should be cited as such:

- **Scaffold Splits Overestimate Virtual Screening Performance** — published, DOI
  10.1007/978-3-031-72359-9_5, **102 citations**. Recorded earlier as "Guo et al.,
  arXiv 2406.00873, preprint". Its hit-rate collapse finding carries more weight than we gave it.
- **UMAP-based clustering split for rigorous evaluation of AI models for virtual screening
  on cancer cell lines** — *J. Cheminform.* 2025, DOI 10.1186/s13321-025-01039-8, **72
  citations**, gold OA. Recorded earlier as a contested preprint method.

Also surfaced and worth citing: **Most Ligand-Based Classification Benchmarks Reward
Memorization Rather than Generalization** (*JCIM* 2018, **424 citations**), which is the
canonical statement of the leakage argument this project makes empirically, and **Fifteen
years of ChEMBL** (2025, 103 citations) for database context.

## Preprint sweep

The "assay heterogeneity" thread is active, but it is *modelling* heterogeneity rather than
*measuring the cost of pooling*:

- **Few-Shot Bioactivity Prediction with Meta-Learning under Assay Heterogeneity**
  (arXiv, 2026) — new, and must be read before we claim the heterogeneity angle is unworked.
- **Embracing assay heterogeneity with neural processes** (arXiv 2308.09086, 2023) — already
  in our records.

A targeted arXiv search for ChEMBL + high-throughput screening + pooling returned
**nothing**. ChemRxiv could not be searched (403), so that gap is unclosed.

## Companion code found

| Repo | Use to us |
|---|---|
| `OlivierBeq/Papyrus-scripts` (29*) | Official Papyrus toolkit — answers the regime-separation question above by measurement |
| `LindeSchoenmaker/itbadot` | By the author of the assay-description paper we cite; queries Papyrus and ChEMBL |
| `sanomics-lab/AttFPGNN-MAML` (7*) | Attention FP-GNN with meta-learning — closest available implementation of MalariaFlow's winning architecture family |

**No public MalariaFlow repository exists** — a GitHub repository search returns nothing
matching, confirming the earlier finding. Its models are reachable only through the authors'
web server, which makes independent verification of its 0.900 impossible for now and is
worth stating in our paper as a reproducibility limitation of the prior work.

No MAIP repository surfaced under that name either; MAIP's code was previously reported as
public (standardiser, ModifiedNB, Docker image) but its training data are proprietary, so it
remains usable only as a black-box scorer.

## Novelty verdict, claim by claim

| Our claim | Status after this pass |
|---|---|
| A large pooled antimalarial dataset | **Taken** — MalariaFlow, and Papyrus more generally |
| Per-phenotype antimalarial modelling | **Taken** — MalariaFlow |
| Magnitude of inter-assay disagreement in ChEMBL | **Taken, and now a comparator** — matched-pairs 2025 |
| **Ranking** collapse across regimes (Kendall tau 0.398) | **Open** — no paper found reporting rank correlation across assay regimes |
| **Binary label** agreement at a decision threshold (73.1%) | **Open** — matched-pairs reports agreement bands, not thresholded labels |
| **Mechanistically asymmetric** disagreement (297 vs 91) | **Open** — noise is treated as symmetric everywhere we looked |
| One campaign dominating a reused dataset (73.7% of records, 79.2% of molecules) | **Open** — nobody re-examines MalariaFlow's composition |
| Assay ICC(1) = 0.466 for antimalarial data | **Open** — no comparable figure found in this domain |
| 306,889 recoverable exact potencies ChEMBL leaves null | **Open** — corroborated by a ChEMBL 36 analysis, not published as a finding |
| Cluster-bootstrap interval widening (7.2x) | **Open as applied here**; the statistical method is Obuchowski 1997 and not ours |

The paper's contribution is therefore **not** the dataset and **not** the noise magnitude.
It is that the disagreement is *ordinal and asymmetric*, that it is driven by one
identifiable mechanism-specific campaign, and that the affected dataset is already in use.
That is a narrower claim than the proposal imagined and it is still unoccupied.
