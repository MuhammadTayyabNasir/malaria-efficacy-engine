# Prior art: is the geospatial novelty claim already occupied?

*Searched 23 December 2026. This document resolves the open question left by
[`EPIDEMIOLOGY_JOIN.md`](EPIDEMIOLOGY_JOIN.md), which stated: "This novelty claim is not
yet verified and must not be asserted until it is."*

Everything below was retrieved this session. Nothing is filled in from recollection.
Where only an abstract was read, that is marked. Where a source could not be read at
all, it is listed in the final section rather than described.

---

## The claim as tested

> Predicting, for a given antimalarial compound, whether it will fail in a specific
> region and year, by combining the compound's **structure** with that region's recorded
> **resistance history** — including for compounds never tested in that region, via the
> resistance mechanism their structure implies.

The claim has two halves that must both be present for a paper to *occupy* it:

- **the molecule half** — a chemical structure is an input, and an arbitrary structure
  (not just one of a fixed list of deployed drugs) can be fed in;
- **the geography-and-time half** — the output is resolved by region *and* by year.

A paper with one half and not the other is **adjacent**, however good it is.

## How the search was run

Europe PMC's REST API was used for most retrieval, because PMC's web pages and medRxiv
both served bot-challenge or 403 responses to direct fetching; the API returns the same
abstracts without a challenge. Web search was used in parallel to catch preprints and
code that Europe PMC does not index (ChemRxiv, arXiv, GitHub, Zenodo).

Framings searched, as the task specified, because this claim sits between fields with
different vocabularies:

| Field | Terms used |
|---|---|
| Cheminformatics | `cross-resistance` + `machine learning`/`QSAR`/`fingerprint`; `resistance-aware`; `collateral sensitivity`; `resistance liability` |
| Malaria epidemiology | `spatiotemporal` + `antimalarial resistance`; `pfkelch13`/`k13`/`pfcrt` prevalence modelling; `Malaria Atlas Project`; author search on `Flegg JA` (the main geostatistical group) |
| Health policy | `first-line therapy`, `drug prioritisation`, `treatment policy`, `multiple first-line therapies`, `decision support` |
| Code | GitHub / Zenodo / Papers-with-Code for released models |

WWARN/IDDO and the Malaria Atlas Project were checked explicitly, as instructed. They
are indeed where almost all of the adjacent work comes from — the IDDO-affiliated
geostatistical series is the densest cluster found.

---

## Every paper examined

Bucket 1 = occupies the claim · Bucket 2 = adjacent · Bucket 3 = not relevant.
"Read" says whether the full text or only the abstract was read.

### The epidemiology half — resistance over space and time

| Paper | Venue, year | Read | Bucket | Reason |
|---|---|---|---|---|
| Flegg et al., *Spatio-temporal spread of artemisinin resistance in Southeast Asia* | PLoS Comput Biol, 2024 | abstract | **2** | Has geography and time at fine resolution, from WWARN K13 data via a Bayesian geostatistical model. Takes **no molecule as input**: the unit is a mutation's prevalence, not a compound. |
| Foo & Flegg, *A spatio-temporal model of multi-marker antimalarial resistance* | J R Soc Interface, 2024 | abstract | **2** | Latent multinomial Gaussian process over *haplotypes* rather than single markers — methodologically the most sophisticated of the series. Still marker-in, marker-out; no structure. |
| Flegg et al., *Spatiotemporal spread of P. falciparum mutations for resistance to sulfadoxine-pyrimethamine across Africa, 1990–2020* | PLoS Comput Biol, 2022 | abstract | **2** | Continuous prevalence surfaces for `pfdhps` markers, 1990–2020, with Bayesian uncertainty. Thirty years of space-time resolution and no compound input. |
| Harrison et al., *Estimating the changing prevalence of molecular markers of artemisinin partial resistance … in Sub-Saharan Africa* | medRxiv **preprint**, 2026 | abstract | **2** | Ten spatiotemporal models of K13 and partner-drug markers; estimates 5.8% of 2026 cases affected by an ART-R marker. Explicitly frames itself as extrapolating *marker prevalence* to unobserved space and time — the epi half, stated almost exactly. No molecule input. |
| Wernsman Young et al., *Mapping the prevalence of molecular markers of P. falciparum artemisinin partial resistance in Africa* | medRxiv **preprint**, 2025 | abstract | **2** | 3,806 surveys, 182,071 samples, spatial-temporal Gaussian process over k13 / mdr1 86Y / crt 76T. The largest harmonised resistance dataset found. Marker-level, not compound-level. |
| Gupta et al., *Model-guided geospatial surveillance system for antimalarial drug resistance* | PLOS Glob Public Health, 2026 | abstract | **2** | India; geostatistical marker maps feeding an RShiny dashboard that picks **surveillance sites**. Decision support, but the decision is where to sample, not which drug to use. |
| Grist, Flegg et al., *Optimal health and disease management using spatial uncertainty …* | Int J Health Geogr, 2016 | abstract | **2** | "Smart surveillance": uses the geostatistical model's own uncertainty map to choose the next sampling sites. Same shape as above, eight years earlier. |
| Billows et al., *Global-scale population genetic analysis of P. falciparum identifies region-specific patterns of … adaptation* | Nat Commun, 2026 | abstract | **2** | 17,565 isolates, 39 countries; identifies region-specific selection at resistance loci. Genomes in, regions out — no drug structure, no forward prediction by year. |
| Andrew et al., *Spatiotemporal antimalarial drug resistance saturation … western Kenya during a pilot MFT study* | Sci Rep, 2026 | abstract | **2** | Measures marker change under an actual multiple-first-line-therapy rollout. Observational, three sites — the kind of record a Layer 4 model would be validated against, not a model. |

### Treatment failure by place and time — the nearest on the epidemiology side

| Paper | Venue, year | Read | Bucket | Reason |
|---|---|---|---|---|
| **Watson et al., *Risk of selection and timelines for the continued spread of artemisinin and partner drug resistance in Africa*** | medRxiv **preprint**, 2024 | abstract | **2 (nearest)** | This is the closest published thing to the geography half of the claim's *output*. Combines WHO + WWARN + MalariaGEN Pf7k with a mathematical model to predict, **per malaria-endemic country**, ART-R prevalence and **mean treatment failure (30.74% across Africa by 2060)**, naming 16 countries to prioritise. It predicts drug failure by region and year. It takes **no chemical structure**, and its drug set is the ACTs already deployed. |
| Nguyen et al., *Slowing the spread of treatment failure to ACTs in Uganda* | medRxiv **preprint**, 2025 | abstract | **2** | Uganda-calibrated individual-based model; evaluates 53 deployment strategies and projects treatment-failure reduction (e.g. 34.7–38.3% for AL→ASAQ) to 2031. Region- and year-resolved failure for **named existing drugs** chosen from a menu. Cannot accept a new molecule. |
| *Modeling to guide drug policy response to artemisinin-resistant malaria in Rwanda* | Nat Med, 2023 | **not read** | — | Login-gated; Europe PMC returned no abstract. Described in the section on what could not be checked. |

### The molecule half — structure and resistance, without geography

| Paper | Venue, year | Read | Bucket | Reason |
|---|---|---|---|---|
| **Hocart et al., *4-aminoquinolines active against chloroquine-resistant P. falciparum: basis of antiparasite activity and QSAR analyses*** | Antimicrob Agents Chemother, 2011 | abstract | **2 (nearest)** | The chemistry half, almost literally. 108 4-aminoquinolines; identifies four structural features shared by every compound active against **both** CQ-susceptible and CQ-resistant strains, plus a side-chain-length rule. This *is* "predict from structure whether a chloroquine-like compound escapes chloroquine resistance" — but against lab strains, with **no geography and no year**. |
| Luth et al., *Systematic in vitro evolution in P. falciparum reveals key determinants of drug resistance* | Science, 2024 | abstract | **2** | 724 clones selected against **118 compounds**; 1,448 variants in 128 recurrently mutated genes; concludes the dataset "reveals mutation features that predict drug resistance". The best available compound→resistance-mechanism ground truth, and so the natural training set for this project's Layer 2. Mutation-feature based, not structure-based, and no geography. |
| Cowell et al., *Mapping the malaria parasite druggable genome by using in vitro evolution and chemogenomics* | Science, 2018 | abstract | **2** | Predecessor of the above: 262 resistant parasites, 37 compounds, 83 resistance-associated genes. Same shape, smaller. |
| Ashdown et al., *A machine learning approach to define antimalarial drug action from heterogeneous cell-based screens* | Sci Adv, 2020 | abstract | **2** | Semi-supervised ML clusters drug-induced parasite morphology **by mechanism of action**, and motivates itself by cross-resistance. Input is imaging, not structure; no geography. Closest existing answer to "which mechanism does this compound act through". |
| Cui, *Predicting Plasmodium drug resistance through in vitro evolution* | Trends Parasitol, 2025 | abstract | **2** | A commentary on Luth et al. Confirms the framing — "resistibility" of a compound is predicted by **experiment**, not by a model over structure. |
| Wang et al., *Toward Distributed Robustness in Resistance-Aware Lead Optimization* (ResistAgent) | J Med Chem, 2026 | abstract | **2** | The only true "resistance-aware" design agent found. Redistributes a molecule's predicted binding away from mutable contacts, benchmarked on EGFR / HIV-RT / ABL1. Structure in, resistance-robustness out — and no epidemiology whatsoever, nor malaria. |
| Riemenschneider et al., *Exploiting HIV-1 … cross-resistance information for improved drug resistance prediction* | BioData Min, 2016 | abstract | **2** | Multi-label classification explicitly exploits cross-resistance to predict resistance to drugs "that have not yet been applied". That is the project's inheritance idea — but the input is a **viral sequence**, not a compound structure, and there is no geography. |

### Adjacent in other diseases — region-specific drug choice without chemistry

| Paper | Venue, year | Read | Bucket | Reason |
|---|---|---|---|---|
| Corbin et al., *Personalized antibiograms for machine learning driven antibiotic selection* | Commun Med, 2022 | abstract | **2** | Predicts, per infection, which antibiotic will work, using local EHR resistance history; 85.9% / 90.4% coverage at two sites. The "will this drug work here" question answered for real — from **patient and site data**, with the drug as a categorical label, never as a structure. |

### Not relevant

| Paper | Venue, year | Read | Bucket | Reason |
|---|---|---|---|---|
| Bosc et al. (MLSyPred©), *Antimalarial drug combination predictions* | — , 2024 | abstract via search result only | **3** | Predicts **synergy between combinations**, not failure by place. |
| Assorted antiplasmodial QSAR (Hocart 2011 aside): 1,3,5-triazines, quinolines, β-haematin virtual screening, artemisinin-chalcones, clotrimazole pharmacophores | various, 2011–2026 | titles + venue only | **3** | Molecular activity prediction — the saturated problem the project has already excluded. Listed to show the search reached them, not assessed individually. |
| TB / HIV / hepatitis-C treatment-failure ML; AMR genomic prediction reviews; antibiogram forecasting (arXiv) | various | titles + venue only | **3** | Different diseases and no chemical input; included only to confirm the method space exists. |

---

## Verdict

**The claim is open in its exact form, but only because of its molecule half — and the
half that makes it useful is substantially occupied.**

In one sentence, as asked: *no published work predicts region-and-year antimalarial
failure from a compound's chemical structure, so the claim is not occupied; but the
region-and-year failure prediction itself is already delivered for the drugs that are
actually deployed, so the unoccupied part is precisely the part with no deployment
record to validate against.*

The two halves are each mature:

- The epidemiology half is a crowded, well-funded, methodologically advanced field —
  the IDDO/WWARN-affiliated geostatistical series spans 2016 to 2026 and has moved from
  single markers to haplotypes to continent-scale Gaussian processes.
- The chemistry half has existed since at least 2011 for exactly this drug class: Hocart
  et al. already give structural rules for which 4-aminoquinolines escape chloroquine
  resistance.

Nobody has joined them. That is a real gap. Whether it is a gap *worth filling* is the
question a supervisor will ask next, and it should be answered honestly rather than
assumed — see the risk noted at the end of the next section.

## The nearest work, and exactly what this project would have to do that it does not

Two papers are nearest, one per half.

**Nearest on the epidemiology side: Watson et al. 2024 (medRxiv preprint).** It predicts
treatment failure by country and by year across Africa, out to 2060, from WHO, WWARN and
MalariaGEN data.

> **What this project must do that Watson et al. do not:** accept a compound that has
> never been deployed anywhere. Their unit of analysis is a hand-curated
> (deployed drug, resistance marker) pair, so the drug menu is fixed at the ACTs in
> current use; a molecule with no deployment history has no row in their model. This
> project's Layer 2 — structure → resistance mechanism — is exactly the component that
> turns an arbitrary SMILES string into such a row, and it is the only part of the
> four-layer design with no counterpart in their work.

**Nearest on the chemistry side: Hocart et al. 2011 (Antimicrob Agents Chemother).** It
predicts from structure whether a 4-aminoquinoline retains activity against
chloroquine-resistant parasites.

> **What this project must do that Hocart et al. do not:** attach that structural
> judgement to a place and a date. Their resistant/susceptible distinction is a property
> of a **laboratory strain**; it has no region and no year, so it cannot say whether a
> compound will fail in Uganda in 2026 rather than in a flask. The move this project
> claims is to treat the *mechanism* as the join key between a structure and a region's
> recorded marker prevalence — which is possible only because the marker maps
> (Flegg/Harrison/Wernsman Young) and the compound→mechanism data (Luth et al.) now both
> exist, and neither existed in 2011.

Stated as one sentence for a paper's introduction:

> Geostatistical models predict where and when an **already-deployed** antimalarial will
> fail, and structure–activity models predict whether a molecule escapes resistance **in
> a laboratory strain**; no published work connects the two, so no existing method can
> say whether an untested compound will fail in a given region and year.

**The risk this creates, stated plainly.** The gap may be open partly because it is hard
to validate. A compound that has never been deployed has, by definition, no recorded
treatment failure anywhere, so the novel predictions are the ones that cannot be scored.
The honest validation is the back-test the design already proposes — hold out
region-years of *known* drugs' recorded failure and predict them from earlier context
and from structure alone, with the drug's identity hidden from the model — and the
project should claim only what that test can support. Separately, the practical ceiling
on Layer 2 is now visible and it is low: **Luth et al. provide 118 compounds** with
mapped resistance determinants, which is the real size of the structure→mechanism
training set. That number belongs in the roadmap.

**The framework pivot survives either way.** Even on the most pessimistic reading — that
the join is open only because it is awkward — the contribution that remains is the one
the pivot was for: a reproducible framework in which the chemistry layer, the mechanism
layer and the epidemiology layer are separate, testable components with an enforced rule
against leakage between them.

*Qualified 31 December 2026.* This sentence read "a reproducible, **disease-agnostic**
framework". The word is not retracted as an aim and is withdrawn as a present-tense claim:
disease-agnosticism is machine-checked for `src/dse/pipeline/` alone, a second disease
(tuberculosis) has reached Layer 1 and no further, and 15 of the 41 files under `src/dse/`
carry malaria's vocabulary. [`SCOPE.md`](SCOPE.md) §1–§2 has the counts. The separability
claim in this sentence is unaffected and stands. Nothing found in this search offers
that; every adjacent paper is a bespoke model for one marker set or one drug class.

## What could not be checked, and why

1. **Nature Medicine, *Modeling to guide drug policy response to artemisinin-resistant
   malaria in Rwanda* (2023).** The publisher's page redirects to an identity-provider
   login and Europe PMC holds no abstract for it. Only the title, venue and year are
   confirmed. Web-search results describe it as a spatially coupled individual-based
   simulation evaluating 26 policy options, which would place it with Nguyen et al. in
   bucket 2, but **that description was not read from the paper and is not asserted
   here.** It should be obtained through the university library before any claim rests
   on it.
2. **medRxiv and PMC direct fetching.** Both returned 403 / reCAPTCHA to the fetching
   tool. Abstracts were obtained through the Europe PMC API instead, which is why
   several entries above are marked "abstract" — full texts were not read for any of
   the preprints.
3. **ChemRxiv and arXiv were searched only through general web search,** not through
   their own APIs. A relevant cheminformatics preprint on those servers could have been
   missed. One ChemRxiv item surfaced (free-energy prediction of kinase-inhibitor
   resistance mutations, 2024) and is structure-based with no geography; its abstract
   was not retrieved directly and it is not tabled.
4. **Conference proceedings were not searched systematically.** Europe PMC indexes few.
   ASTMH, MIM and ISNTD abstracts in particular were not covered, and a short
   conference abstract is the most likely place for an unpublished version of this idea
   to be hiding.
5. **Two code artefacts were found by title only and could not be verified:**
   `Malaria-Profiler` (reported to predict species, geographic source and resistance
   from whole-genome sequence) and a bioRxiv study on geographic heterogeneity in TB
   resistance prediction. Both appear to take parasite/bacterial genomes rather than
   compound structures as input, which would make them adjacent, but neither abstract
   was retrieved and neither is tabled.
6. **Gated data, not literature.** WWARN/IDDO's individual-patient records remain behind
   a Data Access Committee application, as recorded in
   [`EPIDEMIOLOGY_JOIN.md`](EPIDEMIOLOGY_JOIN.md). Work done *inside* IDDO on
   unpublished internal models would not appear in any of these searches.
7. **Patents were not searched systematically.** One surfaced incidentally — a US
   application on "dynamic surveillance of medication and antimicrobial resistance
   trends" with geography-specific efficacy rates. It was not read and its claims are
   unknown. If this project is ever written up as anything other than academic work,
   that search should be done properly.
