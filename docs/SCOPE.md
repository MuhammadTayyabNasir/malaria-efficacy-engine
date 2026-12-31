# Scope

*Written 31 December 2026. What this framework covers, what it does not, and on what
evidence. Every number below was measured from the committed data or read out of the named
file; `tests/boundary/test_scope.py` re-measures the ones that come from `data/who/` on
every run, against the ledger in §8 of this document, so the two cannot drift apart.*

The supervisor asked for a **framework** rather than a malaria predictor, and this document
does not retract that. It states which part of the framework property is machine-checked,
which part is asserted, and which part has been demonstrated — because those are three
different things and the repository had been using one word for all three.

---

## 1. What is generic in the code, and how we know

`README.md` said `src/dse/` was "the generic engine — knows nothing about malaria". That
claim is **false as written and true of one subpackage**, and the difference is measurable.

Grepping `src/dse/**/*.py` for the disease's own vocabulary — `falciparum`, `malaria`,
`plasmodium`, `antimalarial`, the four marker genes, and the nine antimalarial drug names
the project uses — returns:

| Scope | Files with a hit | Hits |
|---|---:|---:|
| `src/dse/` as a whole | **15 of 41** | **153** |
| `src/dse/pipeline/` | **0 of 4** | **0** |

So the honest statement is the narrow one. **Layer 1's orchestration engine contains no
disease, and a test enforces it.** `tests/boundary/test_pipeline_config.py:90`
(`test_pipeline_contains_no_study_constants`) greps every file under `src/dse/pipeline/` for
`falciparum|Potency|pchembl|\b6.0\b` and fails the build on any hit. That is the whole of
what is machine-checked.

Everything else in `src/dse/` is malaria-coupled, and the coupling is not incidental:

- `src/dse/mechanism/knowledge_base.py` loads `data/knowledge/antimalarial_resistance.yaml`,
  whose schema is malaria's.
- `src/dse/decision/assemble.py` and `combine.py` speak in therapy components whose
  vocabulary is antimalarial.
- `src/dse/ingest/who_threats_map.py` reads two WHO malaria downloads and nothing else; it
  is the largest single concentration of the coupling (73 of the 153 hits are in
  `src/dse/ingest/`).

`docs/ARCHITECTURE_LAYERS.md` §4 already says this correctly, and says it first; this
section only adds the count.

**What the seam is, precisely.** A second disease is expressed as a `StudyConfig` in
`src/dse/studies/`, and `src/dse/studies/tuberculosis.py` is one. That seam held (§2). There
is no equivalent seam for Layers 2, 3 or 4: no second knowledge base, no second marker
schema, no second therapy vocabulary. Calling the four-layer system disease-agnostic on the
strength of a test that covers `src/dse/pipeline/` would be claiming for forty-one files
what has been checked in four.

---

## 2. What has actually been demonstrated

One disease, one species, and — since `feat/partner-drug-bound` — one **half** of one
therapy.

**The ingestion path generalises. The decision path has not been shown to.** Commit
`74359d6` added `src/dse/studies/tuberculosis.py`: a *Mycobacterium tuberculosis* study
differing from malaria in endpoint (MIC rather than IC50/EC50), threshold (pMIC 5.0 rather
than pChEMBL 6.0) and regime declaration. It needed no new field, no new plugin and no
widened interface, and it found two real transport bugs in `src/dse/ingest/chembl.py` in the
process. That is genuine evidence about Layer 1.

It is **not** evidence about Layers 2, 3 or 4, and the repository shows why:

- There is no `artifacts/tuberculosis/`. `artifacts/` holds `phase1`, `phase2` and
  `phase3` only, all malaria.
- Outside `src/dse/studies/tuberculosis.py`, the string `tuberculosis` appears in exactly
  one place in `src/` — a comment in `src/dse/ingest/chembl.py:103` crediting it with one of
  the bugs. There is no tuberculosis resistance knowledge base, no tuberculosis marker
  frequency, and no tuberculosis decision.

So the demonstrated claim is: *the Layer 1 configuration surface accepted a second disease
without an edit to the engine.* The undemonstrated claim is: *the mechanism, epidemiology
and decision layers accept one.* `docs/FRAMEWORK.md`'s "if step 1 alone is enough, the
framework claim is proven" is true of the Layer 1 framework property and is not true of the
four-layer one; it is qualified in place on that line.

---

## 3. What the back-test does and does not establish

`docs/BACKTEST_DESIGN.md` §8.5 is the authority on this and is not restated here. Two
things from it belong in a scope statement:

1. The permissible claim is about **one component of one therapy**, never about a therapy
   and never about "the framework". §8.5's own words: on arms treated with
   artemether-lumefantrine and artesunate-amodiaquine, `pfk13` frequency **alone** is
   indistinguishable from the pooled failure rate on held-out countries. The sentence "this
   framework was tested on artemether-lumefantrine" is on §8.5's forbidden list, because
   half of that therapy was never in the model.
2. **Undemonstrated is not refuted.** §8.5 keeps "Layer 3 was shown to lose" on the list of
   things that must not be claimed. A null result here is a statement about this test, not
   about the markers.

**Pending, and stronger.** `feat/prospective-lag` (PR #12) re-runs the same test scoring
each arm only from surveys that closed before it began, and that branch's §8.6 is where the
headline now lives. Its findings, cited from that branch rather than from this one:

- 429 held-out artemether-lumefantrine arms, 31 232 patients, difference against the pooled
  baseline **−0.00029 [−0.00088, +0.00021]** — interval straddling zero, but with the point
  estimate on the losing side in **0 of 8** folds, which its §8.6 calls "undecided, and
  consistently on the wrong side of zero" rather than "indistinguishable".
- **All 429 arms fall into a single predicted band**, [0.02, 0.05): predicted 0.0253 against
  observed 0.0248. Well calibrated and almost uninformative at once. The prospective model
  barely distinguishes one place from another.

That belongs here because it is the sharpest limit on the project's own premise, and
because this document would be misleading without it. It is cited as pending: it is not on
this branch, and this document must be re-read against `docs/BACKTEST_DESIGN.md` when PR #12
merges.

---

## 4. Regulatory standing: none

**Where this model and a national treatment guideline disagree, the guideline prevails
immediately, and the discrepancy is a defect report against this model.** The asymmetry is
not negotiable and does not depend on which looks better on the data. A DRAP regulatory
officer's review of this project reached the verdict "accept as a research instrument with
no regulatory standing", and stated that asymmetry; it is recorded here so that no future
reader has to reconstruct it from a review document.

- **No legal entity stands behind this.** It is a final-year project by three students at
  the Information Technology University of the Punjab (`pyproject.toml:12-16`), supervised
  but not institutionally warranted.
- **Licence: MIT**, declared at `pyproject.toml:11` and in `README.md`. Note that the
  repository contains **no `LICENSE` file**, so the declaration is currently unaccompanied
  by the licence text.
- `README.md`'s disclaimer already says predictions must not be the sole basis for a
  clinical or manufacturing decision. This section adds the direction of deference when the
  model and a guideline actually conflict, which a disclaimer does not supply.
- Nothing in this repository has been validated against any regulatory standard, submitted
  to any regulator, or used in any clinical decision.

---

## 5. Species scope, measured

Driving `dse.ingest.who_threats_map` over the two committed WHO downloads in `data/who/`
(accessed 26 December 2026):

**The molecular-marker download is *P. falciparum* and nothing else.** 6 044 of 6 044 usable
rows. Not one *P. vivax* row. `docs/MECHANISM_KB.md:159` discusses the vivax markers
`pvcrt-o`, `pvmdr1` and `pvdhfr`; **no data in this repository can drive them.**

**The efficacy download is not.** 1 714 arms:

| species | arms |
|---|---:|
| *P. falciparum* | 1 366 |
| *P. vivax* | 290 |
| *P. malariae* | 27 |
| *P. ovale* | 22 |
| *P. knowlesi* | 9 |

**348 arms — 20.3% — fall outside the framework's species scope before any other filter.**
`docs/PCR_CORRECTION.md` §6.1 records this already and states the reason it matters most:
for *P. vivax* and *P. ovale*, a recurrence may be a **relapse** from a dormant liver stage,
and genotyping separates recrudescence from reinfection but cannot separate either from a
relapse. So a "PCR-corrected" failure rate for those species is **not the quantity `phi` is
defined as**. That is a limitation of the outcome measure, not of this code.

The code refuses rather than coercing: `RELAPSING_SPECIES` in
`src/dse/ingest/who_threats_map.py:150` is `{P. vivax, P. ovale}` and
`anchor_phi_from_efficacy` raises on either, tested at
`tests/boundary/test_who_threats_map.py:1572`. *P. malariae* and *P. knowlesi* are not in
that set — they are not relapsing — but neither has a marker row, so neither can be
assembled either.

---

## 6. The Pakistan instance, stated plainly

Pakistan is where this project expects to be read. All 22 of its efficacy arms:

| therapy | arms | species | can the framework model it? |
|---|---:|---|---|
| Artemether-lumefantrine | 10 | falciparum | **half** — artemether only |
| Artesunate + sulfadoxine-pyrimethamine | 8 | falciparum | **no** — see below |
| Dihydroartemisinin-piperaquine | 3 | 2 falciparum, 1 vivax | **half**, and one arm dropped |
| Chloroquine | 1 | vivax | **no** — dropped on species |

### 6.1 Over a third of Pakistan's clinical record uses a therapy with no marker here

**Artesunate + sulfadoxine-pyrimethamine is 8 of 22 arms — 36.4%.** Sulfadoxine and
pyrimethamine resistance runs through `pfdhps` and `pfdhfr`, and **neither gene appears
anywhere in the marker download**, which carries exactly four:

| gene | rows |
|---|---:|
| `pfk13` | 4 432 |
| `pfplasmepsin2-3` | 692 |
| `pfmdr1` | 649 |
| `pfcrt` | 271 |

So the single therapy with the largest share of Pakistan's own clinical record cannot be
reached at either end. This is a gap in the source, not in the code, and it has not been
stated anywhere in this repository before.

### 6.2 The validated `pfk13` signal in Pakistan is LOW, NOT ABSENT

Any sentence claiming `pfk13` is absent from Pakistan, or that Pakistan is 100% wild type,
is **false**. The 2015 survey (Aga Khan University, Sindh and Balochistan, **241 isolates**)
reports seven mutant alleles:

| allele | frequency | graded in `data/knowledge/antimalarial_resistance.yaml`? |
|---|---:|---|
| C469Y | 0.004 | **validated** (line 511) |
| M476I | 0.012 | **validated** (line 490) |
| S577L | 0.054 | not graded |
| T508N | 0.050 | not graded |
| F483I | 0.037 | not graded |
| F506V | 0.037 | not graded |
| S485N | 0.029 | not graded |

Total mutant mass **0.223**; wild type **0.777**. Of that mass, the part the framework may
act on is the **validated** part: C469Y + M476I = **0.016**. In 2019 two surveys (n = 88 and
n = 87) report 100% wild type, so the validated mass is **0.000**.

**The grading is the binding constraint, not the data.** Across all years Pakistan reports
**18 distinct `pfk13` mutant alleles**; exactly **two** of them appear in the knowledge base
at all, and both are `validated`. The other 16 are ungraded, so a quarter of Pakistan's
observed `pfk13` mutant mass in 2015 — 0.223 observed against 0.016 actionable — is visible
to the ingester and invisible to the decision layer. That is the architecture working as
designed (an ungraded allele yields a component whose basis is `UNKNOWN`, which
`DecisionPolicy.require_measured_resistance` refuses), and it is also the reason a Pakistan
answer looks quieter than Pakistan's data.

What the engine actually returns, run on the committed download:

```
$ dse Artemether-lumefantrine PK 2015 --phi-wild-type 0.0162 --phi-marker 0.30 --phi-source clinical
label        : artemether component only -- lumefantrine refused
therapy name : None
  modelled   : artemether -- q_c = 0.0195, basis candidate, phi clinical
  refused    : lumefantrine -- no marker usable as a genotype class
P(works)     : [0.9805, 1.0000] -- an interval, not a point
```

For 2019 the same call returns `q_c = 0.0162` — exactly the wild-type `phi`, because the
validated mutant mass is zero — and `P(works) : [0.9838, 1.0000]`.

### 6.3 The partner drug is refused, so an AL answer is an interval

`feat/partner-drug-bound` establishes that lumefantrine cannot be scored: WHO's compendium
grades its only marker `potential_marker`, against the accepted
`{validated, candidate_or_associated, listed_molecular_marker}`. The consequence visible
above is that `therapy name` is `None` — a half-therapy does not wear the whole therapy's
name — and that `P(works)` is reported as an interval whose lower end assumes the unscored
component has failed completely. **No point estimate for artemether-lumefantrine exists in
this framework.**

### 6.4 Pakistan's marker record is thin, and the floor is a caller's choice

56 marker rows over 23 sites, 2011–2019: `pfk13` 44, `pfmdr1` 12. Individual survey sizes
include **2, 3, 5, 9 and 10 isolates**. A frequency computed from two isolates is not a
frequency.

A floor exists: `assemble_component`'s `minimum_denominator`
(`src/dse/decision/assemble.py:294`) refuses when any accepted allele's survey falls below
it, and `docs/WHO_THREATS_MAP.md` §4 shows it at 50 excluding the n = 1 Rwanda surveys that
otherwise top the validated-`pfk13` ranking. Two qualifications a reader needs:

- **It defaults to 1** (`assemble.py:349`), which is no floor at all, and
  **`src/dse/cli.py` exposes no option to raise it**. The `dse` command therefore runs
  unfloored.
- **It is checked against the pooled denominator, not the per-survey one.**
  `build_marker_frequencies` pools a region-year across surveys, so Pakistan's accepted
  alleles reach the guard with denominators of 241 (2015), 209 (2016), 564 (2017), 121
  (2018) and 175 (2019). **The thinnest Pakistan region-year any accepted allele rests on is
  121 isolates**, not 2 — the 2-isolate surveys are contributors to a pool, never a
  frequency on their own. The thin-survey risk in Pakistan is therefore smaller than the raw
  sample-size list suggests, and the unfloored default remains the wrong default for a
  region whose pooling is less generous.

### 6.5 Four of the ten AL arms are the same site-year reported twice

Nine of the ten Pakistan AL arms report treatment failure of exactly 0.000; the only
non-zero arm is 2012 Hyderabad (0.012, 84 patients). The ten arms sum to 851 patients.

**They are not 851 distinct patients.** Four arms duplicate four others at the same site,
year, denominator and outcome under a different `source` label — Khyber District 2017
(n = 99), Zhob 2017 (n = 79), Khyber District 2019 (n = 88) and Zhob 2019 (n = 75) each
appear once credited to "Directorate of Malaria Control, Ministry of National Health
Services, Regulations and Coordination" and once to "Ministry of Health, Pakistan", with
distinct `study_id`s. So Pakistan's AL record is **at most 510 distinct patients over six
distinct site-years**, and any count of Pakistani AL arms or patients that does not say
which it is overstates the record by two thirds. Nothing in the pipeline de-duplicates
them; this document is the only place the duplication is recorded.

---

## 7. What may be said about this framework, and what may not

May be said:

- Layer 1's orchestration engine contains no disease, and one test enforces it.
- The Layer 1 configuration surface accepted a second disease (tuberculosis) without an
  edit to the engine, and found two transport bugs doing it.
- Layers 2, 3 and 4 are separate, contract-bounded components with an enforced rule against
  Layer 3 reaching Layer 1's feature matrix.
- For *P. falciparum*, in a region and year the WHO downloads cover, the decision layer
  either returns an interval with its evidence attached or refuses and says why.

May **not** be said:

- That this framework is disease-agnostic, pathogen-agnostic or general. One disease has
  reached Layer 4.
- "This framework was tested on artemether-lumefantrine." Half of that therapy was never in
  the model (`docs/BACKTEST_DESIGN.md` §8.5).
- Any pooled figure described as "antimalarial efficacy", any accuracy or AUC figure for
  "the framework", or any point estimate for an ACT.
- That `pfk13` is absent from Pakistan.
- That the framework covers *P. vivax*. It covers none of it, and 290 arms of the efficacy
  download are *P. vivax*.

---

## 8. Ledger

`tests/boundary/test_scope.py` parses this block and re-measures each value from the
committed download on every run. A number changed in the prose above without being changed
here, or changed here without the data agreeing, fails the suite.

```ledger
marker_rows_total = 6044
marker_rows_falciparum = 6044
marker_gene_pfk13 = 4432
marker_gene_pfplasmepsin2-3 = 692
marker_gene_pfmdr1 = 649
marker_gene_pfcrt = 271
efficacy_arms_total = 1714
efficacy_arms_falciparum = 1366
efficacy_arms_vivax = 290
efficacy_arms_malariae = 27
efficacy_arms_ovale = 22
efficacy_arms_knowlesi = 9
efficacy_arms_non_falciparum = 348
pakistan_efficacy_arms = 22
pakistan_arms_al = 10
pakistan_arms_assp = 8
pakistan_arms_dhappq = 3
pakistan_arms_chloroquine = 1
pakistan_al_zero_failure_arms = 9
pakistan_al_patients = 851
pakistan_al_duplicated_arms = 4
pakistan_marker_rows = 56
pakistan_marker_sites = 23
pakistan_marker_rows_pfk13 = 44
pakistan_marker_rows_pfmdr1 = 12
pakistan_pfk13_distinct_mutant_alleles = 18
pakistan_pfk13_mutant_mass_2015 = 0.223
pakistan_pfk13_validated_mass_2015 = 0.016
pakistan_pfk13_validated_mass_2019 = 0.0
```

Not in the ledger, because they are not measured from `data/who/` and a test of them would
be a test of `grep`: the 153/15-of-41 coupling counts in §1, the absence of
`artifacts/tuberculosis/` in §2, and PR #12's figures in §3, which are not on this branch.

---

## 9. When this document is wrong

It is wrong the moment any of these changes, and each has a named place to re-read:

| If this changes | Re-read |
|---|---|
| A new WHO download lands in `data/who/` | §5, §6 and the §8 ledger; the test will fail first |
| PR #12 merges | §3, against `docs/BACKTEST_DESIGN.md` §8.5–8.6 |
| A second disease reaches Layer 4 | §1 and §2 — the central claim of this document changes |
| `data/knowledge/antimalarial_resistance.yaml` grades another Pakistan allele | §6.2 |
| `src/dse/cli.py` gains a denominator option | §6.4 |
