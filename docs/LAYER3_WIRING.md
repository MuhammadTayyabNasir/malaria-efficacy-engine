# Wiring Layer 3: it attaches to Layer 4, not to the pipeline

*Written 23 December 2026. `docs/ARCHITECTURE_LAYERS.md` named Layer 3's disconnection as the
largest piece of unfinished work. This records what was built to close it, what it refuses
and why, and the one thing it does not solve.*

---

## 1. The wiring that was asked for would have been wrong

"Wire Layer 3 in" reads naturally as *register an epidemiology source beside the featurisers
so a `StudyConfig` can name it*. That is the thing the project must not do, and the reason is
measured rather than argued:

- In-vitro activity does not vary by region, so region statistics beside fingerprint bits
  teach a model nothing — the same compound carries the same label everywhere.
- Joining ~10³ compounds against ~110 region-years inflates the row count about a
  hundredfold without adding independent information, which narrows every bootstrap interval
  about **ten times** too far.
- Every splitter in `dse.splits` works on row positions, so one compound would occupy ~110
  rows and land in train and test at once.

So there is no epidemiology plugin, and `pipeline/registry.py` is left alone. **Layer 3
attaches to Layer 4, and Layer 4 is not a pipeline stage.**

---

## 2. What was actually missing was a shape, not a cable

Both ingesters worked already. The gap was that their output could not be consumed.

`EpidemiologySchema` carries **one** `resistance_fraction` per `(disease, region, year)`.
Layer 4 needs `π` **per drug component**, and a therapy's components are exposed to different
genes — artemisinin to `pfk13`, the partner drug to `pfmdr1` or `pfcrt`. One scalar cannot
answer for two genes, so no amount of wiring would have connected them.

Two things were therefore built:

| | |
|---|---|
| **`MarkerFrequencySchema`** (`contracts/schemas.py`) | Layer 3's output in the shape Layer 4 can read: one row per `(region, year, gene, allele)`, with the frequency, **the denominator**, an imputed flag and a source. |
| **`dse.decision.assemble`** | The join itself: Layer 2's markers for a drug × Layer 3's frequencies for a place and year → one `TherapyComponent` with two genotype classes. |

`denominator` is required and at least 1. A frequency without the number of isolates it was
measured in is not a measurement: 0.5 from two and 0.5 from four hundred are different
claims, and `minimum_denominator` lets a caller act on the difference.

---

## 3. The one assumption, and exactly where it stops

**Alleles at one locus are mutually exclusive, so their frequencies add.** A parasite carries
one `pfk13` allele, not four, so a component's marker-carrying fraction is the **sum** over
the accepted alleles of that gene. This is what makes the module possible from marker
frequencies at all, and `test_alleles_at_one_locus_add_rather_than_multiply` pins it against
the alternative — combining them as independent probabilities, `1 − 0.98ⁿ`, which is smaller
and would understate resistance.

**Across genes it stops, and the module refuses.** Chloroquine is exposed to `pfcrt` *and*
`pfmdr1`; piperaquine to `pfcrt` and `pfplasmepsin2-3`. Combining two loci needs their joint
distribution, and marker frequencies do not carry it. Assuming linkage equilibrium is the
first thing `FAILURE_RESPONSE_CURVE.md` §7.1 identifies as breaking the factorisation,
because resistant haplotypes are commoner than the product of their parts. Haplotype
frequencies would remove the problem; whether they are obtainable is open question 2 of that
document, not a setting here.

---

## 4. A mutation is not always the resistant allele

This is the trap that would have inverted a drug, and it was found in the knowledge base
rather than reasoned about.

**Lumefantrine selects *towards* wild-type `pfmdr1` N86.** The knowledge base records it as
`mutation_kind == "wild_type_allele_selection"`, and for that drug the **wild-type** class is
the one carrying the elevated `φ`. A module that counted mutations would have reported
lumefantrine's answer backwards. Two tests hold this down: one asserts the data fact still
holds, so the branch cannot quietly become dead; the other asserts the inversion.

The kinds are read, not assumed:

| `mutation_kind` | Treated as |
|---|---|
| `point_mutation`, `haplotype_codon`, `copy_number_amplification` | mutant class carries the elevated `φ` |
| `wild_type_allele_selection` | **wild-type** class carries it |
| `allele_selection` | **excluded** — the knowledge base marks it a frequency shift, not a failure marker |
| `none` | excluded; there is no allele |

A drug whose accepted alleles point both ways is refused rather than averaged.

---

## 5. The five refusals, and why each is the right answer

`AssemblyError` is raised, never returned, because every cause is a decision the caller must
make and none has a safe default. A component assembled from a default would read in Layer 4
exactly like one assembled from evidence.

| Cause | Why refusing beats defaulting |
|---|---|
| **The drug is unknown to Layer 2** | "This engine holds no mechanism knowledge about that compound" is a different claim from "that compound has no resistance marker", and Layer 4 must not be told either. |
| **Two genes** | §3 above. |
| **No usable marker grade** | WHO's `yet_to_be_validated` means *resistance is expected but no marker is validated*. There is no allele whose frequency could stand in. |
| **An allele has no frequency for this region and year** | Treating a missing allele as absent lets a gap in the survey read as the absence of resistance — the exact failure mode D-18 built this layer to refuse. A caller whose survey genuinely found none supplies an explicit zero with its denominator. |
| **Frequencies sum above one** | The rows double-count, mix loci, or come from different denominators. It is a data defect and is **not clipped**. |

A frequency of exactly 0.0 or 1.0 is *not* a refusal. "No resistance found in 120 isolates"
is a real and useful answer, and the mixture handles a zero-weight class arithmetically.

---

## 6. What this immediately showed: an ACT cannot be assembled as a pair today

Running the assembly against the real knowledge base, with the default grades:

| Drug | Result |
|---|---|
| **artemisinin** (and artemether, artesunate, DHA) | **assembles** — `pfk13`, basis `candidate` with the default grades, `validated` when narrowed to the 12 validated alleles |
| mefloquine | assembles — `pfmdr1` amplification, basis `associated` |
| sulfadoxine | assembles — `pfdhps`, basis `associated` |
| atovaquone | assembles — `pfcytb`, basis `associated` |
| lumefantrine | refused — markers graded `yet_to_be_validated` |
| amodiaquine | refused — same |
| chloroquine | refused — two genes (`pfcrt`, `pfmdr1`) |
| piperaquine | refused — two genes (`pfcrt`, `pfplasmepsin2-3`) |

The basis is worth reading rather than skipping. With the default grades artemisinin returns
`candidate`, because the default set admits WHO's `candidate_or_associated` alleles alongside
the validated ones; narrowing `accepted_strengths` to `validated` returns `validated` and a
smaller marker mass. Both are defensible and the component says which was done.

So the artemisinin component of an ACT can be built from data, and **no partner drug's
component can be.** That is WHO's position rather than this module's, and it means the
framework's headline case — "will artemether–lumefantrine work in this district?" — cannot
today be answered end to end from curated evidence alone. The partner's `φ` and `π` must be
supplied by hand, labelled, and reported as such.

This is a finding worth stating in the write-up. It is also the sharpest available argument
for why the decision layer refuses rather than returns a number: the common case *is* the
incomplete one.

**One real combination does assemble completely: sulfadoxine–pyrimethamine.** Both components
are single-gene — `pfdhps` and `pfdhfr` — so markers → frequencies → two components →
`decide()` runs end to end with nothing supplied by hand except `φ`. On a probe with 5% per
allele it returns `q = 0.325` and `0.250`, combining multiplicatively to `P(works) = 0.919`.

**That number is not a result and must not be quoted as one.** Its `φ` values were invented
for the probe and are labelled `assumed`; the decision carries `phi_source = assumed` and
`basis = associated` precisely so that it cannot be mistaken for a measurement. What the
probe demonstrates is that the *path* closes — including the across-component multiplication,
since `1 − 0.325 × 0.250 = 0.919` — not that SP works anywhere.

---

## 7. What this does not solve

1. **No frequency data is in the repository.** `MarkerFrequencySchema` defines the shape; the
   rows must come from the WHO Malaria Threats Map's *Molecular marker studies* dataset.
   `EPIDEMIOLOGY_JOIN.md` §"The one barrier is procedural" records that its download needs
   personal details and acceptance of terms — **steps for the project owner, not for Claude**.
   Until those files exist, every test here supplies its own frequencies.
2. **The column layout of that download is unseen**, so no parser is written. Writing one
   against a guessed layout would be the kind of invention this project avoids.
3. **`environment.py` is still blocked** on the region-code-to-geography mapping, separately
   from all of the above. The verified route is the Malaria Atlas Project's open admin-0 WFS.
   Mosquito-pressure covariates do not enter the decision arithmetic in any case; they are a
   candidate for explaining *why* a frequency moved, which is a later question.
4. **`who_gho.py`'s incidence and trend are still unused by Layer 4.** They describe how much
   malaria there is, not how often a therapy fails, and the decision layer asks only the
   second. Whether incidence should weight anything is an open design question, not an
   oversight — and answering it by multiplying would repeat the category error of D-20.

---

## 8. How to check this

```
pytest tests/boundary/test_decision_assembly.py     # 25 tests, real knowledge base
grep -rn 'who_gho\|environment' src/dse/pipeline/   # still nothing: the wall holds
```

The two end-to-end tests go markers → frequencies → `assemble_component` → `decide`, with
nothing mocked, and one of them asserts that a chemistry score of 0.99 and one of 0.01
produce the identical answer.
