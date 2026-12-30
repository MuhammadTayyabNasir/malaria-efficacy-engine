# The resistance-mechanism knowledge base

**File:** `data/knowledge/antimalarial_resistance.yaml`
**Loader:** `src/dse/mechanism/knowledge_base.py`
**Tests:** `tests/boundary/test_mechanism_kb.py`
**Compiled:** 2026-12-23

---

## 1. What this is, in plain language

Layer 1 of the engine predicts whether a molecule kills the parasite in a dish. Layer 3
knows how much malaria there is in a region and how it is trending. Neither of them can
say whether a drug will still *work* in a particular place, because that depends on
whether the parasites there have already evolved around the drug's mechanism.

Resistance is **mechanism-specific**. The parasite does not become "resistant" in
general; it acquires a particular change in a particular gene that defeats a particular
kind of drug:

| If the drug is… | failure tracks the gene… | because… |
| --- | --- | --- |
| chloroquine | `pfcrt` | the parasite makes a transporter that pumps the drug out of the compartment where it would do harm |
| sulfadoxine | `pfdhps` | sulfadoxine blocks that enzyme, and a changed enzyme is no longer blocked |
| pyrimethamine, proguanil | `pfdhfr` | same idea, the other enzyme of the same pathway |
| artemisinin and its derivatives | `pfkelch13` (`pfk13`) | mutations here let ring-stage parasites survive the drug's short burst of activity |
| atovaquone | `pfcytb` | atovaquone blocks cytochrome b, part of the parasite's respiration |
| mefloquine | `pfmdr1` (extra gene copies) | more copies of a pump means more pump |
| piperaquine | `pfplasmepsin2-3` (extra copies), `pfcrt` | changes in how the parasite digests haemoglobin |

This table is what makes the connection possible in the other direction too. A compound
that has **never been tested in a region** can still inherit that region's resistance
risk, because its structure says which mechanism it belongs to, and this table says
which gene that mechanism answers to. That is the whole purpose of layer 2.

Reading the shorthand: `K76T` means "at position 76 of the protein, lysine (K) has been
replaced by threonine (T)". `pf` is *Plasmodium falciparum*. "Increased copy number"
means extra duplicates of a whole gene rather than a change at one position — a
different mechanism, recorded as a different `mutation_kind`.

## 2. Where every fact came from

Every row in the YAML names a `citation` key, and every key is defined in the file's own
`sources` block with a full reference, a URL, the document's date, and whether it is WHO
guidance, peer-reviewed literature, or a structure database. The loader refuses a row
with no citation and a key that is not declared. Four sources carry most of the weight:

1. **WHO, *Report on antimalarial drug efficacy, resistance and response: 10 years of
   surveillance (2010–2019)*.** Geneva: WHO; 19 November 2020. ISBN 978-92-4-001281-3.
   <https://www.who.int/publications/i/item/9789240012813>
   - **Table 3** (p. 22) is the drug → gene → mutation map for every non-artemisinin
     drug in this file.
   - **Table 4** (p. 24) is the validated and candidate `pfk13` list.
   - **Box 4** (p. 23) is WHO's classification criteria.
2. **WHO, *World malaria report 2025*.** Geneva: WHO; 4 December 2025.
   ISBN 978-92-4-011782-2. Chapter 7. The source for `C469Y` and `A675V` being
   **validated**, which they were not in 2020.
3. **WHO, *Strategy to respond to antimalarial drug resistance in Africa*.** Geneva:
   WHO; 18 November 2022. ISBN 978-92-4-006026-5. The source for WHO's own statement
   that there are no validated markers for amodiaquine or lumefantrine.
4. **Peer-reviewed papers** cited by WHO's Table 3 itself, carried through so a reader
   can go to the primary evidence rather than stopping at the summary: Sidhu 2002,
   Reed 2000, Price 2004, Duraisingh 1997, Humphreys 2007, Witkowski 2017, Ross 2018,
   Basco 2000, Hyde 2007, Staines 2017, Musset 2006, Ariey 2014, Ménard 2016.

Structures came from the **ChEMBL REST API**, were cross-checked against **PubChem
PUG-REST**, and are re-verified with RDKit on every single load: the loader re-derives
the InChIKey from the SMILES and refuses any disagreement. No structure, accession or
mutation in this file was written from memory.

## 3. How the strength of each association is labelled

`association_strength` uses **WHO's own words wherever WHO classifies the link**.

> **Corrected 2026-12-30.** This section used to say that WHO applies its grading scheme
> **only to `pfk13`**. That was true of the 2020 Table 3 and is **no longer true.** WHO's
> *Compendium of molecular markers for antimalarial drug resistance* (technical document,
> 21 October 2026; contents version 2.0 of 8 July 2026) grades **every drug it covers**, on
> a three-level scale, and publishes the per-marker grades as a workbook with one sheet per
> drug. The claim elsewhere in this file that "no WHO *document* carries a current list" is
> corrected in §4 below. The reviewing pharmacist named this document and was right.

The compendium's levels are defined by **how many evidence domains** support the link, not
by the two PfK13-specific criteria the 2020 report used. Table 1 of its methods document:

| WHO level | Evidence domains required |
| --- | --- |
| **potential** | one domain only — laboratory *or* clinical *or* genetic epidemiology |
| **candidate** | two specific domains — laboratory + genetic epidemiology, *or* clinical + genetic epidemiology |
| **validated** | laboratory + clinical, *or* all three |

For every other drug, the 2020 Table 3 simply tabulated a gene and a mutation without
grading it, which is what `listed_molecular_marker` still records for the rows that have
not yet been read against the compendium.

| Value | Meaning | Whose words |
| --- | --- | --- |
| `validated` | WHO's criteria both met: a statistically significant clinical association **and** >1% survival in the ring-stage survival assay | WHO (`pfk13` only) |
| `candidate_or_associated` | one of the two criteria met | WHO (`pfk13` only) |
| `potential_marker` | WHO's **weakest** level: one evidence domain only. For every partner drug graded this way today that domain is the laboratory, with no clinical outcome data at all | WHO (2026 compendium) |
| `yet_to_be_validated` | resistance is recognised, a marker is expected, none is validated | WHO |
| `resistance_not_documented` | no resistance to this drug has been reported at all | WHO |
| `listed_molecular_marker` | WHO's Table 3 tabulates this gene and mutation, without assigning it to the validated/candidate scheme | **this file's label, not WHO's** |
| `not_associated` | the mutation was examined and found *not* to be associated | WHO's finding, this file's label |

Calling `pfcrt` K76T "validated" would put a word in WHO's mouth that WHO reserved for
`pfk13`. That is why the sixth category exists and why it is named so as to be obviously
ours.

### The three kinds of "no marker" — the thing most worth understanding

> **Primaquine and quinine both show a blank gene. They mean opposite things.**

- **`resistance_not_documented`** — primaquine, tafenoquine. WHO records no resistance
  at all, so there is no marker to look for.
- **`yet_to_be_validated`** — quinine, pyronaridine, lumefantrine. Resistance *is*
  recognised; a marker is expected and has not been validated. This is the
  unknown-but-expected state. (**Amodiaquine left this group in 2026**: the compendium
  gives it two *candidate* markers. See §3b.)
- **`potential_marker`** — lumefantrine's `pfmdr1` amplification, and nothing else in this
  file. One evidence domain, which here is the laboratory alone. Weaker than candidate, and
  **not** accepted as a genotype class. See §3b.
- **`not_associated`** — `pfk13` A578S. Looked at specifically and found innocent.

Collapsing the first two would fabricate certainty **in both directions**: a model
would read primaquine as a drug with a hidden resistance mechanism, and quinine as a
drug with none. `tests/boundary/test_mechanism_kb.py` pins the distinction in
`test_no_known_marker_and_unknown_but_expected_are_different_states`, and the loader
refuses a row that claims both.

### Recorded versus inferred

Following `dse.ingest.who_gho`'s discipline, nothing is silently filled in.

- `classification_is_inferred` is `False` when the cited document states the
  classification in its own words, `True` when this file derived it. **Every row is
  currently `False`**, and a test asserts that; the field exists so an inferred row can
  never be mistaken for a quoted one.
- `marker_assignment` is `direct` when the row was recorded against that drug and
  `class` when it was recorded against the class and attributed here, with
  `markers_shared_from` naming the drug it came from. WHO has **one** Table 3 row for
  "Artemisinin and its derivatives", so artesunate's 25 `pfk13` rows are that one
  observation attributed four times — not 100 independent observations. Without this
  column, any count over the table would be wrong by a factor of four.

## 3b. The partner drug: what the 2026 compendium changed, and what it did not

An artemisinin-based combination has two components and this framework models one. §5 of
`docs/BACKTEST_DESIGN.md` measured, from this project's own evidence, that failure rises
**6.5-fold** with partner-drug resistance along the row where artemisinin is still
effective. So the missing component is the one this project's own evidence names as the
dominant driver of the thing it predicts. The question is whether the compendium changes
that. **It changes the reasons, and for two of three drugs it does not change the answer.**

| drug | compendium's markers | grade | readable from `data/who/`? |
| --- | --- | --- | --- |
| **lumefantrine** | `Pfmdr1` Amplification — the *only* row on its sheet | **Potential (Lab.)** | the copy number is there, the grade forbids it |
| **amodiaquine** | `Pfmdr1` N86Y; `Pfcrt` C72S+K76T+A220S+N326D+I356L | **Candidate (Epi. & Lab.)** | **no** — neither class is in the download |
| **mefloquine** | `Pfmdr1` Amplification | **Validated (Epi., Lab. & Clin.)** | **yes** |

**Lumefantrine cannot be scored, and the compendium is why.** Its sheet carries exactly one
row. The evidence columns show laboratory support only: clinical and genetic epidemiology
are empty. The summary text says the review "did not identify any validated or candidate
molecular markers associated with lumefantrine resistance", that the one potential marker
rests on in vitro evidence, and — this is the part that matters most — that parasites
carrying wild-type `PfCRT` or `PfMDR1` N86 and 184F were considered explicitly and "have
not been included as molecular markers of resistance". Therapeutic efficacy studies "have
not demonstrated consistent associations between the genetic alterations evaluated and
clinical outcomes". There is no reading of that document on which a 28-day treatment-failure
probability may be attached to a lumefantrine genotype class.

> **The sharpest fact in the compendium, and the one to carry away.** `Pfmdr1 Amplification`
> is graded **validated** for mefloquine and **potential** for lumefantrine. Same gene, same
> alteration, same document, two different grades — because the grade belongs to the
> *drug–marker pair*, never to the gene. Copying mefloquine's grade across to lumefantrine
> is the exact mistake `docs/REVIEW_PR8.md` records, and it is why
> `resolve_component_marker` takes `measured_kinds`.

**Amodiaquine became gradeable and is still not readable.** WHO's 2022 strategy said there
were no known validated markers for amodiaquine; the 2026 compendium gives it two candidate
markers, and `candidate_or_associated` *is* in `ACCEPTED_STRENGTHS`, so the grading gate now
opens. Two further gates hold, and both are about data rather than grading:

1. `Pfmdr1` **N86Y does not exist in the WHO download at all.** All 649 `pfmdr1` rows carry
   `GENOTYPE` of `WT` (476) or `MC` (173) — copy number — and the mutation column is empty
   in every one of them.
2. The `Pfcrt` candidate is a **five-locus haplotype** against the 7G8 reference strain, not
   bare `K76T`. The download carries bare `K76T` in 205 rows over 10 countries, and bare
   `K76T` is graded in the same compendium as a **validated marker of chloroquine**. Reading
   the download's `K76T` as amodiaquine's class would substitute one genotype for another
   and answer a different drug's question.

The two markers are also in two different genes, so even with both frequencies in hand the
component would refuse for want of their joint distribution. The refusal has moved from
"no usable marker" to "exposed to more than one gene"; it has not gone away, and the Layer 3
back-test's artesunate-amodiaquine figures are unchanged to the last decimal place.

**Mefloquine is the one partner drug that can be scored.** Its `pfmdr1` amplification is
validated on all three domains, and the download carries `pfmdr1` copy number for 39
countries over 2010–2023 — data this framework was not reading. Artesunate-mefloquine is
therefore the one ACT whose partner component is assemblable today. That does not rescue
artemether-lumefantrine or artesunate-amodiaquine, which are the two therapies the back-test
covers and the two that matter for Africa.

**What the framework does instead.** Where a component cannot be modelled, the decision layer
no longer returns a point value silently computed over the survivors. See
`dse.decision.ProbabilityBound`: `F` is a product over components, so an unmodelled component
with `q` in `[0, 1]` can only make `F` smaller, and the point answer `1 - F_modelled` is the
**lower** bound on `P(works)` — the pessimistic end, attained only when the unmodelled
component has failed completely. For artemether-lumefantrine in Pakistan in 2019 the honest
output is `P(works)` in `[0.6890, 1.0000]`, which **contains** the 0.000 measured failure
that the old point value of 31.1% predicted failure did not.

## 4. What is deliberately absent

**Geography and time.** This file says *which gene* goes with *which drug*. It says
nothing about where a mutation has been seen or at what frequency. That is layer 3's
job, and merging the two here would hide which half of a prediction is mechanism and
which half is epidemiology.

**WHO's live marker list — corrected 2026-12-30.** This paragraph used to say that no
WHO *document* carries a current list, inferring that from the 2022 strategy's statement
(p. 62) that the list "is kept up to date on the WHO Global Malaria Programme website".
**A WHO document does carry it.** The *Compendium of molecular markers for antimalarial
drug resistance* is published at
<https://www.who.int/publications/m/item/compendium-of-molecular-markers-for-antimalarial-drug-resistance>,
dated 21 October 2026, and is updated annually. It is **machine-readable**: a 260 kB
workbook, one sheet per drug plus a `Combined ALL` sheet and a `References` sheet, with the
evidence domains that justify each grade in their own columns (`A1`–`A3` laboratory,
`B1`–`B3` clinical, `C1` genetic epidemiology). Two companion PDFs carry the summary texts
and the methods and thresholds. The inference was reasonable when it was made and it was
wrong; what made it wrong is that the *Malaria Threats Map* being unreadable was taken as
evidence about WHO's publishing generally.

Every row is still stamped with the document it came from and that document's date, so the
lag is visible rather than hidden. **The partner-drug rows have been read against the
compendium and corrected; the `pfk13` rows have not.** See the next paragraph for why that
is deliberate rather than an oversight.

**`pfk13` R622I is still left at `candidate_or_associated`, now for a different reason.**
The old reason was that no reachable WHO document said in words that it was validated. That
reason has expired: the 2026 compendium grades R622I **"Validated marker (Epi., Lab. &
Clin.)"** on its Artemisinins (Pf) sheet. The row has nonetheless not been promoted here,
and the reason is now about blast radius rather than evidence.

Re-grading `pfk13` against the compendium is **not** a one-row change. The full delta is:

| change | effect |
| --- | --- |
| **G533S** added as validated | a `pfk13` allele this file does not carry at all |
| **R622I** candidate → validated | no change to what `ACCEPTED_STRENGTHS` admits |
| **A481V, G449A, N537D, P527H, R515K** demoted | the compendium reclassified "some previously listed candidate markers … as potential or not included due to their rare occurrence or insufficient evidence". Demoting these to `potential_marker` **removes them from the accepted set** |

The last row is the problem. The Layer 3 back-test sums the accepted alleles of `pfk13` to
get each arm's mutant mass, so removing five accepted alleles and adding one changes the
artemisinin component's local frequency in every arm, and therefore every figure in
`docs/BACKTEST_DESIGN.md`. That is a real and probably correct change, and it is **not** a
partner-drug change; making it inside a partner-drug branch would move the back-test's
baseline and the thing being measured against it in the same commit. It is recorded here as
the next piece of work, with the delta above so it can be scoped without re-deriving it.

What *has* been corrected here is the partner-drug grading, because that is what this branch
is about and because it moves nothing: see §6 and the rows for amodiaquine, lumefantrine and
mefloquine.

**Host genetics.** Primaquine and tafenoquine fail for reasons that are mostly in the
*patient*, not the parasite: CYP2D6 metaboliser status governs whether primaquine is
activated, and G6PD deficiency limits the dose that can safely be given. Both are real
and clinically dominant, and neither is a parasite resistance marker, so neither is in
this file. A reader who sees "resistance not documented" for primaquine must not
conclude that primaquine always works.

**Antibiotic partner drugs.** WHO's Table 3 also lists doxycycline and clindamycin as
"Resistance not documented". They are omitted because they are antibacterials used as
partners rather than antimalarials in their own right. Adding them would be two more
`resistance_not_documented` rows and no new mechanism.

**Non-falciparum species.** *P. vivax* markers (`pvcrt-o`, `pvmdr1`, `pvdhfr`,
`pvdhps`) are deliberately out of scope; WHO's own summary is that understanding of
*P. vivax* resistance mechanisms "is still limited". `disease_key` is `malaria_pf`.

**Quantities.** No row says *how much* a mutation raises failure risk. WHO's tables do
not provide effect sizes, and inventing them is exactly the failure this file exists to
prevent.

## 5. What a reader must not conclude

1. **Not "this drug will fail here".** A validated marker means delayed parasite
   clearance, not treatment failure. WHO is explicit: even where artemisinin partial
   resistance is widespread, ACTs remain the most efficacious and safe treatment for
   *P. falciparum* **provided the partner drug is highly efficacious**, and detection of
   validated markers alone "does not necessitate a change in the treatment policy".
2. **Not "no marker means no resistance".** See §3 — for amodiaquine, lumefantrine,
   quinine and pyronaridine it means the opposite.
3. **Not "100 `pfk13` rows is 100 findings".** It is ~25 findings attributed across four
   derivatives. Check `marker_assignment` before counting.
4. **Not "`listed_molecular_marker` is weaker than `validated`".** It is *ungraded*, not
   weak: `pfcrt` K76T is among the best-established facts in the field and sits in that
   category only because WHO's grading scheme was never applied outside `pfk13`.
5. **Not "N86 is a resistance mutation".** For lumefantrine, `pfmdr1` N86 is the
   **wild-type** allele that lumefantrine selects *for*. Its `mutation_kind` is
   `wild_type_allele_selection` precisely so this cannot be misread.
6. **Not "a haplotype codon is an independent marker".** The eight `pfcrt` codons
   recorded for chloroquine beside K76T (C72S, M74I, N75E, A220S, Q271E, N326S, I356T,
   R371I) are `haplotype_codon`: WHO lists them only as codons that accompany K76T, and
   on their own they predict nothing.
7. **Not "in vitro is in vivo".** Two of piperaquine's `pfcrt` mutations (M343L, G353V)
   were detected *in vitro only*; their notes say so.

## 6. Gaps: what could not be cited, and what was judged too weak to record

These gaps are as much a deliverable as the table.

**No citation found, so left out:**

- **A current WHO validated/candidate list.** Not obtainable in machine-readable form
  from any WHO URL reachable here (see §4). The 2020 list plus the two 2025 upgrades is
  what the file records.
- **`pfk13` R622I as validated.** Strongly implied by the World malaria report 2025 and
  stated by several 2025–2026 peer-reviewed papers, but not stated in WHO's own words in
  any document obtained. Recorded at WHO's 2020 classification with an explicit note.
  **This is the single row most likely to be out of date.**
- **`pfk13` C469F as validated.** WHO's 2020 Table 4 lists codon 469 as "C469F/Y"; the
  2025 report names only C469Y as validated. Whether the F allele was upgraded too could
  not be established, so C469F stays at candidate.
- **A resistance marker for lumefantrine, quinine or pyronaridine.** WHO states there is
  none validated, said so again in 2022, and its 2026 compendium still finds no validated
  or candidate marker for any of the three. The `pfmdr1` selection signals are recorded as
  *selection*, at `yet_to_be_validated`, never as failure markers. **Amodiaquine is no
  longer in this list** — see §3b.
- **`pfnhe-1` for quinine.** A microsatellite in this gene is widely discussed as a
  quinine-susceptibility marker. **Not recorded**: WHO's Table 3 says "Yet to be
  validated" for quinine and names no gene at all, and the published associations are
  inconsistent between populations. Recording it would mean naming a gene WHO declined
  to name.
- **A marker for artemisinin *full* resistance.** None exists. WHO's position is that
  only *partial* resistance has been observed and "there have been no observations of a
  change from delayed clearance towards artemisinin full resistance". The file uses
  "artemisinin partial resistance" throughout for that reason.
- **Effect sizes for any association.** None of the WHO tables provide them.

**Judged too weak to record:**

- **The rare `pfk13` variants** WHO lists as having been "allegedly" associated with
  delayed clearance on samples too small for significance: K479I, G533A, R575K, M579I,
  D584V, P667T, F673I, H719N. WHO's own wording disqualifies them, so they are not in
  the file. (One of them, M579I, is the mutation from the 2013 Equatorial Guinea
  traveller case; three later surveys there found it in none of 721 samples.)
- **`pfk13` G625R.** Reported from West Bengal in 2019. WHO's response was that the
  claim should "be interpreted with caution" and that "it is premature to claim that
  artemisinin resistance has emerged in India". Not recorded.
- **`pfk13` K189T.** Frequently reported but outside the BTB/POZ and propeller domain
  and not associated with resistance. Not recorded; A578S *is* recorded as
  `not_associated` because it is the one WHO calls out by name for that reason.
- **`pfk13` E252Q** *is* recorded, but as `candidate_or_associated` with a note that it
  lies outside the propeller domain and that its in-vitro association "appears to be
  dependent on other mutations".

**One structure-source discrepancy, resolved in favour of ChEMBL:**

- **Atovaquone.** ChEMBL `CHEMBL1450` carries the *trans* ring relationship and the
  InChIKey `KUCQYCKVKVOKAY-CTYIDZIISA-N`. PubChem CID 74989, titled "atovaquone", has
  **undefined** stereochemistry and a different key, `BSJMWHQBCZFXBR-UHFFFAOYSA-N`, and
  no PubChem CID resolves ChEMBL's key at all. The marketed drug is the trans isomer, so
  the stereo-defined ChEMBL record is used, and the disagreement is recorded in the YAML
  beside the structure. Every other compound's InChIKey agreed between the two
  databases.
- **Dihydroartemisinin** has two anomers at the lactol carbon. The recorded structure is
  ChEMBL `CHEMBL307261` (ARTENIMOL, the INN), which is the same record PubChem returns
  for "artenimol" (CID 3000518).

## 6b. External evidence, and a challenge to this layer's premise

Added 2026-12-23 after a parallel prior-art search surfaced these. Both bibliographic
records were verified against PubMed before being written here; the Cui commentary was
read in its open-access PMC author manuscript.

### The external validation set for layer 2

**Luth MR, Godinez-Macias KP, Chen D, Okombo J, Thathy V, Cheng X et al. Systematic in
vitro evolution in *Plasmodium falciparum* reveals key determinants of drug resistance.
*Science*. 2024;386(6725):eadk9893.** <https://doi.org/10.1126/science.adk9893>
(PMID 39607932)

724 *P. falciparum* clones, each selected in vitro against one of **118 compounds**,
yielding 1448 variants across 128 recurrently mutated genes. This is the best available
compound → resistance-mechanism ground truth, and the obvious **external validation set**
for anything layer 2 predicts.

It does not replace this file and it does not occupy this project's claim, for two
reasons. It is keyed on *mutation features*, not on chemical structure, so it cannot
answer "which mechanism is this untested molecule exposed to". And it carries **no
geography**, so it cannot be joined to layer 3 at all. What it can do is check layer 2's
answers against experiment for 118 compounds.

### The 118-compound ceiling, and what it means for the reference compounds

118 compounds is the practical ceiling on any structure-to-mechanism training set drawn
from this evidence. That is far too few for a high-capacity model, which makes
**similarity to the reference compounds in this file the right method rather than a
fallback**. The reference compounds are not a convenience: they *are* the mechanism
assignment. An untested molecule inherits a mechanism only by resembling one of them, so
a wrong structure here would silently mis-assign every compound that resembles it.

This is why structure verification is not a one-off. Every SMILES is re-derived to its
InChIKey on **every load** (`verify_structure`), every reference compound is checked to
be the salt-stripped parent `dse.ingest.clean` would produce, and
`tests/boundary/test_mechanism_kb.py` re-asserts it per drug by name so a failure says
which compound is wrong. The one source disagreement found — atovaquone — is recorded in
§6 rather than quietly resolved.

### The challenge to the premise, stated accurately

**Cui L. Predicting *Plasmodium* drug resistance through in vitro evolution. *Trends
Parasitol*. 2025;41(3):170-171.** <https://doi.org/10.1016/j.pt.2025.01.008>
(PMID 39933988; author manuscript PMC11884984)

This commentary on Luth et al. is worth recording because the project's standard is that
an inconvenient finding goes in the document. But it must be recorded for what it
actually says, and it is **weaker as a challenge than it first appears**:

- Its content does treat resistibility as something **established by experiment**. It
  uses the minimum inoculum of resistance as the measure, and notes that in vitro
  evolution succeeded for only 24 of 48 compounds in an earlier study — compounds that
  resist selection being termed "irresistible", likely because they have multiple
  targets.
- It does **not** argue that structure-based prediction is impossible or inadequate, and
  it does not compare experimental against computational approaches at all. Its title's
  "predicting" refers to what in vitro evolution reveals, not to computation.
- Its one forward-looking sentence in fact **anticipates** AI-based models showing
  promise in predicting a compound's resistance potential during development — framed as
  an expectation, with no model or study cited. The only computational tools it names
  (AlphaFold, AlphaFill) are for target identification and virtual screening, not
  resistance prediction.

**So the honest reading is this.** The field's working assumption is that resistibility
is measured, not predicted, and layer 2 should be judged against that assumption rather
than against a softer one. But no source obtained here argues that structure-based
mechanism assignment cannot work; the nearest published commentary expects the opposite,
without evidence either way. A reader should take this as *an unsettled question with no
supporting evidence on either side yet*, not as a refutation and not as an endorsement.

The practical consequence stands regardless: with 118 compounds of ground truth, layer 2
must stay a **similarity-and-inheritance** step with honest uncertainty, not a learned
structure-to-mechanism model.

## 7. Using it

```python
from dse.mechanism import load_resistance_markers, markers_for_drug

markers = load_resistance_markers()          # 150 rows, verified on load
rows = markers_for_drug(markers, "artemisinin")
validated = rows[rows["association_strength"] == "validated"]["mutation"]
```

An unknown drug returns an **empty** frame — "this engine holds no mechanism knowledge
about that compound" — which is a different answer from a drug with one explicit
no-marker row. Keep them apart in any caller.

`load_resistance_markers(verify_structures=False)` skips the RDKit check. Use it only
where RDKit is genuinely absent, knowing that a wrong structure then passes unnoticed.

## 8. What would most improve this file

1. A scheduled pull of WHO's live marker list if it ever becomes machine-readable, so
   the 2020/2025 lag closes automatically and `source_as_of` stops drifting.
2. Marker **prevalence by region and year** (WWARN, MalariaGEN, the Malaria Threats Map)
   joined onto layer 3 — currently `dse.ingest.who_gho` imputes
   `resistance_fraction = 0.0` and flags every row as imputed. This table is the
   vocabulary that join would need; it is not the join.
3. Structural similarity from a candidate molecule to these reference compounds, which
   is the actual mechanism-assignment step. The reference compounds are here for that,
   and nothing yet consumes them. See §6b for why this, rather than a learned
   structure-to-mechanism model, is the right shape.
4. Validation of whatever layer 2 predicts against Luth et al. 2024's 118 compounds
   (§6b). That is the only external ground truth of this kind that exists.
