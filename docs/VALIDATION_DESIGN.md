# Validation design: testing the framework against what actually happened

*Written 19 December 2026, from a question asked directly: what is our benchmarking
really worth, and could we instead hide the recent years, ask the model to predict, and
then check its answers against what research and medicine actually went on to find?*

The answer to the first half is uncomfortable, and the second half is the right idea.

## What our benchmarking is today, and what it is not

Everything in phase 3 is **internal**. We take one dataset, hold out some of its
chemistry, train on the rest, and score the held-out part. The scaffold split makes that
hard — whole chemical families are withheld — and the assay-grouped split makes it
harder still. Both are far better than the random split that most published work uses,
including MalariaFlow (`docs/DECISIONS.md` D-07).

But every one of those numbers is **marked against our own labels**. The model is never
asked a question whose answer lives outside the dataset. Two specific weaknesses follow:

- **It is not blind to the future.** A scaffold split withholds *chemistry*, not *time*.
  Nothing stops the model learning from a 2018 paper to predict a 2012 molecule.
- **It is never checked against reality.** No number we have says whether a molecule the
  model liked went on to be worth anything to anybody.

So the critique behind the question is correct. What follows is the design that answers
it.

## The idea: stop the clock, then check against history

Train the model on data published **up to and including 2010**, and nothing after. Then
ask it about molecules that only appear from **2011 onwards**, and score it against what
the world went on to discover.

This is a **simulation of actually doing drug discovery**. It is the strongest form of
validation available without running a laboratory, because the answers genuinely did not
exist when the model's training data was written.

### Feasibility, checked rather than assumed (ChEMBL API, 19 Dec 2026)

| Question | Answer |
|---|---|
| Does ChEMBL expose a publication year? | **Yes**, on the document record |
| Enough data each side of a 2010 cut? | **104,377** activities to 2010; **569,716** from 2011 |
| Do post-2010 clinical antimalarials exist in ChEMBL? | **Yes**, with development stage attached |

That last one is the part that makes this more than a time split. ChEMBL carries
`max_phase` — how far a molecule actually got in clinical development. Confirmed
present: tafenoquine (`CHEMBL298470`, **phase 4 — approved**), cipargamin
(`CHEMBL1082723`), ganaplacide (`CHEMBL2058833`), artefenomel (`CHEMBL1828820`),
cabamiquine (`CHEMBL4091762`), all phase 2.

**That field is not our data and not our labelling.** It is a record of what happened.

## The two tests

### Test 1 — Temporal holdout: did it predict the future literature?

Train on documents dated ≤ 2010. Score every molecule whose first appearance is ≥ 2011.
Report the same metrics as phase 3, against the same noise ceiling.

**What it answers:** if we had built this in 2010, would it have pointed at the
chemistry the field went on to spend the next fifteen years working on?

**The honest expectation:** scores will be *lower* than 0.827. They should be. A
scaffold split withholds chemistry; time withholds chemistry *and* changes which
targets, assays and series are fashionable. A model that scored the same on both would
be evidence that the temporal split is not doing its job.

### Test 2 — Clinical ground truth: did it pick the ones that became medicines?

Of the molecules the 2010-trained model ranks highest, how many reached `max_phase ≥ 1`
— that is, entered human trials — compared with the base rate among all molecules it
scored?

**What it answers:** the question a supervisor will actually ask. *Does your model pick
things that turned out to matter?*

**This is a harder test than it looks, and the limit must be stated with the result.**
A molecule advances to the clinic for many reasons besides potency: safety, how the body
processes it, cost of synthesis, patent position, who was willing to fund it. Our model
predicts potency alone. It should **not** be expected to predict clinical success
cleanly, and a modest enrichment here is a real result, not a disappointment. Reporting
this without the caveat would be overselling.

## Three things that would make this dishonest if ignored

**1. ChEMBL's year is a publication date, not a design date.** A compound published in
2015 may have been synthesised in 2008. The SIMPD authors (*J. Chem. Inf. Model.*) make
exactly this point: ChEMBL lacks the link to when a molecule was actually designed, so a
publication-date split is an **approximation of a prospective test, not a true one**. It
is still far more honest than a random split, and it must be described as what it is.

**2. The screening campaign has no date at all.** `CHEMBL1201862`, the qHTS campaign
that is 79% of our malaria records, returns `year: None` — it is a `DATASET` document,
not a journal article. So the temporal test can only run on the **curated literature
task**. That is our headline task anyway (D-02), but the limitation belongs in the
write-up rather than in a footnote.

**3. Old drugs are not future discoveries.** Tafenoquine is phase 4 today but was first
synthesised in the 1980s, so it belongs on the *training* side of a 2010 cut. Any
molecule must be assigned to a period by its **earliest** appearance, never its latest,
or the test leaks the answer it is meant to measure.

## The part of the question about Pakistan

The question also asked whether we could check a prediction against a figure observed in
a particular country. We cannot, and `docs/DECISIONS.md` D-08 records why: the model
predicts what a molecule does to a parasite in a dish, while national case counts are
driven by mosquitoes, rainfall, bed nets, clinic access, poverty and reporting.

**But the instinct behind it — check against regional reality — does have a form this
data supports.**

Drug resistance is regional and it *is* a property of the parasite. ChEMBL holds
activity measured against named *P. falciparum* strains: **3D7** (chloroquine-sensitive)
against **Dd2**, **W2**, **K1** (multidrug-resistant). MalariaFlow partitions its
datasets this way, which is a point in favour of the approach.

So the checkable version is: **train on sensitive-strain data, test on resistant-strain
data.** If the model transfers, it has learned chemistry that survives resistance — and
*that* is the property which decides whether a compound is useful where resistant strains
dominate, Pakistan included. It is a real, falsifiable, geography-relevant claim, and
unlike case counts it is one the data can actually settle.

## Where this sits

This is **phase 5** in `docs/ROADMAP.md`, and it replaces the narrower known-drugs
holdout described there. That test — hide the known antimalarials, check they rank
highly — is now **Test 2's weaker sibling**: same instinct, but a temporal cut plus
`max_phase` is strictly more informative and no harder to build.

### What has to be built

1. **Capture the document year.** The ingest layer currently keeps no date at all. The
   source plugin already collects `document_chembl_id` for regime labelling; the join to
   document year goes in the same place.
2. **Assign each molecule its earliest year**, never its latest.
3. **A `temporal` splitter plugin**, registered like any other, taking the cut year as a
   parameter — so a study declares `{"name": "temporal", "params": {"cut_year": 2010}}`
   and nothing in the engine learns about 2010.
4. **A `max_phase` lookup**, as an evaluation-time annotation rather than a feature —
   it must never reach the model.

Steps 1 and 2 are prerequisites for anything else here. Step 3 is the test of the
framework claim all over again: if a temporal split needs an engine edit rather than a
new plugin, that is worth knowing.
