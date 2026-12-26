# The actual contribution: joining drug efficacy to epidemiology

*Written 20 December 2026, after the project's centre was stated plainly: predicting
whether a molecule kills a parasite in a dish is a solved, crowded problem and is not
the contribution. Combining drug efficacy with epidemiological data is. The question
the framework should answer is **"will this drug work here, now?"***

This document records what that means for the build, including a design flaw it exposes
in the original contract and a finding about what is actually wired up.

## Finding 1: the novel half is an orphan

Verified by inspection, 20 December 2026:

| Check | Result |
|---|---|
| `who_gho` referenced anywhere in `src/dse/pipeline/` | **No — zero references** |
| `StudyConfig` fields for epidemiology, prevalence, region or resistance | **None** |
| Modules importing `who_gho` | **only `scripts/smoke.py`** |
| `EpidemiologySchema` in the contracts | **Exists** |
| `JoinedDatasetSchema` in the contracts | **Exists** |

So the contract for the join was designed and the WHO ingester was built — it pulls
`MALARIA_EST_INCIDENCE` for 107 countries from 2000 to 2025, computes a three-period
trend per country, and has an `attach_resistance()` that joins on `(region_code, year)`
and records whether each value was measured or imputed.

**The pipeline has never been told any of it exists.** The chemistry half is wired,
tested and benchmarked; the half that makes the project novel is sitting beside it,
unconnected. That is the honest status, and it reframes the completeness estimate in
`docs/ROADMAP.md`: the finished 60% is the commodity part.

## Finding 2: the join as specified cannot work, and the reason is instructive

`JoinedDatasetSchema` documents itself as *"one row per compound-disease-region
triple"*, carrying `activity_label`.

Follow that through. `activity_label` is the dish result — does this compound kill the
parasite in a plate. That outcome **does not change by region**. A compound joined
across fifty regions produces fifty rows with fifty different epidemiology values and
**fifty identical labels**.

A model trained on that table cannot learn anything from the epidemiological columns,
because they carry no information about the thing being predicted.

*(An earlier version of this document also claimed region frequency would become an
exploitable artefact. An independent audit refuted it: in a complete cross product every
compound appears in the same number of region-years, so there is no per-compound
frequency to exploit. The correction is kept visible rather than quietly deleted.)*

The audit did, however, identify two consequences this document had missed, and both are
worse than the one it got wrong. Joining roughly 10³ compounds against roughly 110
region-years inflates the row count about a hundredfold without adding any independent
information, which would make **every bootstrap interval roughly ten times too narrow**.
And because every splitter in `src/dse/splits/` works on **row positions**, a single
compound would occupy about 110 rows and land in **both train and test** — with
`JoinedDatasetSchema` setting `strict = False` and declaring no uniqueness constraint,
nothing would catch it. See [`AUDIT_FINDINGS.md`](AUDIT_FINDINGS.md).

**The general rule this exposes, which should govern the whole design:**

> Epidemiological context is only informative if the thing being predicted itself
> varies by place and time. Attach it to a label that does not, and it is decoration at
> best and leakage at worst.

Dish activity does not vary by region. **Treatment outcome does.** So the stated goal
— *will this drug work here, now* — is not a change of subject from the proposal. It is
the correction that makes the proposal's own join meaningful.

## The architecture this implies

Four layers, with a rule about which may see which.

**Layer 1 — Chemistry. Built.** Molecule → probability it is potent against the
parasite *in vitro*. This is phase 3: AUROC 0.827 on a scaffold split, against a 0.944
noise ceiling. It stays exactly as it is. It is an **input**, not the product.

**Layer 2 — Mechanism. Not built.** Molecule → which resistance mechanism it is exposed
to. This is the hinge, and it is where chemistry and epidemiology actually meet rather
than merely sit in the same table. Resistance is mechanism-specific: chloroquine
failure tracks `pfcrt`, artemisinin failure tracks `pfkelch13`. A molecule's structure
is evidence about which mechanism it depends on, so a compound that has never been
tested in a region can still inherit that region's resistance risk **through its
mechanism**.

**Layer 3 — Epidemiology. Ingester built, unconnected.** `(region, year)` → incidence,
trend, resistance-marker frequency, and whether each was measured or imputed.

**Layer 4 — Decision. Not built.** Combine the three into the answer: for this region
and this year, how likely is this drug to work.

### The rule that keeps this honest

**Layer 3 must never reach Layer 1's feature matrix.** Epidemiological values enter
only at Layer 4, after a molecule has been scored on chemistry alone. Concatenating
region statistics onto 2048 fingerprint bits is precisely the mistake Finding 2
describes, and the architecture should make it awkward rather than rely on remembering
not to.

> **Implemented, 23 December 2026 — D-17.** This paragraph was prose until now, which is
> to say it was exactly the "relying on remembering" it warns against.
> `src/dse/contracts/layers.py` gives each layer a column-name namespace (`fp_`/`desc_`,
> `mech_`, `epi_`) and refuses a column named as another layer's;
> `FeatureMatrix.__post_init__` runs the check, so an epidemiology column cannot enter
> chemistry features by being appended and forgotten about. `namespace_columns` applies
> the prefix where a table becomes features, leaving join keys alone.
>
> Two limits are recorded rather than glossed over. A column matching no namespace is
> allowed through, because featuriser plugins name their own outputs. And a deliberate
> rename — `epi_prevalence` to `desc_prevalence` — defeats the check, which nothing in
> the code can distinguish from a genuine descriptor. The wall stops the accident, not a
> determined bypass, and `tests/boundary/test_layer_separation.py` pins that limit as a
> test so no later report can overstate it.

## Why this is a contribution rather than a repackaging

The claim is cross-resistance prediction for molecules with no local data: *a compound
structurally similar to chloroquine should be predicted to fail where chloroquine
already fails, even though nobody has tested it there.*

That is a falsifiable, regional, time-stamped prediction. It is the thing a supervisor
can ask about and the thing a paper can be built on, and it is not what a molecular
activity model produces.

**This novelty claim is not yet verified and must not be asserted until it is.**
Molecular activity prediction is saturated; geographically-resolved drug prioritisation
is thinner but not empty. Step one is a literature check, and if the claim is already
occupied the design survives — the contribution becomes the framework that makes it
reproducible across diseases, which is what the framework pivot was for.

## Data availability: checked 22 December 2026, and the answer is yes

The design rested on an unverified assumption: that recorded treatment failure is
obtainable by region and year. It was checked against three sources. Two answers were
negative and the third settles it.

**WHO Global Health Observatory: no.** Of 3,099 indicators, 38 relate to malaria, and
not one reports treatment failure. The closest are `MALARIA_TREATMENT_COVERAGE` and
`MALARIA_ACT_TREATED`, which count *how many people were treated*, never *whether the
treatment worked*. This is worth stating plainly because `who_gho.py` already pulls from
GHO, and it would have been easy to assume the outcome data was sitting beside the
incidence data. It is not.

**WWARN, now hosted by IDDO: yes, but not openly.** 285,082 individual patient records
across 70 countries. Access needs a written application naming the variables and the
research plan, review by the IDDO Data Access Committee or the original contributors,
and a signed Data Use Agreement before anything is released. Free, but gated, and on a
timeline nobody states. Not something to build a pipeline against without starting the
application first.

**WHO Malaria Threats Map: yes, and openly.** This is the source the design should use.
It publishes four databases; the relevant theme is *Antimalarial drug efficacy and
resistance*, which contains four datasets:

| Dataset | What it gives us |
|---|---|
| **Therapeutic efficacy studies** | **recorded treatment failure — the validation target** |
| **Molecular marker studies** | resistance markers — the Layer 2 input |
| Ongoing therapeutic efficacy studies | studies not yet reported |
| Ongoing molecular marker studies | as above |

**Data periods: 1993–2026**, filterable by location, last updated 10 December 2026.

> **Correction, 26 December 2026 — that range belongs to one of the two datasets.**
> Both downloads are now in hand and were measured rather than read off the filter. The
> **marker** database runs 1993–2024; the **therapeutic efficacy** database runs
> **2010–2025**. The lookback-window question below can therefore be answered from
> markers over thirty years, but from clinical outcomes over only fifteen — and the
> back-test needs the outcomes. Three paragraphs down, "thirty-three years is far more
> than the temporal design needs" is true of `pi` and overstated for `phi`. What the files
> actually contain is in [`WHO_THREATS_MAP.md`](WHO_THREATS_MAP.md).

Thirty-three years is far more than the temporal design needs, and it means the
lookback-window question — one month, one year, five, ten — can actually be answered
from data rather than argued about.

**The barrier was procedural, not technical, and it is now cleared.** The downloads were
completed by the project owner on 26 December 2026 and are read by
`dse.ingest.who_threats_map`. The paragraph below stands as the record of why it had to be
them and not Claude.

**The one barrier is procedural, not technical.** The download is a three-step dialogue:
select data, enter personal details, accept terms and conditions. Steps two and three
need the project owner personally; they are not Claude's to complete. Once the files are
downloaded they can be committed or cached like any other source.

## What remains to be checked before building
1. **At what granularity does the efficacy dataset report?** Site-level or country-level,
   and with what denominator. The filter offers location, but the column layout is unseen
   until a file is downloaded.
2. **What time granularity?** The contracts assume years. Resistance moves over years,
   so that may hold — but it is an assumption currently baked into a schema rather than
   a decision anyone made deliberately.
3. **Does the literature already cover this?** Per above.

## Relationship to the other validation work

`docs/VALIDATION_DESIGN.md` describes a temporal holdout — train to 2010, predict what
came after, check against clinical advancement. That tests **Layer 1**, and it stands.

This document describes what Layers 2 to 4 are for, and they are tested the way the
goal itself was stated: hide a region-year whose outcome is on record, predict it from
earlier context only, and compare. The lookback window — one month, one year, five,
ten — is not a parameter to tune but **evidence about which process dominates**: a month
is mosquito breeding, a decade is resistance evolving. Which window wins is a finding.
