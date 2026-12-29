"""WHO Malaria Threats Map ingestion: the first measured Layer 3 rows the project has had.

Until this module, Layer 3 had a *shape* and no contents.  :mod:`dse.decision.assemble`
could take marker frequencies and refuse sensibly when they were missing, but every
frequency it had ever seen was written by a test.  The Malaria Threats Map supplies two
databases that change that, and they are not interchangeable:

``MTM_MOLECULAR_MARKER_STUDY``
    2 993 surveys, 1993-2024, 75 countries, *P. falciparum* only.  Genotype proportions
    per survey.  This is ``pi`` -- how common each allele is in one place in one year.

``MTM_THERAPEUTIC_EFFICACY_STUDY``
    1 723 study arms, 2010-2025, 71 countries.  Patients treated and followed, and the
    fraction whose treatment failed.  This is **not** ``phi``; see
    :class:`~dse.contracts.schemas.TreatmentEfficacySchema` for why, and
    :func:`anchor_phi_from_efficacy` for the one step from here to there that the data
    supports.

What the marker database actually covers
----------------------------------------
Four marker types, and no others::

    Pfkelch13                         1 852 surveys   ->  pfk13, by codon
    Pfmdr1 amplifications               477 surveys   ->  pfmdr1, copy number
    Pfplasmepsin 2-3 amplifications     454 surveys   ->  pfplasmepsin2-3, copy number
    Pfcrt K76T                          210 surveys   ->  pfcrt, the K76T codon only

This is narrower than the mechanism knowledge base, which grades markers in seven genes.
There is no ``pfdhfr`` or ``pfdhps`` here, so sulfadoxine-pyrimethamine gets no measured
frequency; there are no ``pfmdr1`` *point* mutations, so lumefantrine's ``N86`` wild-type
selection gets none either.  ``docs/WHO_THREATS_MAP.md`` lists which drugs this leaves
reachable.  The gap is in the source, not in the join, and it is not papered over here.

Three things this module refuses to do quietly
----------------------------------------------
**It does not treat an unreported allele as absent.**  That step is
:func:`declare_unobserved_absent`, it is opt-in, and it applies only to surveys that
resolved their genotypes completely.  An allele missing from a partially-reported survey
is unknown, and ``assemble_component`` already refuses on unknown rather than reading it
as zero -- which is the whole reason Layer 4 exists.

**It does not reinterpret a genotype label.**  ``unspecified`` and ``others`` appear 45
times in the source.  They are not alleles; they are the survey saying it did not resolve
the rest.  They mark their survey unresolved and are never emitted as a mutation.

**It does not pool denominators across surveys that could not have reported the allele.**
A frequency aggregated over a country-year is weighted by isolates genotyped, and an
allele's denominator counts only the surveys that either reported it or resolved
completely.  Including a survey that never looked would shrink a real frequency towards
zero, which again makes ignorance read as good news.
"""

from __future__ import annotations

import logging
import math
import re
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Final

import pandas as pd

from dse.contracts.schemas import MarkerFrequencySchema, TreatmentEfficacySchema

logger = logging.getLogger(__name__)

#: WHO's required attribution.  Reproduced wherever these rows are published.
WHO_CITATION: Final[str] = (
    "WHO, Malaria Threats Map, https://apps.who.int/malaria/maps/threats/ "
    "(accessed 26 December 2026)"
)

#: ``MM_TYPE`` as the source writes it, mapped to the gene symbol the mechanism knowledge
#: base uses.  A type absent from this mapping is dropped with a warning rather than
#: guessed at: a wrong gene symbol would join silently to the wrong drug.
MM_TYPE_TO_GENE: Final[dict[str, str]] = {
    "Pfkelch13": "pfk13",
    "Pfmdr1 amplifications": "pfmdr1",
    "Pfplasmepsin 2-3 amplifications": "pfplasmepsin2-3",
    "Pfcrt K76T": "pfcrt",
}

#: Marker types that report copy number rather than a codon.  The knowledge base records
#: these with a null ``mutation``, so the label ``MC`` ("multiple copies") maps to null.
AMPLIFICATION_TYPES: Final[frozenset[str]] = frozenset(
    {"Pfmdr1 amplifications", "Pfplasmepsin 2-3 amplifications"}
)

#: What each gene is *measured as* in this download, in the knowledge base's own
#: ``mutation_kind`` vocabulary.  Derived from :data:`MM_TYPE_TO_GENE` and
#: :data:`AMPLIFICATION_TYPES` rather than written out, so a download that starts carrying
#: ``pfmdr1`` point mutations changes this map by changing those.
#:
#: This exists because a frequency table keyed by *gene* cannot say which kind of change it
#: counted, and the knowledge base grades the same gene by different kinds for different
#: drugs: ``pfmdr1`` copy number is mefloquine's marker, while lumefantrine and amodiaquine
#: are graded against ``pfmdr1`` **point mutations**, which this download does not carry at
#: all.  :func:`dse.decision.assemble.resolve_component_marker` takes this map and refuses
#: the mismatch; without it the gene symbol matches and one drug's marker silently stands
#: in for another's.  ``docs/REVIEW_PR8.md`` records the back-test that did exactly that.
MEASURED_MUTATION_KIND: Final[dict[str, str]] = {
    gene: ("copy_number_amplification" if mm_type in AMPLIFICATION_TYPES else "point_mutation")
    for mm_type, gene in MM_TYPE_TO_GENE.items()
}

#: The whole of the ``Pfcrt K76T`` vocabulary is ``{"WT", "Pfcrt"}``: the survey reports
#: presence of the K76T mutant, and names it after the gene.  Spelling it ``K76T`` is what
#: lets it join to the knowledge base, which grades the codon, not the gene.
PFCRT_MUTANT_LABEL: Final[str] = "Pfcrt"
PFCRT_MUTATION: Final[str] = "K76T"

#: The wild-type class.  Never emitted as a mutation: ``assemble_component`` derives the
#: wild-type mass as one minus the accepted alleles, so a ``WT`` row here would be counted
#: twice.  It is read only to check that a survey's proportions account for everything.
WILD_TYPE_LABEL: Final[str] = "WT"

#: Copy-number mutant label.
MULTIPLE_COPIES_LABEL: Final[str] = "MC"

#: Whether ``TREATMENT_FAILURE_PP`` and ``TREATMENT_FAILURE_KM`` count recrudescence only.
#: **They do.**  WHO's methods text for the database this download extracts states that
#: studies carry "polymerase chain reaction (PCR)-correction to distinguish between
#: treatment failures caused by reinfection from those caused by recrudescence", and Annex
#: 2 of the 2020 *Report on antimalarial drug efficacy, resistance and response* repeats
#: the paragraph directly over the published rates.  Ten arms checked against four
#: open-access source papers match those papers' PCR-corrected figures and denominators.
#: ``docs/PCR_CORRECTION.md`` holds the evidence and the four limits on it.  This constant
#: exists so the finding travels with the code: a future download that changes the method
#: changes this line, and :data:`PCR_CORRECTION_SOURCE` says where to re-check.
TREATMENT_FAILURE_IS_PCR_CORRECTED: Final[bool] = True

#: Where :data:`TREATMENT_FAILURE_IS_PCR_CORRECTED` was established, for re-checking.
PCR_CORRECTION_SOURCE: Final[str] = (
    "WHO, Global database on antimalarial drug efficacy and resistance, "
    "https://www.who.int/teams/global-malaria-programme/case-management/"
    "drug-efficacy-and-resistance/antimalarial-drug-efficacy-database "
    "(accessed 26 December 2026); see docs/PCR_CORRECTION.md"
)

#: Species whose recurrences may be a **relapse** from a dormant liver stage.  Genotyping
#: separates recrudescence from reinfection; it cannot separate either from a relapse, so
#: a "PCR-corrected" failure rate for these species is not the recrudescence-only quantity
#: that :data:`TREATMENT_FAILURE_IS_PCR_CORRECTED` asserts for *P. falciparum*.  312 of
#: the download's 1 714 arms are one of these.  ``phi`` is a probability that a drug
#: fails, so a relapse rate must not be read into it:
#: :func:`anchor_phi_from_efficacy` refuses rather than returning a number that would look
#: like every other ``phi`` in the project.
RELAPSING_SPECIES: Final[frozenset[str]] = frozenset({"P. vivax", "P. ovale"})

#: Labels that mean "the survey did not resolve this", not "this allele".
GENOTYPE_SENTINELS: Final[frozenset[str]] = frozenset({"unspecified", "others", "other", ""})

#: One amino-acid substitution, the only mutant label shape that names a single genotype
#: class: wild-type residue, codon number, mutant residue.  Anything else -- ``C580Y/R561H``,
#: ``E461G&C580Y``, ``M579T-N657H/R597G-T677S``, or a truncation such as ``581D`` or
#: ``K479`` -- names more than one class or names none, and :func:`_is_single_class` is how
#: :func:`survey_resolution` tells them apart.  Matching on a shape rather than on a list of
#: separators is deliberate: the source uses ``/`` 31 times and ``&`` 39 times to join
#: codons and ``-`` *inside* a compound (``M579T-N599H-N657H/M579T-N657H-K658E``), so a
#: separator list is a guess about the next download and a shape is not.
_SINGLE_CODON: Final[str] = r"^[A-Z]\d+[A-Z]$"

#: How far a survey's proportions may fall from 100% and still count as resolved.
#:
#: 0.6 percentage points, chosen from the **gap in the data** rather than from a rounding
#: argument.  Sorted, the deviations ``|total - 1|`` across the 2 983 survey-genes run
#: 0.000, 0.001, 0.002, 0.003 and then jump straight to 0.010: nothing at all lies between
#: 0.003 and 0.010, so every tolerance in that interval gives the identical split, and
#: 0.006 sits in the middle of it.  Above the gap the deviations keep climbing to 0.3161,
#: which is a survey that does not partition its isolates rather than one that rounded.
#:
#: An earlier docstring justified the figure as rounding headroom.  That arithmetic does not
#: work and is not the reason: the source rounds percentages to two decimals, so each class
#: carries at most 0.005 pp of rounding error and a dozen classes bound the total at 0.06 pp
#: -- 0.0006 as a fraction, a tenth of the tolerance set here.
PROPORTION_CLOSURE_TOLERANCE: Final[float] = 0.006

_MARKER_STUDY_SHEET: Final[str] = "MM_StudyInfo"
_MARKER_MUTATION_SHEET: Final[str] = "MM_geneMutations"
_EFFICACY_SHEET: Final[str] = "Data"


class ThreatsMapError(ValueError):
    """The workbook is not the one this module knows how to read."""


def _require_columns(frame: pd.DataFrame, columns: tuple[str, ...], where: str) -> None:
    missing = [name for name in columns if name not in frame.columns]
    if missing:
        raise ThreatsMapError(
            f"{where} is missing {missing}. This module reads the Malaria Threats Map "
            f"download as published; a workbook whose columns have moved is not it."
        )


def _read_sheet(path: Path | str, sheet: str) -> pd.DataFrame:
    try:
        frame = pd.read_excel(path, sheet_name=sheet, dtype=object)
    except ValueError as error:  # pragma: no cover - pandas wraps the sheet lookup
        raise ThreatsMapError(f"{path} has no sheet {sheet!r}: {error}") from error
    frame.columns = [str(name).strip() for name in frame.columns]
    return frame


def _percent_to_fraction(value: object) -> float | None:
    """The source stores percentages as *strings*.  Every one of them, in every column."""
    if value is None or (isinstance(value, float) and pd.isna(value)):
        return None
    try:
        percent = float(str(value).strip())
    except (TypeError, ValueError):
        return None
    # ``float("nan")`` succeeds, so a cell holding the *text* "nan" -- which this workbook
    # does use, nine times, in TREATMENT_FAILURE_PP -- would otherwise pass the parse and
    # travel on as a quiet NaN. The contract here is a number or nothing.
    if not math.isfinite(percent):
        return None
    return percent / 100.0


def _normalise_genotype(genotype: object, mm_type: str) -> tuple[str | None, str]:
    """Map one source genotype label to ``(mutation, kind)``.

    ``kind`` is one of ``"mutant"``, ``"wild_type"`` or ``"unresolved"``.  ``mutation`` is
    ``None`` for wild type, for unresolved labels, and for copy-number amplifications --
    the last because the knowledge base grades those with a null codon, so a non-null
    label here would fail to join.
    """
    label = "" if genotype is None else str(genotype).strip()
    if label.casefold() in GENOTYPE_SENTINELS:
        return None, "unresolved"
    if label.upper() == WILD_TYPE_LABEL:
        return None, "wild_type"
    if mm_type in AMPLIFICATION_TYPES:
        # Copy number has one mutant label and no codon, so anything else is a class this
        # module does not recognise -- which is a reason to stop, not to guess.
        return None, "mutant" if label.upper() == MULTIPLE_COPIES_LABEL else "unresolved"
    if mm_type == "Pfcrt K76T":
        if label == PFCRT_MUTANT_LABEL:
            return PFCRT_MUTATION, "mutant"
        return None, "unresolved"
    return label, "mutant"


def _is_single_class(mutation: object) -> bool:
    """Does this mutant label name exactly one genotype class?

    A null label does -- copy-number amplification, which the knowledge base grades with a
    null codon.  Otherwise the label must be one substitution; see :data:`_SINGLE_CODON`.
    """
    if mutation is None or (isinstance(mutation, float) and pd.isna(mutation)):
        return True
    return bool(re.match(_SINGLE_CODON, str(mutation).strip()))


def resolve_marginal_totals(studies: pd.DataFrame) -> pd.DataFrame:
    """Drop a repeated allele's row where it is a **marginal total**, not an observation.

    43 surveys in the download -- every one of them ``pfk13`` in Uganda 2023 or 2024 --
    report the same allele twice at different proportions.  Survey 104581 is the shape of
    all of them::

        A675V        7.18      <- the A675V-only class
        A675V        8.29      <- A675V *including* the mixed infection below
        A675V/C469Y  1.10
        C469Y       23.76
        R622I        0.00
        WT          67.96      total: 108.29%

    The larger row is not a second observation of different isolates; it is the marginal
    total of the smaller row and the compound classes containing that allele.  Two facts
    establish it rather than assume it, and both were checked against the committed
    workbook: in 42 of the 43 the larger value equals the smaller plus the compound rows
    naming that allele to the published precision, and in **43 of 43** the survey's
    proportions close to 1.000 once the larger row is removed, where none of them closed
    before.

    So the test applied here is closure itself, which is why this is a reading decision and
    not an interpretation: a row is dropped only when dropping it turns a survey that did
    not account for its isolates into one that accounts for them exactly.  Summing the pair
    instead -- which is what this module used to do -- published Uganda 2023 ``A675V`` at
    0.2222 where the partition gives 0.0984, a 2.26x overstatement, and left 43 surveys
    looking like data defects when the defect was in the reading.

    A repeated allele that this test does **not** explain is left alone.  It stays two
    contradictory measurements of one quantity, :func:`survey_resolution` refuses to let its
    survey declare anything absent, and :func:`build_marker_frequencies` refuses to publish
    that allele for that survey.
    """
    if studies.empty:
        return studies.copy()
    mutant = studies[studies["genotype_kind"] == "mutant"]
    counts = mutant.groupby(["ID", "marker_gene", "mutation"], dropna=False)["proportion"]
    repeated = mutant[counts.transform("size") > 1]
    if repeated.empty:
        return studies.copy()

    drop: list[object] = []
    for (study_id, gene), rows in repeated.groupby(["ID", "marker_gene"], dropna=False):
        survey = studies[(studies["ID"] == study_id) & (studies["marker_gene"] == gene)]
        total = float(survey["proportion"].sum())
        if abs(total - 1.0) <= PROPORTION_CLOSURE_TOLERANCE:
            continue  # it already closes, so nothing needs explaining away
        for _, pair in rows.groupby("mutation", dropna=False):
            if len(pair) < 2:
                continue
            largest = pair["proportion"].idxmax()
            without = total - float(survey.loc[largest, "proportion"])
            if abs(without - 1.0) <= PROPORTION_CLOSURE_TOLERANCE:
                drop.append(largest)
    if not drop:
        return studies.copy()
    logger.info(
        "dropped %d repeated-allele rows that are marginal totals: each survey's "
        "proportions close to 100%% once removed, and did not before",
        len(drop),
    )
    return studies.drop(index=drop).reset_index(drop=True)


def read_marker_studies(path: Path | str) -> pd.DataFrame:
    """Join the workbook's two marker sheets into one row per survey per genotype class.

    The source is relational: ``MM_StudyInfo`` carries place, year and sample size;
    ``MM_geneMutations`` carries the genotype proportions, keyed by study id.  Neither is
    usable alone.  The returned frame is deliberately *raw* -- normalised labels, but no
    aggregation, no zero-filling and no schema -- so that every later decision is visible
    as its own function rather than buried in a reader.

    The one exception is :func:`resolve_marginal_totals`, which runs here rather than being
    opt-in because reading a published marginal total as a second observation is a
    *misreading* and not an inference, and because leaving it opt-in would mean every
    caller that forgot it published Uganda's ``A675V`` at 2.26x the partition.  It is a
    named function with its own tests, so it is still visible as a step.
    """
    info = _read_sheet(path, _MARKER_STUDY_SHEET)
    mutations = _read_sheet(path, _MARKER_MUTATION_SHEET)
    _require_columns(
        info,
        ("ID", "MM_TYPE", "ISO2", "YEAR_START", "SAMPLE_SIZE", "DATA_SOURCE"),
        _MARKER_STUDY_SHEET,
    )
    _require_columns(mutations, ("ID", "GENOTYPE", "PROPORTION"), _MARKER_MUTATION_SHEET)

    unknown = set(info["MM_TYPE"].dropna().unique()) - set(MM_TYPE_TO_GENE)
    if unknown:
        logger.warning(
            "dropping %d marker survey rows of unmapped type %s: a gene symbol guessed "
            "here would join to the wrong drug",
            int(info["MM_TYPE"].isin(unknown).sum()),
            sorted(unknown),
        )

    joined = mutations.merge(info, on="ID", how="inner", validate="many_to_one")
    joined = joined[joined["MM_TYPE"].isin(MM_TYPE_TO_GENE)].copy()

    normalised = [
        _normalise_genotype(row.GENOTYPE, str(row.MM_TYPE))
        for row in joined.itertuples(index=False)
    ]
    joined["marker_gene"] = joined["MM_TYPE"].map(MM_TYPE_TO_GENE)
    joined["mutation"] = [item[0] for item in normalised]
    joined["genotype_kind"] = [item[1] for item in normalised]
    joined["proportion"] = [_percent_to_fraction(value) for value in joined["PROPORTION"]]
    joined["region_code"] = joined["ISO2"].astype(str).str.strip()
    joined["year"] = pd.to_numeric(joined["YEAR_START"], errors="coerce").astype("Int64")
    joined["denominator"] = pd.to_numeric(joined["SAMPLE_SIZE"], errors="coerce").astype("Int64")
    joined["source"] = joined["DATA_SOURCE"].fillna("WHO Malaria Threats Map").astype(str)

    kept = joined.dropna(subset=["proportion", "year", "denominator"])
    dropped = len(joined) - len(kept)
    if dropped:
        logger.warning("dropped %d marker rows with no usable proportion, year or size", dropped)
    return resolve_marginal_totals(kept.reset_index(drop=True))


def survey_resolution(studies: pd.DataFrame) -> pd.DataFrame:
    """Per survey and gene: did it account for every parasite it genotyped?

    A survey is *resolved* when it used no ``unspecified``/``others`` label, named no
    genotype class it cannot assign to one allele, reported no allele twice, and its
    proportions close to one within :data:`PROPORTION_CLOSURE_TOLERANCE`.  Only a resolved
    survey can support the claim "this allele was looked for and was not there", which is
    what :func:`declare_unobserved_absent` needs and what nothing else may assume.

    Two of those four columns are computed the way they are because the obvious spelling is
    wrong, and both ways of being wrong were in this file:

    ``compound``
        Tested with :func:`_is_single_class`, on the *shape* of the label, not by looking
        for ``/``.  The download joins codons with ``&`` 39 times as well as with ``/`` 31
        times -- ``E461G&C580Y``, ``R561H&C580Y``, ``Y493H&C580Y`` -- and a ``/``-only test
        called all 37 of those surveys resolved.  Five of them then declared a validated
        allele absent while reporting that very allele inside an undetected compound:
        surveys 1449 and 1498 declared ``C580Y`` absent from Indonesia 2015 while reporting
        ``E461G&C580Y`` in 0.9% of 106 isolates.  That is the failure D-24's second
        sub-decision exists to prevent, and a separator list is what let it through.
    ``repeated``
        Computed over **non-null** mutations only.  ``_normalise_genotype`` returns a null
        mutation for a wild-type row and for a copy-number amplification, so
        ``muts.astype(str).duplicated()`` makes a survey's ``WT`` row collide with its
        ``MC`` row on the string ``"None"``.  That spelling flagged 455 survey-genes as
        repeating an allele when they repeated nothing, marked 400 of them unresolved, and
        so undid most of the copy-number absence declaration it was committed alongside:
        ``pfmdr1`` fell from 475 resolved surveys to 305 and ``pfplasmepsin2-3`` from 446
        to 216.  It is the same null collision, one function over.
    """
    grouped = studies.groupby(["ID", "marker_gene"], dropna=False)
    summary = grouped.agg(
        total=("proportion", "sum"),
        unresolved=("genotype_kind", lambda kinds: bool((kinds == "unresolved").any())),
        compound=("mutation", lambda muts: bool((~muts.map(_is_single_class)).any())),
        repeated=("mutation", lambda muts: bool(muts.dropna().duplicated().any())),
    ).reset_index()
    summary["closes"] = (summary["total"] - 1.0).abs() <= PROPORTION_CLOSURE_TOLERANCE
    # A survey that lists one allele twice has not partitioned its isolates, whatever its
    # proportions add to, so it cannot say an allele was looked for and was absent.
    # ``resolve_marginal_totals`` has already removed the repeats that were a marginal
    # total rather than a second observation, so what reaches here is unexplained.
    summary["is_resolved"] = (
        summary["closes"] & ~summary["unresolved"] & ~summary["compound"] & ~summary["repeated"]
    )
    return summary


def declare_unobserved_absent(
    studies: pd.DataFrame,
    *,
    alleles: Mapping[str, Iterable[str | None]],
) -> pd.DataFrame:
    """Add explicit zero rows for alleles a *resolved* survey looked for and did not find.

    This exists because ``assemble_component`` refuses when an accepted allele has no row,
    and says so: "Supply an explicit zero with its denominator if that is what the survey
    found."  For a survey that resolved every parasite it genotyped, that *is* what it
    found -- a ``pfk13`` survey reporting ``WT`` 95.8% and ``Y493C`` 4.2% has accounted for
    all 24 isolates, so ``C580Y`` was absent, not unexamined.

    It is a separate, opt-in function and not part of reading, because it is the one step
    here that adds a claim the source did not write down.  Surveys that did not resolve
    get nothing: their silence stays silence, and the refusal downstream is correct.

    ``alleles`` maps gene to the alleles a resolved survey of that gene is taken to have
    examined.  Pass the knowledge base's graded alleles; passing a wider set would assert
    absence for codons nobody grades.
    """
    if studies.empty:
        return studies.copy()

    resolution = survey_resolution(studies)
    resolved = {
        (row.ID, row.marker_gene)
        for row in resolution.itertuples(index=False)
        if bool(row.is_resolved)
    }
    # Only the *mutant* rows count as "already reported".  ``_normalise_genotype`` returns a
    # null mutation for a wild-type row AND for a copy-number amplification, because the
    # knowledge base grades amplifications with a null codon.  Keying on the mutation alone
    # therefore let a survey's ``WT`` row occupy the key the amplification zero needed, so
    # no copy-number allele was ever declared absent: 496 resolved ``pfmdr1`` and
    # ``pfplasmepsin2-3`` surveys that found no amplification emitted nothing, Layer 4 could
    # answer only where resistance had been found, and a country-year mixing both kinds of
    # survey published a frequency over the wrong denominator -- VN 2019 ``pfmdr1`` as
    # 0.0245 of 372 isolates where the evidence gives 0.0062 of 1 474, a 3.96x overstatement.
    reported = {
        (row.ID, row.marker_gene, row.mutation)
        for row in studies.itertuples(index=False)
        if row.genotype_kind == "mutant"
    }
    context = (
        studies.drop_duplicates(subset=["ID", "marker_gene"])
        .set_index(["ID", "marker_gene"])[
            ["region_code", "year", "denominator", "source", "MM_TYPE"]
        ]
        .to_dict("index")
    )

    additions: list[dict[str, object]] = []
    for study_id, gene in sorted(resolved, key=lambda item: (str(item[0]), str(item[1]))):
        for allele in alleles.get(gene, ()):
            if (study_id, gene, allele) in reported:
                continue
            base = context[(study_id, gene)]
            additions.append(
                {
                    "ID": study_id,
                    "MM_TYPE": base["MM_TYPE"],
                    "marker_gene": gene,
                    "mutation": allele,
                    "genotype_kind": "mutant",
                    "proportion": 0.0,
                    "region_code": base["region_code"],
                    "year": base["year"],
                    "denominator": base["denominator"],
                    "source": base["source"],
                }
            )
    if not additions:
        return studies.copy()
    logger.info(
        "declared %d allele-survey pairs absent from %d resolved surveys",
        len(additions),
        len(resolved),
    )
    return pd.concat([studies, pd.DataFrame(additions)], ignore_index=True)


def build_marker_frequencies(studies: pd.DataFrame) -> pd.DataFrame:
    """Aggregate surveys to one row per region, year, gene and allele.

    Site-level surveys become a country-year frequency weighted by isolates genotyped,
    which is the only weighting that treats a 400-isolate survey differently from a
    4-isolate one.  The denominator is the sum over the surveys contributing to *that
    allele*, so an allele reported by one of three surveys does not silently acquire the
    other two's isolates.  Wild-type rows are dropped: ``assemble_component`` derives the
    wild-type class as one minus the accepted alleles, and a ``WT`` row would double it.
    """
    mutant = studies[studies["genotype_kind"] == "mutant"].copy()
    if mutant.empty:
        return MarkerFrequencySchema.validate(_empty_marker_frame())

    # One row per survey per allele before pooling, or a survey's isolates enter the
    # denominator once per row rather than once: summing row denominators published Uganda
    # 2023's ``A675V`` over 8 493 isolates when 4 757 were genotyped, and ``denominator`` is
    # the column ``assemble_component``'s ``minimum_denominator`` guard is calibrated on, so
    # inflating it defeats the guard that keeps an n=1 survey from moving a decision.
    #
    # A survey that still reports one allele twice here is one whose repeat
    # ``resolve_marginal_totals`` could not explain as a marginal total.  Its two rows are
    # contradictory measurements of one quantity, so that allele is **dropped for that
    # survey** rather than summed or averaged.  Summing was this module's previous answer
    # and it is the wrong one: it preserves a figure the survey's own arithmetic refutes --
    # the surveys that repeat an allele are precisely the ones whose proportions exceed
    # 100%, so the sum is the excess.  Averaging is worse, because it picks one of two
    # numbers that cannot both be right and reports it as a measurement.  The survey's other
    # alleles are unaffected: each of those is a single unambiguous report.
    contradictory = (
        mutant.groupby(["ID", "marker_gene", "mutation"], dropna=False)["proportion"].transform(
            "size"
        )
        > 1
    )
    if contradictory.any():
        offenders = mutant.loc[contradictory, ["ID", "marker_gene", "mutation"]].drop_duplicates()
        logger.warning(
            "dropping %d allele-survey pairs reported more than once with no marginal-total "
            "reading: %s. Two proportions for one allele in one survey are not a frequency.",
            len(offenders),
            offenders.to_dict("records")[:5],
        )
        mutant = mutant[~contradictory]
        if mutant.empty:
            return MarkerFrequencySchema.validate(_empty_marker_frame())

    per_survey = (
        mutant.groupby(["ID", "region_code", "year", "marker_gene", "mutation"], dropna=False)
        .agg(
            proportion=("proportion", "sum"),
            denominator=("denominator", "max"),
            source=("source", "first"),
        )
        .reset_index()
    )
    mutant = per_survey
    mutant["weighted"] = mutant["proportion"].astype(float) * mutant["denominator"].astype(float)
    grouped = mutant.groupby(["region_code", "year", "marker_gene", "mutation"], dropna=False)
    out = grouped.agg(
        weighted=("weighted", "sum"),
        denominator=("denominator", "sum"),
        source=("source", _summarise_sources),
    ).reset_index()
    out["marker_frequency"] = out["weighted"] / out["denominator"]
    # Not clipped.  A frequency above one means the rows double-count, mix loci or come from
    # different denominators, and ``assemble_component`` refuses exactly this with "this is a
    # data defect and is not clipped" -- a reader that silently clipped would hand its
    # consumer a defect dressed as a measurement.  The clip that used to sit here was in fact
    # concealing the within-survey duplicates fixed above: with those collapsed, nothing in
    # the real file reaches 1.0 from below, so this raise is reachable only by a new defect.
    impossible = out[out["marker_frequency"] > 1.0]
    if not impossible.empty:
        worst = impossible.nlargest(1, "marker_frequency").iloc[0]
        raise ThreatsMapError(
            f"{worst['marker_gene']} {worst['mutation']} in {worst['region_code']} "
            f"{int(worst['year'])} aggregates to {worst['marker_frequency']:.4f}, which is "
            "not a frequency. The contributing surveys double-count, mix loci, or report "
            "against different denominators."
        )
    out["is_imputed"] = False
    out = out.drop(columns=["weighted"])
    out["year"] = out["year"].astype(int)
    out["denominator"] = out["denominator"].astype(int)
    validated: pd.DataFrame = MarkerFrequencySchema.validate(out)
    return validated


def build_wild_type_fractions(studies: pd.DataFrame) -> pd.DataFrame:
    """Per region, year and gene: the fraction of isolates that carried **no** mutation.

    This is the quantity :func:`anchor_phi_from_efficacy` has to see, and it is not
    recoverable from :func:`build_marker_frequencies`.  That table holds one row per
    *graded* allele, so summing it answers "how much of this locus is an allele the
    knowledge base grades", not "how much of it is mutant".  The two differ by every
    ungraded codon, and in Ethiopia 2022 they differ by a factor of 190.

    Reading the survey's own ``WT`` proportion instead cannot double-count and needs no
    knowledge base, so a region-year is judged by what the survey saw rather than by what
    the project happens to have graded.

    **A survey with no ``WT`` row is not a survey with no information**, and reading it as
    one was the same defect a second time.  295 survey-genes in the download report no
    wild-type class at all, and they are not a random sample: 281 of them close to 100%
    across their mutant classes alone, which is a survey stating that *every* isolate it
    genotyped carried a mutation.  Pooling only the rows labelled ``WT`` dropped all of
    them, so Thailand 2017 published a wild-type fraction of **1.000** while 36 of its 51
    genotyped isolates carried a ``pfk13`` mutation, and 41 ``pfk13`` region-years were
    overstated the same way.  A survey that closes without a ``WT`` row therefore
    contributes a wild-type fraction of **zero** with its full denominator.

    A survey that reports no ``WT`` row and does **not** close has not said what its
    wild-type share was, so ``unknown_surveys`` counts it and
    :func:`anchor_phi_from_efficacy` refuses the region-year rather than pooling around it.
    Silence is not evidence of absence here any more than it is in
    :func:`declare_unobserved_absent`.
    """
    if studies.empty:
        return _empty_wild_type_frame()
    resolution = survey_resolution(studies).set_index(["ID", "marker_gene"])
    per_survey = studies.groupby(["ID", "marker_gene"], dropna=False).agg(
        region_code=("region_code", "first"),
        year=("year", "first"),
        denominator=("denominator", "max"),
        reports_wild_type=("genotype_kind", lambda kinds: bool((kinds == "wild_type").any())),
    )
    reported = (
        studies[studies["genotype_kind"] == "wild_type"]
        .groupby(["ID", "marker_gene"], dropna=False)["proportion"]
        .sum()
    )
    per_survey = per_survey.join(resolution[["closes"]]).join(reported.rename("fraction"))
    # No ``WT`` row and the mutant classes account for everything -> wild type is zero.
    # No ``WT`` row and they do not -> the survey never said, and the region-year is marked.
    per_survey["unknown"] = ~per_survey["reports_wild_type"] & ~per_survey["closes"]
    per_survey.loc[~per_survey["reports_wild_type"] & per_survey["closes"], "fraction"] = 0.0
    per_survey = per_survey.reset_index()

    usable = per_survey[~per_survey["unknown"]].copy()
    usable["weighted"] = usable["fraction"].astype(float) * usable["denominator"].astype(float)
    pooled = (
        usable.groupby(["region_code", "year", "marker_gene"], dropna=False)
        .agg(weighted=("weighted", "sum"), denominator=("denominator", "sum"))
        .reset_index()
    )
    unknown = (
        per_survey.groupby(["region_code", "year", "marker_gene"], dropna=False)["unknown"]
        .sum()
        .rename("unknown_surveys")
        .reset_index()
    )
    pooled = pooled.merge(unknown, on=["region_code", "year", "marker_gene"], how="outer")
    pooled["denominator"] = pooled["denominator"].fillna(0)
    pooled["weighted"] = pooled["weighted"].fillna(0.0)
    pooled["unknown_surveys"] = pooled["unknown_surveys"].fillna(0).astype(int)
    if pooled.empty:
        return _empty_wild_type_frame()
    pooled["wild_type_fraction"] = pooled["weighted"] / pooled["denominator"].where(
        pooled["denominator"] > 0
    )
    pooled["year"] = pooled["year"].astype(int)
    pooled["denominator"] = pooled["denominator"].astype(int)
    return pooled.drop(columns=["weighted"])


def _empty_wild_type_frame() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "region_code": pd.Series(dtype="str"),
            "year": pd.Series(dtype="int64"),
            "marker_gene": pd.Series(dtype="str"),
            "wild_type_fraction": pd.Series(dtype="float64"),
            "denominator": pd.Series(dtype="int64"),
            "unknown_surveys": pd.Series(dtype="int64"),
        }
    )


def _summarise_sources(values: pd.Series) -> str:
    names = sorted({str(value).strip() for value in values if str(value).strip()})
    if not names:
        return "WHO Malaria Threats Map"
    if len(names) == 1:
        return names[0]
    return f"{names[0]} and {len(names) - 1} other source(s) via WHO Malaria Threats Map"


def _empty_marker_frame() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "region_code": pd.Series(dtype="str"),
            "year": pd.Series(dtype="int64"),
            "marker_gene": pd.Series(dtype="str"),
            "mutation": pd.Series(dtype="object"),
            "marker_frequency": pd.Series(dtype="float64"),
            "denominator": pd.Series(dtype="int64"),
            "is_imputed": pd.Series(dtype="bool"),
            "source": pd.Series(dtype="str"),
        }
    )


def read_efficacy_studies(path: Path | str) -> pd.DataFrame:
    """Read the therapeutic-efficacy workbook into :class:`TreatmentEfficacySchema`.

    Every percentage column in this workbook is stored as *text*, including the three that
    matter.  Converting them is the whole of the work; nothing here aggregates, because an
    efficacy study arm is already the unit the back-test compares against.
    """
    frame = _read_sheet(path, _EFFICACY_SHEET)
    _require_columns(
        frame,
        (
            "ID",
            "ISO2",
            "YEAR_START",
            "YEAR_END",
            "DRUG_NAME",
            "PLASMODIUM_SPECIES",
            "SAMPLE_SIZE",
            "FOLLOW_UP (days)",
            "TREATMENT_FAILURE_PP",
            "DATA_SOURCE",
        ),
        _EFFICACY_SHEET,
    )
    out = pd.DataFrame(
        {
            "study_id": pd.to_numeric(frame["ID"], errors="coerce"),
            "region_code": frame["ISO2"].astype(str).str.strip(),
            "admin2": frame.get("ADMIN2"),
            "site_name": frame.get("SITE_NAME"),
            "latitude": pd.to_numeric(frame.get("LATITUDE"), errors="coerce"),
            "longitude": pd.to_numeric(frame.get("LONGITUDE"), errors="coerce"),
            "year_start": pd.to_numeric(frame["YEAR_START"], errors="coerce"),
            "year_end": pd.to_numeric(frame["YEAR_END"], errors="coerce"),
            "therapy": frame["DRUG_NAME"].astype(str).str.strip(),
            "species": frame["PLASMODIUM_SPECIES"].astype(str).str.strip(),
            "sample_size": pd.to_numeric(frame["SAMPLE_SIZE"], errors="coerce"),
            "follow_up_days": pd.to_numeric(frame["FOLLOW_UP (days)"], errors="coerce"),
            "positive_day_3": [
                _percent_to_fraction(value) for value in frame.get("POSITIVE_DAY_3 (days)", [])
            ]
            or None,
            "treatment_failure": [
                _percent_to_fraction(value) for value in frame["TREATMENT_FAILURE_PP"]
            ],
            "treatment_failure_km": [
                _percent_to_fraction(value) for value in frame.get("TREATMENT_FAILURE_KM", [])
            ]
            or None,
            "source": frame["DATA_SOURCE"].fillna("WHO Malaria Threats Map").astype(str),
            "citation_url": frame.get("CITATION_URL"),
        }
    )
    required = ["study_id", "year_start", "year_end", "sample_size", "treatment_failure"]
    kept = out.dropna(subset=required).copy()
    dropped = len(out) - len(kept)
    if dropped:
        logger.warning("dropped %d efficacy rows missing an identifier, year or outcome", dropped)
    for column in ("study_id", "year_start", "year_end", "sample_size", "follow_up_days"):
        kept[column] = kept[column].astype(int)
    validated: pd.DataFrame = TreatmentEfficacySchema.validate(kept.reset_index(drop=True))
    return validated


_COMPONENT_SPLIT: Final[str] = r"[-+\u2013\u2014/]"


def therapy_components(therapy: str) -> tuple[str, ...]:
    """Split a therapy name into its active ingredients, lower-cased.

    ``"Artesunate+sulfadoxine-pyrimethamine"`` is three drugs, not one, and Layer 4 already
    multiplies across components.  The source separates partners with ``-`` and
    co-administered drugs with ``+``, and uses an en dash in one row; all are treated the
    same, because the distinction is about packaging and this function is about chemistry.
    """
    parts = [
        part.strip().casefold() for part in pd.Series([therapy]).str.split(_COMPONENT_SPLIT)[0]
    ]
    return tuple(part for part in parts if part)


@dataclass(frozen=True)
class PhiAnchor:
    r"""A failure probability measured in patients, with the conditions that make it one.

    ``phi`` in :mod:`dse.decision.combine` is failure probability *given a genotype class*.
    A therapeutic efficacy study measures failure in a mixed population, which is the
    mixture :math:`\sum_k \pi_k \phi_k`.  The two coincide only where the mixture is not
    mixed: where a class's frequency is at one extreme, the population failure rate *is*
    that class's ``phi``, with no model in between.

    That is the only inference this module draws from efficacy data, and these fields are
    what make it checkable: how near the extreme the surveys actually were, how many
    patients it rests on, and which places and years they were.  An anchor that cannot
    show those is not evidence, and :func:`anchor_phi_from_efficacy` returns ``None``
    rather than a number it cannot qualify.
    """

    phi: float
    """Pooled failure fraction, weighted by patients completing follow-up."""

    patients: int
    """Patients the estimate rests on."""

    arms: int
    """Study arms pooled."""

    marker_mass_max: float
    """Highest **accepted-allele** frequency admitted."""

    mutant_mass_max: float
    """Highest **total non-wild-type** frequency admitted, which is the real distance from
    a pure class.

    This field exists because its absence hid a defect.  ``marker_mass_max`` answers only
    "how much of this locus was an allele the knowledge base grades", and a region-year can
    be 43.8% mutant while 0.23% of it is graded -- Ethiopia 2022, 858 isolates, was pooled
    into a *wild-type* estimate on exactly that reading.  The guard now runs on this number
    and the anchor reports it, so "the mixture has one component" is a claim the caller can
    check rather than take.
    """

    mutant_mass_mean: float
    """Patient-weighted mean non-wild-type frequency across the pooled arms.

    This is the field that makes the residual bias a number instead of an assumption, and
    it is the one to read: ``mutant_mass_max`` is a maximum over region-years and so is
    moved by any small arm at the ceiling, while this is the mixture the *patients* were
    actually drawn from.  On this download they differ five-fold.

    What it licenses.  The observed rate is the mixture
    :math:`\\bar\\pi\\phi_{mut} + (1-\\bar\\pi)\\phi_{wt}`, so the wild-type component is
    :math:`\\phi_{wt} = (obs - \\bar\\pi\\phi_{mut}) / (1 - \\bar\\pi)`.  With
    :math:`\\bar\\pi = 0.0042` and the artemether-lumefantrine observation of 0.0196, an
    unaccepted mutant failing at 0.3 / 0.5 / 0.8 pulls the wild-type estimate down to
    0.0185 / 0.0176 / 0.0164 -- at most 0.33 percentage points, which is **smaller than the
    0.4 pp the estimate moves when the admission ceiling itself is varied between 0.5% and
    2%**.  That is the honest statement of this method's residual error, and it is why the
    ceiling was left at 2% rather than tightened: tightening trades a bounded, computable
    bias for a larger sampling swing.
    """

    region_years: tuple[tuple[str, int], ...]
    """Every place and year pooled, so the claim can be traced to its surveys.

    This lists every *surveyed* year inside the arms' spans, not their start years: a study
    that ran 2015 to 2020 had to be quiet in each of those years that was surveyed before it
    was admitted at all.
    """

    def describe(self) -> str:
        places = ", ".join(f"{code} {year}" for code, year in self.region_years[:6])
        more = "" if len(self.region_years) <= 6 else f" and {len(self.region_years) - 6} more"
        return (
            f"phi={self.phi:.4f} from {self.patients} patients in {self.arms} arms where "
            f"{self.mutant_mass_mean:.4f} of isolates carried any mutation on average and at "
            f"most {self.mutant_mass_max:.3f} did, and at most {self.marker_mass_max:.3f} "
            f"carried an accepted allele ({places}{more})"
        )


def _quiet_region_years(
    frequencies: pd.DataFrame,
    wild_type: pd.DataFrame,
    *,
    marker_gene: str,
    alleles: Iterable[str | None],
    maximum_marker_mass: float,
    maximum_mutant_mass: float,
) -> tuple[pd.Series, pd.Series, frozenset[tuple[str, int]]] | None:
    """Region-years where this locus is effectively one genotype class, and both masses.

    Separated from :func:`anchor_phi_from_efficacy` because this is the part that was
    wrong.  It used to test the accepted alleles alone, which answers "how much of this
    locus is graded", not "how much of it is mutant"; keeping it in one named place puts
    the two ceilings side by side where a reader can see that they differ.
    """
    wanted = {str(item) if item is not None else None for item in alleles}
    here = frequencies[frequencies["marker_gene"] == marker_gene]
    here = here[here["mutation"].where(here["mutation"].notna(), None).isin(wanted)]
    if here.empty:
        return None
    mass = here.groupby(["region_code", "year"])["marker_frequency"].sum()
    accepted_quiet = mass[mass <= maximum_marker_mass]
    if accepted_quiet.empty or wild_type.empty or "marker_gene" not in wild_type.columns:
        return None

    gene_wild = wild_type[wild_type["marker_gene"] == marker_gene]
    if "unknown_surveys" in gene_wild.columns:
        # A region-year holding a survey that never reported its wild-type share cannot
        # demonstrate that it is quiet, whatever the surveys that did report add up to.
        gene_wild = gene_wild[gene_wild["unknown_surveys"] == 0]
    gene_wild = gene_wild[gene_wild["wild_type_fraction"].notna()]
    mutant_mass = (1.0 - gene_wild.set_index(["region_code", "year"])["wild_type_fraction"]).rename(
        "mutant_mass"
    )
    # A region-year with no wild-type row cannot show that it is quiet, so it is excluded
    # rather than assumed quiet -- the whole failure mode this guard exists for.
    quiet = accepted_quiet[
        accepted_quiet.index.isin(mutant_mass[mutant_mass <= maximum_mutant_mass].index)
    ]
    if quiet.empty:
        return None
    # Every region-year this gene was surveyed in, quiet or not.  ``_arms_quiet_throughout``
    # needs it to tell "we looked and it was quiet" from "nobody looked".
    surveyed = frozenset(
        {(str(code), int(year)) for code, year in mass.index}
        | {(str(code), int(year)) for code, year in mutant_mass.index}
    )
    return quiet, mutant_mass, surveyed


def _arms_quiet_throughout(
    arms: pd.DataFrame, quiet: pd.Series, surveyed: frozenset[tuple[str, int]]
) -> pd.DataFrame:
    """Keep arms whose region was quiet in **every surveyed year the arm ran**.

    Matching on ``year_start`` alone -- which this function replaced -- reads a study that
    ran 2015 to 2020 as evidence about 2015 and ignores what the 2016-2020 surveys found,
    and 785 of the download's 1 714 arms span more than one calendar year, four of them
    seven.  That is not a presentational gap: the 17 artemether-lumefantrine arms whose
    region stopped being quiet partway through their own span fail at **5.74%** against the
    1.96% of the pool they were being averaged into, because an arm that overlaps the year
    resistance arrived is not an observation of the wild-type class.

    An arm whose span contains no surveyed year at all is dropped: there is nothing to
    check it against.  A year inside the span with no survey is not held against the arm --
    the source simply did not look that year -- so the rule is "quiet wherever we looked,
    and we looked at least once".
    """
    keys = set(quiet.index)
    keep: list[bool] = []
    for code, start, end in zip(
        arms["region_code"], arms["year_start"], arms["year_end"], strict=True
    ):
        years = [year for year in range(int(start), int(end) + 1) if (str(code), year) in surveyed]
        keep.append(bool(years) and all((str(code), year) in keys for year in years))
    return arms[keep]


def anchor_phi_from_efficacy(
    efficacy: pd.DataFrame,
    frequencies: pd.DataFrame,
    *,
    wild_type: pd.DataFrame,
    therapy: str,
    marker_gene: str,
    alleles: Iterable[str | None],
    maximum_mutant_mass: float = 0.02,
    maximum_marker_mass: float = 0.02,
    minimum_patients: int = 50,
    follow_up_days: int | None = None,
    species: str = "P. falciparum",
) -> PhiAnchor | None:
    """Measure ``phi`` for the wild-type class where resistance is effectively absent.

    ``wild_type`` is required, from :func:`build_wild_type_fractions`, and is not a
    convenience.  The claim this function makes is that the mixture has one component, and
    the only way to check that is the survey's own wild-type proportion.  An earlier version
    checked ``frequencies`` alone -- the *graded* alleles -- and so admitted Ethiopia 2022,
    where 43.8% of 858 isolates carried a ``pfk13`` mutation but only 0.23% carried a
    validated one, into a wild-type estimate.  Both ceilings are applied, and both are
    reported, because they answer different questions and the looser one is the one that
    matters.

    Restricted on purpose to the wild-type end.  The resistant end would need region-years
    where an accepted allele is near fixation *and* the therapy was tested, and the
    combination is rare enough in this source that a number from it would rest on a handful
    of patients.  Returning ``None`` is the correct answer there, not a wide interval.

    Returns ``None`` when no region-year qualifies, or when those that do carry fewer than
    ``minimum_patients`` between them.

    Raises ``ValueError`` for a species in :data:`RELAPSING_SPECIES`.  That is not absent
    data, which is what ``None`` means here; it is a request for a quantity the source
    cannot supply, because a *P. vivax* or *P. ovale* recurrence may be a relapse and no
    amount of genotyping separates a relapse from a recrudescence.
    """
    if species in RELAPSING_SPECIES:
        raise ValueError(
            f"{species} recurrences may be relapses from dormant liver stages, which "
            f"PCR correction cannot separate from recrudescence, so a failure rate for "
            f"this species is not the probability that the drug failed. phi cannot be "
            f"anchored on it. See docs/PCR_CORRECTION.md section 6.1."
        )
    found = _quiet_region_years(
        frequencies,
        wild_type,
        marker_gene=marker_gene,
        alleles=alleles,
        maximum_marker_mass=maximum_marker_mass,
        maximum_mutant_mass=maximum_mutant_mass,
    )
    if found is None:
        return None
    quiet, mutant_mass, surveyed = found

    arms = efficacy[(efficacy["therapy"] == therapy) & (efficacy["species"] == species)]
    if follow_up_days is not None:
        arms = arms[arms["follow_up_days"] == follow_up_days]
    arms = _arms_quiet_throughout(arms, quiet, surveyed)
    if arms.empty:
        return None

    patients = int(arms["sample_size"].sum())
    if patients < minimum_patients:
        logger.info(
            "declining a phi anchor for %r: %d patients is below the %d required",
            therapy,
            patients,
            minimum_patients,
        )
        return None

    failures = float((arms["treatment_failure"] * arms["sample_size"]).sum())
    # Every surveyed region-year inside an arm's span, not merely its start year, because
    # the span rule above is what admitted the arm and all of those years had to be quiet.
    used = sorted(
        {
            (str(code), year)
            for code, start, end in zip(
                arms["region_code"], arms["year_start"], arms["year_end"], strict=True
            )
            for year in range(int(start), int(end) + 1)
            if (str(code), year) in surveyed
        }
    )
    # Patient-weighted, not a maximum.  A maximum answers "how mixed was the worst
    # region-year admitted", which bounds nothing, because one small arm at the ceiling
    # moves it while contributing almost no patients.  What bounds the bias in ``phi`` is
    # the average mixture the *patients* were drawn from, and the two differ by a factor of
    # five on this download: the artemether-lumefantrine pool reports a maximum of 0.0198
    # and a patient-weighted mean of 0.0042.  See the class docstring for the correction
    # that number licenses.
    per_arm_mass = [
        max(
            (
                float(mutant_mass.get((str(code), year), 0.0))
                for year in range(int(start), int(end) + 1)
                if (str(code), year) in mutant_mass.index
            ),
            default=0.0,
        )
        for code, start, end in zip(
            arms["region_code"], arms["year_start"], arms["year_end"], strict=True
        )
    ]
    weights = arms["sample_size"].astype(float).to_numpy()
    mean_mass = float((pd.Series(per_arm_mass).to_numpy() * weights).sum() / weights.sum())
    return PhiAnchor(
        phi=failures / patients,
        patients=patients,
        arms=len(arms),
        marker_mass_max=float(quiet.loc[list(used)].max()) if used else 0.0,
        mutant_mass_max=float(mutant_mass.loc[list(used)].max()) if used else 0.0,
        mutant_mass_mean=mean_mass,
        region_years=tuple(used),
    )
