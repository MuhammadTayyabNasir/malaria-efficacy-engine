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

#: How far a survey's proportions may fall from 100% and still count as resolved.  The
#: source rounds to two decimals across up to a dozen classes, so exact closure is not
#: available; 0.6 percentage points admits rounding and excludes the 85 surveys whose
#: proportions genuinely do not close (they run from 0.30 to 131.61).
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


def read_marker_studies(path: Path | str) -> pd.DataFrame:
    """Join the workbook's two marker sheets into one row per survey per genotype class.

    The source is relational: ``MM_StudyInfo`` carries place, year and sample size;
    ``MM_geneMutations`` carries the genotype proportions, keyed by study id.  Neither is
    usable alone.  The returned frame is deliberately *raw* -- normalised labels, but no
    aggregation, no zero-filling and no schema -- so that every later decision is visible
    as its own function rather than buried in a reader.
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
    return kept.reset_index(drop=True)


def survey_resolution(studies: pd.DataFrame) -> pd.DataFrame:
    """Per survey and gene: did it account for every parasite it genotyped?

    A survey is *resolved* when it used no ``unspecified``/``others`` label and its
    proportions close to one within :data:`PROPORTION_CLOSURE_TOLERANCE`.  Only a resolved
    survey can support the claim "this allele was looked for and was not there", which is
    what :func:`declare_unobserved_absent` needs and what nothing else may assume.
    """
    grouped = studies.groupby(["ID", "marker_gene"], dropna=False)
    summary = grouped.agg(
        total=("proportion", "sum"),
        unresolved=("genotype_kind", lambda kinds: bool((kinds == "unresolved").any())),
        compound=("mutation", lambda muts: bool(muts.astype(str).str.contains("/").any())),
        repeated=("mutation", lambda muts: bool(muts.astype(str).duplicated().any())),
    ).reset_index()
    summary["closes"] = (summary["total"] - 1.0).abs() <= PROPORTION_CLOSURE_TOLERANCE
    # A survey that lists one allele twice has not partitioned its isolates, whatever its
    # proportions add to, so it cannot say an allele was looked for and was absent.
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

    # Collapse within-survey repeats FIRST, or a survey's isolates are counted once per row
    # rather than once.  43 surveys report the same allele twice at different proportions --
    # UG 2023 reports ``A675V`` at 7.27% and 10.30% of the same 165 isolates -- and summing
    # row denominators published that country-year's ``A675V`` over 8 493 isolates when 4 757
    # were genotyped.  ``denominator`` is the column ``minimum_denominator`` is calibrated
    # on, so inflating it defeats the guard that keeps an n=1 survey from moving a decision.
    # The proportions are summed rather than averaged: both are what the survey reported, and
    # discarding one would lose resistant mass.  A survey that repeats an allele usually does
    # not close either, so ``survey_resolution`` already bars it from declaring absence.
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
    """
    wild = studies[studies["genotype_kind"] == "wild_type"].copy()
    if wild.empty:
        return pd.DataFrame(
            {
                "region_code": pd.Series(dtype="str"),
                "year": pd.Series(dtype="int64"),
                "marker_gene": pd.Series(dtype="str"),
                "wild_type_fraction": pd.Series(dtype="float64"),
                "denominator": pd.Series(dtype="int64"),
            }
        )
    per_survey = (
        wild.groupby(["ID", "region_code", "year", "marker_gene"], dropna=False)
        .agg(proportion=("proportion", "sum"), denominator=("denominator", "max"))
        .reset_index()
    )
    per_survey["weighted"] = per_survey["proportion"] * per_survey["denominator"]
    pooled = (
        per_survey.groupby(["region_code", "year", "marker_gene"], dropna=False)
        .agg(weighted=("weighted", "sum"), denominator=("denominator", "sum"))
        .reset_index()
    )
    pooled["wild_type_fraction"] = pooled["weighted"] / pooled["denominator"]
    pooled["year"] = pooled["year"].astype(int)
    pooled["denominator"] = pooled["denominator"].astype(int)
    return pooled.drop(columns=["weighted"])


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

    region_years: tuple[tuple[str, int], ...]
    """Every place and year pooled, so the claim can be traced to its surveys."""

    def describe(self) -> str:
        places = ", ".join(f"{code} {year}" for code, year in self.region_years[:6])
        more = "" if len(self.region_years) <= 6 else f" and {len(self.region_years) - 6} more"
        return (
            f"phi={self.phi:.4f} from {self.patients} patients in {self.arms} arms where at "
            f"most {self.mutant_mass_max:.3f} of isolates carried any mutation and at most "
            f"{self.marker_mass_max:.3f} carried an accepted allele ({places}{more})"
        )


def _quiet_region_years(
    frequencies: pd.DataFrame,
    wild_type: pd.DataFrame,
    *,
    marker_gene: str,
    alleles: Iterable[str | None],
    maximum_marker_mass: float,
    maximum_mutant_mass: float,
) -> tuple[pd.Series, pd.Series] | None:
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
    return quiet, mutant_mass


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
    quiet, mutant_mass = found

    arms = efficacy[(efficacy["therapy"] == therapy) & (efficacy["species"] == species)]
    if follow_up_days is not None:
        arms = arms[arms["follow_up_days"] == follow_up_days]
    keys = set(quiet.index)
    arms = arms[
        [
            (code, year) in keys
            for code, year in zip(arms["region_code"], arms["year_start"], strict=True)
        ]
    ]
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
    used = sorted(
        {
            (str(code), int(year))
            for code, year in zip(arms["region_code"], arms["year_start"], strict=True)
        }
    )
    return PhiAnchor(
        phi=failures / patients,
        patients=patients,
        arms=len(arms),
        marker_mass_max=float(quiet.loc[list(used)].max()) if used else 0.0,
        mutant_mass_max=float(mutant_mass.loc[list(used)].max()) if used else 0.0,
        region_years=tuple(used),
    )
