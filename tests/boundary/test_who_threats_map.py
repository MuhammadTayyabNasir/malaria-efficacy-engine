"""Boundary tests for WHO Malaria Threats Map ingestion.

The point of pressure here is not parsing.  It is the three places where the reader could
quietly turn ignorance into good news: treating an unreported allele as absent, pooling a
denominator across surveys that never looked, and reading a population failure rate as a
per-genotype ``phi``.  Each has a test that fails if the guard is removed.

Fixtures are synthetic and hand-computed on purpose, so a change in WHO's published file
cannot make a wrong aggregation look right.  One test reads the real workbook when it is
present and skips when it is not.
"""

from __future__ import annotations

import math
import pathlib

import pandas as pd
import pytest

from dse.contracts.schemas import MARKER_YEAR_MIN, MarkerFrequencySchema
from dse.ingest.who_threats_map import (
    GENOTYPE_SENTINELS,
    MM_TYPE_TO_GENE,
    PROPORTION_CLOSURE_TOLERANCE,
    PhiAnchor,
    ThreatsMapError,
    _is_single_class,
    _normalise_genotype,
    _percent_to_fraction,
    anchor_phi_from_efficacy,
    build_marker_frequencies,
    build_wild_type_fractions,
    declare_unobserved_absent,
    resolve_marginal_totals,
    survey_resolution,
    therapy_components,
)

pytestmark = pytest.mark.boundary


def _study(
    study_id: int,
    *,
    gene: str = "pfk13",
    mm_type: str = "Pfkelch13",
    genotypes: tuple[tuple[str | None, float, str], ...] = (),
    region: str = "UG",
    year: int = 2020,
    denominator: int = 120,
    source: str = "a national programme",
) -> list[dict[str, object]]:
    """One survey, already normalised, as :func:`read_marker_studies` would return it."""
    return [
        {
            "ID": study_id,
            "MM_TYPE": mm_type,
            "marker_gene": gene,
            "mutation": mutation,
            "genotype_kind": kind,
            "proportion": proportion,
            "region_code": region,
            "year": year,
            "denominator": denominator,
            "source": source,
        }
        for mutation, proportion, kind in genotypes
    ]


def _frame(*studies: list[dict[str, object]]) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for study in studies:
        rows.extend(study)
    return pd.DataFrame(rows)


def read_like(studies: pd.DataFrame) -> pd.DataFrame:
    """What :func:`read_marker_studies` hands on, for a frame built by hand here."""
    return resolve_marginal_totals(studies)


# --------------------------------------------------------------------------- labels


@pytest.mark.parametrize(
    ("genotype", "mm_type", "expected"),
    [
        ("C580Y", "Pfkelch13", ("C580Y", "mutant")),
        ("WT", "Pfkelch13", (None, "wild_type")),
        ("wt", "Pfkelch13", (None, "wild_type")),
        ("Pfcrt", "Pfcrt K76T", ("K76T", "mutant")),
        ("WT", "Pfcrt K76T", (None, "wild_type")),
        ("MC", "Pfmdr1 amplifications", (None, "mutant")),
        ("MC", "Pfplasmepsin 2-3 amplifications", (None, "mutant")),
        ("unspecified", "Pfkelch13", (None, "unresolved")),
        ("others", "Pfkelch13", (None, "unresolved")),
        ("", "Pfkelch13", (None, "unresolved")),
        (None, "Pfkelch13", (None, "unresolved")),
    ],
)
def test_genotype_labels_map_to_the_knowledge_bases_spelling(
    genotype: object, mm_type: str, expected: tuple[str | None, str]
) -> None:
    assert _normalise_genotype(genotype, mm_type) == expected


def test_the_crt_survey_names_its_mutant_after_the_gene_and_we_rename_it_to_the_codon() -> None:
    """``Pfcrt K76T`` reports its mutant class as ``Pfcrt``, which joins to nothing.

    The knowledge base grades the codon ``K76T``, not the gene.  Passing the source's own
    label through would leave chloroquine's marker permanently unmatched, and the refusal
    downstream would look like missing data rather than a naming mismatch.
    """
    assert _normalise_genotype("Pfcrt", "Pfcrt K76T") == ("K76T", "mutant")


def test_an_unexpected_label_in_a_two_class_survey_is_unresolved_not_a_mutation() -> None:
    """``Pfcrt K76T`` and the amplification surveys have a two-word vocabulary each.

    If WHO adds a third class, calling it a mutation would invent an allele the knowledge
    base cannot grade and let it carry resistant mass. Unresolved is the honest reading,
    and it stops the survey supporting claims of absence as well.
    """
    assert _normalise_genotype("K76N", "Pfcrt K76T") == (None, "unresolved")
    assert _normalise_genotype("SC", "Pfmdr1 amplifications") == (None, "unresolved")


def test_an_amplification_carries_no_codon_because_the_knowledge_base_records_none() -> None:
    assert _normalise_genotype("MC", "Pfmdr1 amplifications")[0] is None


def test_every_mapped_marker_type_names_a_gene_the_knowledge_base_could_hold() -> None:
    for mm_type, gene in MM_TYPE_TO_GENE.items():
        assert gene.startswith("pf"), mm_type
        assert gene.islower(), mm_type


@pytest.mark.parametrize(
    ("raw", "expected"),
    [("5.00", 0.05), ("0.00", 0.0), ("100.00", 1.0), ("  12.5 ", 0.125)],
)
def test_percentages_arrive_as_text_and_become_fractions(raw: str, expected: float) -> None:
    value = _percent_to_fraction(raw)
    assert value is not None
    assert math.isclose(value, expected)


@pytest.mark.parametrize("raw", ["nan", "", "   ", None, "not a number", float("nan")])
def test_an_unreadable_percentage_is_none_rather_than_zero(raw: object) -> None:
    """Zero is a measurement.  An unparseable cell is not, and must not become one."""
    assert _percent_to_fraction(raw) is None


def test_the_sentinels_are_the_ones_the_source_actually_uses() -> None:
    assert {"unspecified", "others"} <= GENOTYPE_SENTINELS


# ----------------------------------------------------------------- what a survey resolved


def test_a_survey_whose_proportions_close_is_resolved() -> None:
    studies = _frame(_study(1, genotypes=((None, 0.958, "wild_type"), ("Y493C", 0.042, "mutant"))))
    row = survey_resolution(studies).iloc[0]
    assert bool(row["is_resolved"])


def test_a_survey_that_says_unspecified_is_not_resolved() -> None:
    """``unspecified`` is the survey declining to name the rest, not an allele.

    If this counted as resolved, every allele it never named would be declared absent on
    the strength of a row that exists precisely because the genotype was not determined.
    """
    studies = _frame(
        _study(
            1,
            genotypes=(
                (None, 0.80, "wild_type"),
                ("C580Y", 0.15, "mutant"),
                (None, 0.05, "unresolved"),
            ),
        )
    )
    assert not bool(survey_resolution(studies).iloc[0]["is_resolved"])


def test_a_survey_whose_proportions_do_not_close_is_not_resolved() -> None:
    """Eighty-five of the real surveys sum anywhere from 0.30 to 131.61.

    A sum that is not one means the classes are not a partition -- rows double-count, mix
    loci, or come from different denominators -- and absence cannot be read off it.
    """
    studies = _frame(_study(1, genotypes=((None, 0.50, "wild_type"), ("C580Y", 0.20, "mutant"))))
    assert not bool(survey_resolution(studies).iloc[0]["is_resolved"])


def test_rounding_across_a_dozen_classes_still_counts_as_closing() -> None:
    parts = tuple((f"X{i}0{i}Y", 0.0833, "mutant") for i in range(1, 13))
    studies = _frame(_study(1, genotypes=parts))
    total = sum(part[1] for part in parts)
    assert abs(total - 1.0) < 0.01
    assert bool(survey_resolution(studies).iloc[0]["is_resolved"])


def test_a_compound_genotype_makes_its_survey_unresolved() -> None:
    """``A675V/C469Y`` is 45 rows of the real file and belongs to no single allele.

    Splitting it across both would double-count the same parasites; dropping it would lose
    resistant mass and make the drug look better than the survey found it.  Neither is
    safe, so the survey stops supporting claims of absence.
    """
    studies = _frame(
        _study(1, genotypes=((None, 0.70, "wild_type"), ("A675V/C469Y", 0.30, "mutant")))
    )
    assert not bool(survey_resolution(studies).iloc[0]["is_resolved"])


# ------------------------------------------------------------------- declaring absence


def test_a_resolved_survey_declares_the_alleles_it_did_not_see_absent() -> None:
    studies = _frame(_study(1, genotypes=((None, 0.95, "wild_type"), ("C580Y", 0.05, "mutant"))))
    filled = declare_unobserved_absent(studies, alleles={"pfk13": {"C580Y", "R561H", "F446I"}})
    added = filled[filled["mutation"].isin({"R561H", "F446I"})]
    assert len(added) == 2
    assert (added["proportion"] == 0.0).all()
    assert (added["denominator"] == 120).all()


def test_an_unresolved_survey_declares_nothing_absent() -> None:
    """The guard that keeps a gap in a survey from reading as the absence of resistance."""
    studies = _frame(
        _study(
            1,
            genotypes=(
                (None, 0.80, "wild_type"),
                ("C580Y", 0.15, "mutant"),
                (None, 0.05, "unresolved"),
            ),
        )
    )
    filled = declare_unobserved_absent(studies, alleles={"pfk13": {"C580Y", "R561H"}})
    assert "R561H" not in set(filled["mutation"].dropna())
    assert len(filled) == len(studies)


def test_a_resolved_copy_number_survey_declares_the_amplification_absent() -> None:
    """The twin of the ``pfk13`` test above, for the gene where it used to fail silently.

    ``_normalise_genotype`` returns a null mutation for a wild-type row **and** for a
    copy-number amplification, because the knowledge base grades amplifications with a null
    codon. Keying "already reported" on the mutation alone let the ``WT`` row occupy the key
    the amplification zero needed, so no copy-number allele was ever declared absent: 496
    resolved surveys that found no amplification emitted nothing, and Layer 4 could answer
    only where resistance had been found.
    """
    studies = _frame(
        _study(
            1, gene="pfmdr1", mm_type="Pfmdr1 amplifications", genotypes=((None, 1.0, "wild_type"),)
        )
    )
    filled = declare_unobserved_absent(studies, alleles={"pfmdr1": {None}})
    added = filled[filled["genotype_kind"] == "mutant"]
    assert len(added) == 1, "the amplification must be declared absent, not skipped"
    assert float(added["proportion"].iloc[0]) == 0.0
    assert int(added["denominator"].iloc[0]) == 120


def test_a_copy_number_survey_that_saw_nothing_dilutes_the_amplification_frequency() -> None:
    """VN 2019 published ``pfmdr1`` at 0.0245 of 372 isolates; the evidence gives 0.0062 of
    1 474. The arithmetic of that 3.96x overstatement, in miniature."""
    studies = _frame(
        _study(
            1,
            gene="pfmdr1",
            mm_type="Pfmdr1 amplifications",
            genotypes=((None, 0.90, "wild_type"), (None, 0.10, "mutant")),
            denominator=100,
        ),
        _study(
            2,
            gene="pfmdr1",
            mm_type="Pfmdr1 amplifications",
            genotypes=((None, 1.0, "wild_type"),),
            denominator=300,
        ),
    )
    out = build_marker_frequencies(declare_unobserved_absent(studies, alleles={"pfmdr1": {None}}))
    row = out.iloc[0]
    assert int(row["denominator"]) == 400
    assert math.isclose(float(row["marker_frequency"]), 0.025)


def test_a_survey_that_reports_one_allele_twice_counts_its_isolates_once() -> None:
    """43 real surveys repeat an allele. UG 2023 reports ``A675V`` at 7.27% and 10.30% of
    the same 165 isolates, and summing row denominators published that country-year over
    8 493 isolates when 4 757 were genotyped.

    ``denominator`` is the column ``minimum_denominator`` is calibrated on, so inflating it
    defeats the guard that keeps a one-isolate survey from moving a decision.
    """
    studies = _frame(
        _study(
            1,
            genotypes=(
                (None, 0.8970, "wild_type"),
                ("A675V", 0.0727, "mutant"),
                ("A675V", 0.1030, "mutant"),
                ("A675V/C469Y", 0.0303, "mutant"),
            ),
            denominator=165,
        )
    )
    out = build_marker_frequencies(read_like(studies))
    single = out[out["mutation"] == "A675V"]
    assert len(single) == 1
    assert int(single["denominator"].iloc[0]) == 165, "165 isolates were genotyped, not 330"
    assert math.isclose(float(single["marker_frequency"].iloc[0]), 0.0727, abs_tol=1e-6)


def test_the_larger_of_a_repeated_pair_is_read_as_a_marginal_total() -> None:
    """Survey 104581's shape, which is the shape of all 43: ``A675V`` 7.18% and 8.29%,
    ``A675V/C469Y`` 1.10%, ``C469Y`` 23.76%, ``R622I`` 0%, ``WT`` 67.96% -- 108.29%.

    8.29 = 7.18 + 1.10, so the larger row is the marginal total of the smaller and the
    compound containing the allele, and the survey closes to exactly 1.000 once it goes.
    That closure is the test the code applies, which is why this is a reading of the source
    and not a guess about it: 43 of 43 close after the drop, and none closed before.
    """
    studies = _frame(
        _study(
            104581,
            genotypes=(
                ("A675V", 0.0718, "mutant"),
                ("A675V", 0.0829, "mutant"),
                ("A675V/C469Y", 0.0110, "mutant"),
                ("C469Y", 0.2376, "mutant"),
                ("R622I", 0.0, "mutant"),
                (None, 0.6796, "wild_type"),
            ),
            denominator=181,
        )
    )
    assert math.isclose(float(studies["proportion"].sum()), 1.0829, abs_tol=1e-9)
    trimmed = resolve_marginal_totals(studies)
    assert len(trimmed) == len(studies) - 1
    assert math.isclose(float(trimmed["proportion"].sum()), 1.0, abs_tol=1e-9)
    kept = sorted(trimmed[trimmed["mutation"] == "A675V"]["proportion"])
    assert kept == [0.0718], "the marginal total goes and the A675V-only class stays"


def test_a_repeat_that_closure_cannot_explain_is_left_alone_and_refused() -> None:
    """The fallback branch. Two readings of one allele that no marginal reading accounts
    for are not a frequency, so the allele is dropped for that survey rather than summed
    into a number the survey's own arithmetic refutes."""
    studies = _frame(
        _study(
            7,
            genotypes=(
                (None, 0.50, "wild_type"),
                ("C580Y", 0.20, "mutant"),
                ("C580Y", 0.30, "mutant"),
            ),
            denominator=100,
        )
    )
    assert len(resolve_marginal_totals(studies)) == len(studies), "removing either still closes"
    out = build_marker_frequencies(resolve_marginal_totals(studies))
    assert out.empty, "C580Y was reported twice and is published for no one"


def test_a_marginal_total_restores_the_frequency_the_sum_overstated() -> None:
    """Uganda 2023 ``A675V``, in miniature: 0.2222 published by summing, 0.0984 by the
    partition -- a 2.26x overstatement of an artemisinin-resistance marker."""
    studies = _frame(
        _study(
            1,
            genotypes=(
                ("A675V", 0.10, "mutant"),
                ("A675V", 0.14, "mutant"),
                ("A675V/C469Y", 0.04, "mutant"),
                (None, 0.86, "wild_type"),
            ),
            denominator=200,
        )
    )
    # What summing the pair would publish, which is what this module used to do.
    assert math.isclose(float(studies[studies["mutation"] == "A675V"]["proportion"].sum()), 0.24)
    partitioned = build_marker_frequencies(resolve_marginal_totals(studies))
    row = partitioned[partitioned["mutation"] == "A675V"]
    assert math.isclose(float(row["marker_frequency"].iloc[0]), 0.10)
    assert int(row["denominator"].iloc[0]) == 200
    # 0.24 / 0.10 is the 2.26x of Uganda 2023 to one decimal place of the same shape.
    assert 0.24 / float(row["marker_frequency"].iloc[0]) > 2.0


def test_a_survey_that_repeats_an_allele_cannot_declare_anything_absent() -> None:
    """It has not partitioned its isolates, whatever its proportions add to."""
    studies = _frame(
        _study(
            1,
            genotypes=(
                (None, 0.60, "wild_type"),
                ("A675V", 0.0727, "mutant"),
                ("A675V", 0.1030, "mutant"),
                ("C469Y", 0.2297, "mutant"),
            ),
            denominator=165,
        )
    )
    assert not bool(survey_resolution(studies).iloc[0]["is_resolved"])
    filled = declare_unobserved_absent(studies, alleles={"pfk13": {"A675V", "C469Y", "R561H"}})
    assert "R561H" not in set(filled["mutation"].dropna())


def test_a_wild_type_row_and_an_amplification_are_not_the_same_allele_twice() -> None:
    """The null collision again, in ``survey_resolution`` this time.

    ``_normalise_genotype`` gives a null mutation to a wild-type row **and** to a
    copy-number amplification, so testing for repeats with ``muts.astype(str).duplicated()``
    makes a survey's ``WT`` row collide with its ``MC`` row on the string ``"None"``. That
    spelling flagged 455 survey-genes as repeating an allele they had reported once, marked
    400 of them unresolved, and cut ``pfmdr1`` from 475 resolved surveys to 305 and
    ``pfplasmepsin2-3`` from 446 to 216 -- undoing most of the copy-number absence
    declaration it shipped beside.
    """
    studies = _frame(
        _study(
            1,
            gene="pfmdr1",
            mm_type="Pfmdr1 amplifications",
            genotypes=((None, 0.80, "wild_type"), (None, 0.20, "mutant")),
        )
    )
    row = survey_resolution(studies).iloc[0]
    assert not bool(row["repeated"]), "a WT row and an amplification are two classes, not one"
    assert bool(row["is_resolved"])


def test_a_compound_joined_with_an_ampersand_unresolves_its_survey() -> None:
    """``/`` is not the only separator the download uses.

    37 surveys join codons with ``&`` -- ``E461G&C580Y``, ``R561H&C580Y``, ``Y493H&C580Y``
    -- and a ``/``-only test called every one of them resolved. Five then declared a
    validated allele absent while reporting it inside the undetected compound: surveys 1449
    and 1498 declared ``C580Y`` absent from Indonesia 2015 while reporting ``E461G&C580Y``
    in 0.9% of 106 isolates. Detection is on the *shape* of a single codon, so the next
    separator does not need to be guessed either.
    """
    studies = _frame(
        _study(
            1449,
            genotypes=((None, 0.991, "wild_type"), ("E461G&C580Y", 0.009, "mutant")),
            denominator=106,
        )
    )
    row = survey_resolution(studies).iloc[0]
    assert bool(row["compound"]), "E461G&C580Y names two codons"
    assert not bool(row["is_resolved"])
    filled = declare_unobserved_absent(studies, alleles={"pfk13": {"C580Y"}})
    assert len(filled) == len(studies), "it must not declare C580Y absent while reporting it"


@pytest.mark.parametrize(
    ("label", "single"),
    [
        ("C580Y", True),
        (None, True),
        ("K76T", True),
        ("A675V/C469Y", False),
        ("E461G&C580Y", False),
        ("M579T-N657H/R597G-T677S", False),
        ("581D", False),
        ("K479", False),
    ],
)
def test_only_one_substitution_is_one_genotype_class(label: object, single: bool) -> None:
    """``581D`` has lost its wild-type residue and ``K479`` its mutant one. Neither joins to
    the knowledge base and neither can be assigned to a class, so neither may license a
    claim of absence."""
    assert _is_single_class(label) is single


def test_a_survey_with_no_wild_type_row_reports_a_wild_type_fraction_of_zero() -> None:
    """288 of the 295 survey-genes that report no ``WT`` row close across their mutant
    classes alone, which is a survey saying every isolate it genotyped carried a mutation.

    Pooling only the rows labelled ``WT`` dropped all of them, so Thailand 2017 published a
    wild-type fraction of 1.000 while 36 of its 51 genotyped isolates carried a ``pfk13``
    mutation. That is the Ethiopia 2022 defect one function over.
    """
    studies = _frame(
        _study(1, genotypes=((None, 1.0, "wild_type"),), denominator=15),
        _study(2, genotypes=(("C580Y", 0.60, "mutant"), ("R561H", 0.40, "mutant")), denominator=36),
    )
    out = build_wild_type_fractions(studies)
    assert len(out) == 1
    assert int(out["denominator"].iloc[0]) == 51, "all 51 isolates were genotyped"
    assert math.isclose(float(out["wild_type_fraction"].iloc[0]), 15 / 51, abs_tol=1e-9)


def test_a_survey_that_neither_reports_nor_accounts_for_wild_type_is_marked_unknown() -> None:
    """It has not said what its wild-type share was, so the region-year cannot show it is
    quiet and ``anchor_phi_from_efficacy`` refuses it rather than pooling around it."""
    studies = _frame(
        _study(1, genotypes=((None, 1.0, "wild_type"),), denominator=400),
        _study(2, genotypes=(("C580Y", 0.30, "mutant"),), denominator=100),
    )
    out = build_wild_type_fractions(studies)
    assert int(out["unknown_surveys"].iloc[0]) == 1
    assert int(out["denominator"].iloc[0]) == 400, "the survey that never said is not pooled"
    efficacy = _efficacy((("UG", 2020, "AL", 500, 0.02),))
    frequencies = _frequencies((("UG", 2020, "C580Y", 0.0),))
    assert (
        anchor_phi_from_efficacy(
            efficacy,
            frequencies,
            wild_type=out,
            therapy="AL",
            marker_gene="pfk13",
            alleles={"C580Y"},
        )
        is None
    )


def test_declaring_absence_never_overwrites_a_reported_frequency() -> None:
    studies = _frame(_study(1, genotypes=((None, 0.95, "wild_type"), ("C580Y", 0.05, "mutant"))))
    filled = declare_unobserved_absent(studies, alleles={"pfk13": {"C580Y"}})
    c580y = filled[filled["mutation"] == "C580Y"]
    assert len(c580y) == 1
    assert math.isclose(float(c580y["proportion"].iloc[0]), 0.05)


def test_absence_is_declared_only_for_the_alleles_asked_about() -> None:
    """Passing a wider set would assert absence for codons nobody grades."""
    studies = _frame(_study(1, genotypes=((None, 1.0, "wild_type"),)))
    filled = declare_unobserved_absent(studies, alleles={"pfk13": {"C580Y"}})
    assert set(filled["mutation"].dropna()) == {"C580Y"}


def test_an_empty_frame_survives_declaring_absence() -> None:
    assert declare_unobserved_absent(pd.DataFrame(), alleles={"pfk13": {"C580Y"}}).empty


# ---------------------------------------------------------------------- aggregation


def test_two_surveys_combine_weighted_by_the_isolates_behind_them() -> None:
    """Hand-computed: 0.10 in 100 isolates and 0.50 in 300 is 0.40, not 0.30.

    The unweighted mean is the tempting one and it is wrong by ten percentage points here.
    A 300-isolate survey is three times the evidence of a 100-isolate one and the
    aggregate has to say so.
    """
    studies = _frame(
        _study(1, genotypes=(("C580Y", 0.10, "mutant"),), denominator=100),
        _study(2, genotypes=(("C580Y", 0.50, "mutant"),), denominator=300),
    )
    out = build_marker_frequencies(studies)
    assert len(out) == 1
    assert math.isclose(float(out["marker_frequency"].iloc[0]), 0.40)
    assert int(out["denominator"].iloc[0]) == 400


def test_an_allele_only_one_survey_could_report_keeps_only_that_surveys_isolates() -> None:
    """The denominator rule, stated as a number.

    Survey 2 is unresolved and never mentions ``C580Y``.  Pooling its 300 isolates into
    ``C580Y``'s denominator would divide the same resistant parasites by four times the
    sample and report 0.10 as 0.025 -- a real frequency shrunk towards zero by a survey
    that never looked.
    """
    studies = _frame(
        _study(
            1, genotypes=((None, 0.90, "wild_type"), ("C580Y", 0.10, "mutant")), denominator=100
        ),
        _study(
            2, genotypes=((None, 0.95, "wild_type"), (None, 0.05, "unresolved")), denominator=300
        ),
    )
    filled = declare_unobserved_absent(studies, alleles={"pfk13": {"C580Y"}})
    out = build_marker_frequencies(filled)
    row = out[out["mutation"] == "C580Y"].iloc[0]
    assert int(row["denominator"]) == 100
    assert math.isclose(float(row["marker_frequency"]), 0.10)


def test_a_resolved_survey_that_saw_nothing_does_dilute_the_frequency() -> None:
    """The other half of the same rule, and the reason it is not simply "never pool".

    Survey 2 resolved completely and found no ``C580Y``.  That is evidence, so its 300
    isolates belong in the denominator and the aggregate falls from 0.10 to 0.025.
    """
    studies = _frame(
        _study(
            1, genotypes=((None, 0.90, "wild_type"), ("C580Y", 0.10, "mutant")), denominator=100
        ),
        _study(2, genotypes=((None, 1.00, "wild_type"),), denominator=300),
    )
    filled = declare_unobserved_absent(studies, alleles={"pfk13": {"C580Y"}})
    out = build_marker_frequencies(filled)
    row = out[out["mutation"] == "C580Y"].iloc[0]
    assert int(row["denominator"]) == 400
    assert math.isclose(float(row["marker_frequency"]), 0.025)


def test_the_wild_type_class_is_never_emitted() -> None:
    """``assemble_component`` derives it as one minus the accepted alleles.

    A ``WT`` row here would be counted a second time and could push a locus past one,
    where the assembly refuses -- a data defect invented by the reader.
    """
    studies = _frame(_study(1, genotypes=((None, 0.95, "wild_type"), ("C580Y", 0.05, "mutant"))))
    out = build_marker_frequencies(studies)
    assert len(out) == 1
    assert out["mutation"].iloc[0] == "C580Y"


def test_the_aggregate_validates_against_the_layer_four_contract() -> None:
    studies = _frame(_study(1, genotypes=(("C580Y", 0.05, "mutant"),)))
    out = build_marker_frequencies(studies)
    MarkerFrequencySchema.validate(out)
    assert not bool(out["is_imputed"].any())


def test_a_frame_with_no_mutant_rows_yields_an_empty_valid_table() -> None:
    studies = _frame(_study(1, genotypes=((None, 1.0, "wild_type"),)))
    out = build_marker_frequencies(studies)
    assert out.empty
    MarkerFrequencySchema.validate(out)


def test_surveys_in_different_years_do_not_merge() -> None:
    studies = _frame(
        _study(1, genotypes=(("C580Y", 0.10, "mutant"),), year=2019),
        _study(2, genotypes=(("C580Y", 0.50, "mutant"),), year=2020),
    )
    out = build_marker_frequencies(studies)
    assert len(out) == 2
    assert set(out["year"]) == {2019, 2020}


def test_a_1993_survey_is_kept_because_the_marker_floor_is_not_the_epidemiology_floor() -> None:
    """Four real surveys predate 2000.  A schema floor is not a statement about history."""
    studies = _frame(_study(1, genotypes=(("C580Y", 0.10, "mutant"),), year=1993))
    out = build_marker_frequencies(studies)
    assert int(out["year"].iloc[0]) == 1993
    assert MARKER_YEAR_MIN <= 1993


# ------------------------------------------------------------------- therapy splitting


@pytest.mark.parametrize(
    ("therapy", "expected"),
    [
        ("Artemether-lumefantrine", ("artemether", "lumefantrine")),
        ("Chloroquine", ("chloroquine",)),
        ("Artesunate+sulfadoxine-pyrimethamine", ("artesunate", "sulfadoxine", "pyrimethamine")),
        ("Dihydroartemisinin-piperaquine", ("dihydroartemisinin", "piperaquine")),
        ("Artemether-lumefantrine + amodiaquine", ("artemether", "lumefantrine", "amodiaquine")),
        (
            "Arterolane\u2013piperaquine\u2013mefloquine",
            ("arterolane", "piperaquine", "mefloquine"),
        ),
        ("Atovaquone-proguanil", ("atovaquone", "proguanil")),
    ],
)
def test_a_therapy_splits_into_the_drugs_layer_four_multiplies_over(
    therapy: str, expected: tuple[str, ...]
) -> None:
    assert therapy_components(therapy) == expected


def test_the_en_dash_row_is_split_like_every_other() -> None:
    """One real row uses an en dash. A therapy of one drug named ``Arterolane-piperaquine
    -mefloquine`` would silently match nothing in the knowledge base."""
    assert len(therapy_components("Arterolane\u2013piperaquine\u2013mefloquine")) == 3


# ------------------------------------------------------------------------- phi anchor


def _efficacy(rows: tuple[tuple[str, int, str, int, float], ...]) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "study_id": index + 1,
                "region_code": code,
                "year_start": year,
                "year_end": year,
                "therapy": therapy,
                "species": "P. falciparum",
                "sample_size": size,
                "follow_up_days": 28,
                "treatment_failure": failure,
            }
            for index, (code, year, therapy, size, failure) in enumerate(rows)
        ]
    )


def _frequencies(rows: tuple[tuple[str, int, str, float], ...]) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "region_code": code,
                "year": year,
                "marker_gene": "pfk13",
                "mutation": mutation,
                "marker_frequency": frequency,
                "denominator": 200,
                "is_imputed": False,
                "source": "a survey",
            }
            for code, year, mutation, frequency in rows
        ]
    )


def _wild_type(rows: tuple[tuple[str, int, float], ...]) -> pd.DataFrame:
    """The survey's own wild-type proportion, which is what "not mixed" actually means."""
    return pd.DataFrame(
        [
            {
                "region_code": code,
                "year": year,
                "marker_gene": "pfk13",
                "wild_type_fraction": fraction,
                "denominator": 200,
            }
            for code, year, fraction in rows
        ]
    )


def test_phi_is_measured_only_where_the_mixture_is_not_mixed() -> None:
    """Two region-years; only one has resistance near zero.

    The anchor must pool UG 2020 alone. Pooling TZ 2020 as well would average a
    wild-type failure rate with a mixed one and call the result ``phi`` for wild type.
    """
    efficacy = _efficacy((("UG", 2020, "AL", 1000, 0.02), ("TZ", 2020, "AL", 1000, 0.40)))
    frequencies = _frequencies((("UG", 2020, "C580Y", 0.005), ("TZ", 2020, "C580Y", 0.60)))
    wild = _wild_type((("UG", 2020, 0.995), ("TZ", 2020, 0.40)))
    anchor = anchor_phi_from_efficacy(
        efficacy,
        frequencies,
        wild_type=wild,
        therapy="AL",
        marker_gene="pfk13",
        alleles={"C580Y"},
    )
    assert anchor is not None
    assert math.isclose(anchor.phi, 0.02)
    assert anchor.region_years == (("UG", 2020),)


def test_a_region_year_mostly_mutant_is_refused_even_when_little_of_it_is_graded() -> None:
    """The defect this guard was added for, as a test.

    Ethiopia 2022 carried a ``pfk13`` mutation in 43.8% of 858 isolates while only 0.23%
    of them were a *validated* codon. Checking the graded alleles alone admitted it to a
    **wild-type** estimate. The claim being made is that the mixture has one component, so
    the survey's own wild-type proportion is what has to be checked.
    """
    efficacy = _efficacy((("ET", 2022, "AL", 800, 0.09),))
    frequencies = _frequencies((("ET", 2022, "C580Y", 0.0023),))
    wild = _wild_type((("ET", 2022, 0.5617),))
    assert (
        anchor_phi_from_efficacy(
            efficacy,
            frequencies,
            wild_type=wild,
            therapy="AL",
            marker_gene="pfk13",
            alleles={"C580Y"},
        )
        is None
    )


def test_a_region_year_with_no_wild_type_row_is_excluded_not_assumed_quiet() -> None:
    """It cannot show that it is quiet, and silence is not evidence of absence."""
    efficacy = _efficacy((("UG", 2020, "AL", 1000, 0.02),))
    frequencies = _frequencies((("UG", 2020, "C580Y", 0.0),))
    assert (
        anchor_phi_from_efficacy(
            efficacy,
            frequencies,
            wild_type=_wild_type(()),
            therapy="AL",
            marker_gene="pfk13",
            alleles={"C580Y"},
        )
        is None
    )


def test_the_anchor_reports_both_ceilings_so_the_claim_can_be_checked() -> None:
    """``marker_mass_max`` alone concealed a 43.8% mutant fraction behind a 0.23% graded one."""
    efficacy = _efficacy((("UG", 2020, "AL", 500, 0.02),))
    frequencies = _frequencies((("UG", 2020, "C580Y", 0.004),))
    wild = _wild_type((("UG", 2020, 0.985),))
    anchor = anchor_phi_from_efficacy(
        efficacy,
        frequencies,
        wild_type=wild,
        therapy="AL",
        marker_gene="pfk13",
        alleles={"C580Y"},
    )
    assert anchor is not None
    assert math.isclose(anchor.marker_mass_max, 0.004)
    assert math.isclose(anchor.mutant_mass_max, 0.015)
    assert "0.015" in anchor.describe()


def test_an_arm_is_refused_where_its_own_later_years_were_not_quiet() -> None:
    """785 of the download's 1 714 arms span more than one calendar year, four of them
    seven, and matching on ``year_start`` alone read a study that ran 2015-2020 as evidence
    about 2015.

    The 17 artemether-lumefantrine arms whose region stopped being quiet partway through
    their own span fail at 5.74% against the 1.96% of the pool they were averaged into. An
    arm that overlaps the year resistance arrived is not an observation of the wild-type
    class.
    """
    efficacy = _efficacy((("KH", 2015, "AL", 500, 0.0574),))
    efficacy.loc[0, "year_end"] = 2017
    frequencies = _frequencies(
        (("KH", 2015, "C580Y", 0.0), ("KH", 2016, "C580Y", 0.0), ("KH", 2017, "C580Y", 0.60))
    )
    wild = _wild_type((("KH", 2015, 1.0), ("KH", 2016, 1.0), ("KH", 2017, 0.40)))
    assert (
        anchor_phi_from_efficacy(
            efficacy,
            frequencies,
            wild_type=wild,
            therapy="AL",
            marker_gene="pfk13",
            alleles={"C580Y"},
        )
        is None
    ), "2017 was not quiet and the arm ran into 2017"


def test_a_year_nobody_surveyed_is_not_held_against_a_multi_year_arm() -> None:
    """ "Quiet wherever we looked, and we looked at least once." A gap in the surveys is the
    source not looking, which is different from the source finding resistance."""
    efficacy = _efficacy((("UG", 2015, "AL", 500, 0.02),))
    efficacy.loc[0, "year_end"] = 2018
    frequencies = _frequencies((("UG", 2015, "C580Y", 0.0), ("UG", 2018, "C580Y", 0.0)))
    wild = _wild_type((("UG", 2015, 1.0), ("UG", 2018, 1.0)))
    anchor = anchor_phi_from_efficacy(
        efficacy,
        frequencies,
        wild_type=wild,
        therapy="AL",
        marker_gene="pfk13",
        alleles={"C580Y"},
    )
    assert anchor is not None
    assert anchor.region_years == (("UG", 2015), ("UG", 2018))
    assert math.isclose(anchor.phi, 0.02)


def test_an_arm_with_no_surveyed_year_in_its_span_is_dropped() -> None:
    """There is nothing to check it against, and an unchecked arm is not an anchor."""
    efficacy = _efficacy((("UG", 2015, "AL", 500, 0.02), ("KE", 2030, "AL", 500, 0.40)))
    efficacy.loc[1, "year_end"] = 2031
    frequencies = _frequencies((("UG", 2015, "C580Y", 0.0),))
    wild = _wild_type((("UG", 2015, 1.0),))
    anchor = anchor_phi_from_efficacy(
        efficacy,
        frequencies,
        wild_type=wild,
        therapy="AL",
        marker_gene="pfk13",
        alleles={"C580Y"},
    )
    assert anchor is not None
    assert anchor.arms == 1
    assert math.isclose(anchor.phi, 0.02)


def test_the_anchor_reports_the_mixture_its_patients_came_from_not_the_worst_case() -> None:
    """A maximum over region-years bounds nothing: one small arm at the ceiling moves it
    while contributing almost no patients.

    900 patients drawn from a 0.2%-mutant region-year and 100 from a 1.9% one average
    0.37%, not 1.9%, and 0.37% is the number that bounds the bias in ``phi``.
    """
    efficacy = _efficacy((("UG", 2020, "AL", 900, 0.02), ("KE", 2019, "AL", 100, 0.02)))
    frequencies = _frequencies((("UG", 2020, "C580Y", 0.0), ("KE", 2019, "C580Y", 0.0)))
    wild = _wild_type((("UG", 2020, 0.998), ("KE", 2019, 0.981)))
    anchor = anchor_phi_from_efficacy(
        efficacy,
        frequencies,
        wild_type=wild,
        therapy="AL",
        marker_gene="pfk13",
        alleles={"C580Y"},
    )
    assert anchor is not None
    assert math.isclose(anchor.mutant_mass_max, 0.019, abs_tol=1e-9)
    assert math.isclose(anchor.mutant_mass_mean, (900 * 0.002 + 100 * 0.019) / 1000, abs_tol=1e-9)
    assert "0.0037" in anchor.describe()


def test_the_anchor_pools_patients_not_studies() -> None:
    """A 900-patient arm and a 100-patient arm are not half the evidence each."""
    efficacy = _efficacy((("UG", 2020, "AL", 900, 0.01), ("KE", 2019, "AL", 100, 0.11)))
    frequencies = _frequencies((("UG", 2020, "C580Y", 0.0), ("KE", 2019, "C580Y", 0.0)))
    wild = _wild_type((("UG", 2020, 1.0), ("KE", 2019, 1.0)))
    anchor = anchor_phi_from_efficacy(
        efficacy,
        frequencies,
        wild_type=wild,
        therapy="AL",
        marker_gene="pfk13",
        alleles={"C580Y"},
    )
    assert anchor is not None
    assert math.isclose(anchor.phi, (900 * 0.01 + 100 * 0.11) / 1000)
    assert anchor.patients == 1000
    assert anchor.arms == 2


def test_no_anchor_where_resistance_is_everywhere() -> None:
    """The resistant end is deliberately not measured here; ``None`` is the answer."""
    efficacy = _efficacy((("VN", 2022, "AL", 500, 0.30),))
    frequencies = _frequencies((("VN", 2022, "C580Y", 1.0),))
    wild = _wild_type((("VN", 2022, 0.0),))
    assert (
        anchor_phi_from_efficacy(
            efficacy,
            frequencies,
            wild_type=wild,
            therapy="AL",
            marker_gene="pfk13",
            alleles={"C580Y"},
        )
        is None
    )


def test_a_thin_anchor_is_refused_rather_than_reported() -> None:
    """Forty patients is not a failure probability, however carefully it is divided."""
    efficacy = _efficacy((("UG", 2020, "AL", 40, 0.025),))
    frequencies = _frequencies((("UG", 2020, "C580Y", 0.0),))
    wild = _wild_type((("UG", 2020, 1.0),))
    assert (
        anchor_phi_from_efficacy(
            efficacy,
            frequencies,
            wild_type=wild,
            therapy="AL",
            marker_gene="pfk13",
            alleles={"C580Y"},
            minimum_patients=50,
        )
        is None
    )


def test_an_anchor_for_a_therapy_never_tested_there_is_none() -> None:
    efficacy = _efficacy((("UG", 2020, "AL", 500, 0.02),))
    frequencies = _frequencies((("UG", 2020, "C580Y", 0.0),))
    wild = _wild_type((("UG", 2020, 1.0),))
    assert (
        anchor_phi_from_efficacy(
            efficacy,
            frequencies,
            wild_type=wild,
            therapy="DHA-PPQ",
            marker_gene="pfk13",
            alleles={"C580Y"},
        )
        is None
    )


def test_the_anchor_respects_the_follow_up_it_was_asked_for() -> None:
    """A 28-day and a 42-day failure rate are different quantities, not noise."""
    efficacy = _efficacy((("UG", 2020, "AL", 500, 0.02), ("UG", 2020, "AL", 500, 0.20)))
    efficacy.loc[1, "follow_up_days"] = 42
    frequencies = _frequencies((("UG", 2020, "C580Y", 0.0),))
    wild = _wild_type((("UG", 2020, 1.0),))
    anchor = anchor_phi_from_efficacy(
        efficacy,
        frequencies,
        wild_type=wild,
        therapy="AL",
        marker_gene="pfk13",
        alleles={"C580Y"},
        follow_up_days=28,
    )
    assert anchor is not None
    assert math.isclose(anchor.phi, 0.02)
    assert anchor.patients == 500


def test_no_anchor_when_the_gene_has_no_rows_at_all() -> None:
    efficacy = _efficacy((("UG", 2020, "AL", 500, 0.02),))
    frequencies = _frequencies((("UG", 2020, "C580Y", 0.0),))
    wild = _wild_type((("UG", 2020, 1.0),))
    assert (
        anchor_phi_from_efficacy(
            efficacy,
            frequencies,
            wild_type=wild,
            therapy="AL",
            marker_gene="pfcrt",
            alleles={"K76T"},
        )
        is None
    )


def test_the_anchor_is_immutable() -> None:
    anchor = PhiAnchor(
        phi=0.02,
        patients=100,
        arms=1,
        marker_mass_max=0.0,
        mutant_mass_max=0.0,
        mutant_mass_mean=0.0,
        region_years=(("UG", 2020),),
    )
    with pytest.raises((AttributeError, TypeError)):
        anchor.phi = 0.5  # type: ignore[misc]


# -------------------------------------------------------------- the readers themselves

# The readers are the half of this module that touches WHO's file layout, and until these
# existed they ran in CI only through tests that skip when the download is absent -- which
# is to say they did not run in CI at all.  These write a workbook with the published
# column names and read it back, so a rename or a type change fails here rather than in
# whatever uses the frame three steps later.


def _workbook(path: pathlib.Path, sheets: dict[str, list[list[object]]]) -> pathlib.Path:
    openpyxl = pytest.importorskip("openpyxl")
    book = openpyxl.Workbook()
    book.remove(book.active)
    for name, rows in sheets.items():
        sheet = book.create_sheet(name)
        for row in rows:
            sheet.append(row)
    book.save(path)
    return path


_MARKER_INFO_HEADER = [
    "ID",
    "MM_TYPE",
    "COUNTRY_NAME",
    "ISO2",
    "ADMIN2",
    "SITE_NAME",
    "LATITUDE",
    "LONGITUDE",
    "YEAR_START",
    "PLASMODIUM_SPECIES",
    "SAMPLE_SIZE",
    "DATA_SOURCE",
    "CITATION_URL",
]
_EFFICACY_HEADER = [
    "ID",
    "COUNTRY_NAME",
    "ISO2",
    "ADMIN2",
    "SITE_NAME",
    "LATITUDE",
    "LONGITUDE",
    "YEAR_START",
    "YEAR_END",
    "DRUG_NAME",
    "PLASMODIUM_SPECIES",
    "SAMPLE_SIZE",
    "FOLLOW_UP (days)",
    "POSITIVE_DAY_3 (days)",
    "TREATMENT_FAILURE_PP",
    "TREATMENT_FAILURE_KM",
    "DATA_SOURCE",
    "CITATION_URL",
]


def test_the_marker_reader_joins_two_sheets_and_normalises_as_it_goes(
    tmp_path: pathlib.Path,
) -> None:
    from dse.ingest.who_threats_map import read_marker_studies

    path = _workbook(
        tmp_path / "markers.xlsx",
        {
            "MM_StudyInfo": [
                _MARKER_INFO_HEADER,
                [
                    1,
                    "Pfkelch13",
                    "Uganda",
                    "UG",
                    "Tororo",
                    "Tororo",
                    0.7,
                    34.2,
                    2020,
                    "P. falciparum",
                    150,
                    "a national programme",
                    None,
                ],
                [
                    2,
                    "Pfcrt K76T",
                    "Uganda",
                    "UG",
                    "Tororo",
                    "Tororo",
                    0.7,
                    34.2,
                    2020,
                    "P. falciparum",
                    80,
                    "a national programme",
                    None,
                ],
                [
                    3,
                    "Vector insecticide nonsense",
                    "Uganda",
                    "UG",
                    None,
                    None,
                    None,
                    None,
                    2020,
                    "P. falciparum",
                    10,
                    "elsewhere",
                    None,
                ],
            ],
            "MM_geneMutations": [
                ["ID", "GENOTYPE", "PROPORTION"],
                [1, "WT", "76.00"],
                [1, "C469Y", "24.00"],
                [2, "Pfcrt", "30.00"],
                [2, "WT", "70.00"],
                [3, "WT", "100.00"],
            ],
        },
    )
    studies = read_marker_studies(path)

    assert set(studies["marker_gene"]) == {"pfk13", "pfcrt"}, "the unmapped type must drop"
    crt = studies[(studies["marker_gene"] == "pfcrt") & (studies["genotype_kind"] == "mutant")]
    assert crt["mutation"].iloc[0] == "K76T", "the gene-named mutant must become its codon"
    k13 = studies[studies["mutation"] == "C469Y"].iloc[0]
    assert math.isclose(float(k13["proportion"]), 0.24)
    assert int(k13["denominator"]) == 150
    assert k13["region_code"] == "UG"


def test_an_unmapped_marker_type_is_dropped_rather_than_guessed_a_gene_for(
    tmp_path: pathlib.Path,
) -> None:
    """A wrong gene symbol would join silently to the wrong drug, which is worse than a gap."""
    from dse.ingest.who_threats_map import read_marker_studies

    path = _workbook(
        tmp_path / "unmapped.xlsx",
        {
            "MM_StudyInfo": [
                _MARKER_INFO_HEADER,
                [
                    1,
                    "Something WHO added later",
                    "Kenya",
                    "KE",
                    None,
                    None,
                    None,
                    None,
                    2021,
                    "P. falciparum",
                    50,
                    "a programme",
                    None,
                ],
            ],
            "MM_geneMutations": [["ID", "GENOTYPE", "PROPORTION"], [1, "WT", "100.00"]],
        },
    )
    assert read_marker_studies(path).empty


def test_the_efficacy_reader_turns_text_percentages_into_fractions(
    tmp_path: pathlib.Path,
) -> None:
    from dse.ingest.who_threats_map import read_efficacy_studies

    path = _workbook(
        tmp_path / "efficacy.xlsx",
        {
            "Data": [
                _EFFICACY_HEADER,
                [
                    3,
                    "Cambodia",
                    "KH",
                    "Ratanakiri",
                    "Veun Sai",
                    14.26,
                    106.79,
                    2010,
                    2011,
                    "Artemether-lumefantrine",
                    "P. falciparum",
                    60,
                    28,
                    "3.20",
                    "5.00",
                    "4.90",
                    "a ministry",
                    None,
                ],
            ],
        },
    )
    out = read_efficacy_studies(path)
    row = out.iloc[0]
    assert math.isclose(float(row["treatment_failure"]), 0.05)
    assert math.isclose(float(row["treatment_failure_km"]), 0.049)
    assert math.isclose(float(row["positive_day_3"]), 0.032)
    assert int(row["sample_size"]) == 60
    assert row["therapy"] == "Artemether-lumefantrine"


def test_an_efficacy_row_with_the_literal_text_nan_is_dropped_not_zeroed(
    tmp_path: pathlib.Path,
) -> None:
    """Nine real rows hold the string ``nan``. ``float()`` accepts it.

    Zeroing them would publish nine studies as perfect cures that reported no outcome at
    all, and every one would be pooled into a wild-type ``phi``.
    """
    from dse.ingest.who_threats_map import read_efficacy_studies

    path = _workbook(
        tmp_path / "nan.xlsx",
        {
            "Data": [
                _EFFICACY_HEADER,
                [
                    1,
                    "Kenya",
                    "KE",
                    None,
                    None,
                    None,
                    None,
                    2019,
                    2019,
                    "Artesunate-amodiaquine",
                    "P. falciparum",
                    90,
                    28,
                    "0.00",
                    "nan",
                    "nan",
                    "a ministry",
                    None,
                ],
                [
                    2,
                    "Kenya",
                    "KE",
                    None,
                    None,
                    None,
                    None,
                    2019,
                    2019,
                    "Artesunate-amodiaquine",
                    "P. falciparum",
                    90,
                    28,
                    "0.00",
                    "1.50",
                    "1.50",
                    "a ministry",
                    None,
                ],
            ],
        },
    )
    out = read_efficacy_studies(path)
    assert len(out) == 1
    assert int(out["study_id"].iloc[0]) == 2


def test_a_workbook_whose_columns_moved_is_refused_by_name(tmp_path: pathlib.Path) -> None:
    """Reading WHO's file as published is a contract. A quiet reshape is not a parse."""
    from dse.ingest.who_threats_map import read_efficacy_studies

    path = _workbook(
        tmp_path / "reshaped.xlsx",
        {"Data": [["ID", "COUNTRY", "FAILURE"], [1, "Kenya", "5.00"]]},
    )
    with pytest.raises(ThreatsMapError, match="missing"):
        read_efficacy_studies(path)


def test_a_missing_sheet_is_refused(tmp_path: pathlib.Path) -> None:
    from dse.ingest.who_threats_map import read_marker_studies

    path = _workbook(tmp_path / "wrong.xlsx", {"NotTheSheet": [["ID"], [1]]})
    with pytest.raises(ThreatsMapError):
        read_marker_studies(path)


# ------------------------------------------------------------------- the real download

#: Where the downloads live when they have been committed.  The tests below skip without
#: them rather than carrying a fixture copy: a fixture would drift from WHO's file, and a
#: test that passes against a stale copy of the source is worse than no test.
_DATA = pathlib.Path(__file__).resolve().parents[2] / "data" / "who"
_MARKERS = _DATA / "MTM_MOLECULAR_MARKER_STUDY_20261226.xlsx"
_EFFICACY = _DATA / "MTM_THERAPEUTIC_EFFICACY_STUDY_20261226.xlsx"


def test_a_workbook_without_the_expected_sheets_is_refused_by_name() -> None:
    """Reading WHO's file as published is a contract; a quiet reshape is not a parse."""
    pytest.importorskip("openpyxl")
    missing = _DATA / "does-not-exist.xlsx"
    with pytest.raises((ThreatsMapError, FileNotFoundError, ValueError)):
        from dse.ingest.who_threats_map import read_marker_studies

        read_marker_studies(missing)


@pytest.mark.skipif(not _MARKERS.exists(), reason="the WHO marker download is not committed")
def test_the_real_marker_download_reaches_the_layer_four_contract() -> None:
    pytest.importorskip("openpyxl")
    from dse.ingest.who_threats_map import read_marker_studies

    studies = read_marker_studies(_MARKERS)
    assert len(studies) > 5_000
    assert set(studies["marker_gene"]) <= set(MM_TYPE_TO_GENE.values())

    frequencies = build_marker_frequencies(
        declare_unobserved_absent(studies, alleles={"pfk13": {"C580Y", "R561H"}})
    )
    MarkerFrequencySchema.validate(frequencies)
    # Not `<= 1.0`: a `clip` used to make that assertion unfalsifiable. The reader now
    # raises on an impossible frequency, so reaching this line at all is the assertion.
    assert (frequencies["denominator"] >= 1).all()
    assert frequencies["marker_frequency"].max() <= 1.0


@pytest.mark.skipif(not _MARKERS.exists(), reason="the WHO marker download is not committed")
def test_the_closure_tolerance_sits_in_a_real_gap_in_the_real_file() -> None:
    """0.006 is chosen from this gap, not from a rounding argument.

    Sorted, the deviations ``|total - 1|`` run 0.000, 0.001, 0.002, 0.003 and then jump to
    0.010 with nothing in between, so every tolerance in (0.003, 0.010) gives the same
    split. This pins the gap, because if a future download fills it the constant stops
    being a choice between two kinds of survey and starts being arbitrary.
    """
    pytest.importorskip("openpyxl")
    from dse.ingest.who_threats_map import read_marker_studies

    deviation = (survey_resolution(read_marker_studies(_MARKERS))["total"] - 1.0).abs()
    assert deviation[deviation <= PROPORTION_CLOSURE_TOLERANCE].max() <= 0.0031
    assert deviation[deviation > PROPORTION_CLOSURE_TOLERANCE].min() >= 0.0099


@pytest.mark.skipif(not _MARKERS.exists(), reason="the WHO marker download is not committed")
def test_the_real_copy_number_surveys_can_declare_an_amplification_absent() -> None:
    """Both halves of the defect that split fix 1 from fix 2.

    The amplification zero has to be emitted at all (the key collision in
    ``declare_unobserved_absent``), and the survey has to stay resolved once it is (the key
    collision in ``survey_resolution``). With either one wrong, Layer 4 can answer only
    where resistance has been found.
    """
    pytest.importorskip("openpyxl")
    from dse.ingest.who_threats_map import read_marker_studies

    studies = read_marker_studies(_MARKERS)
    resolution = survey_resolution(studies)
    for gene, floor in (("pfmdr1", 450), ("pfplasmepsin2-3", 430)):
        resolved = int(resolution[resolution["marker_gene"] == gene]["is_resolved"].sum())
        assert resolved >= floor, f"{gene}: {resolved} resolved surveys is a null collision"

    frequencies = build_marker_frequencies(
        declare_unobserved_absent(studies, alleles={"pfmdr1": [None]})
    )
    uganda = frequencies[
        (frequencies["region_code"] == "UG")
        & (frequencies["year"] == 2018)
        & (frequencies["marker_gene"] == "pfmdr1")
    ]
    assert len(uganda) == 1, "a 520-isolate survey found no amplification and must say so"
    assert float(uganda["marker_frequency"].iloc[0]) == 0.0
    assert int(uganda["denominator"].iloc[0]) == 520


@pytest.mark.skipif(not _MARKERS.exists(), reason="the WHO marker download is not committed")
def test_no_real_survey_declares_an_allele_absent_that_it_reports_in_a_compound() -> None:
    """The check that closes finding 9 against the file rather than against a separator.

    Five surveys used to fail it, all through ``&``: 1449 and 1498 declared ``C580Y`` absent
    from Indonesia 2015 while reporting ``E461G&C580Y`` in 0.9% of 106 isolates.
    """
    pytest.importorskip("openpyxl")
    from dse.ingest.who_threats_map import read_marker_studies

    studies = read_marker_studies(_MARKERS)
    graded = {
        "F446I",
        "N458Y",
        "M476I",
        "Y493H",
        "R539T",
        "I543T",
        "P553L",
        "R561H",
        "P574L",
        "C580Y",
        "C469Y",
        "A675V",
    }
    filled = declare_unobserved_absent(studies, alleles={"pfk13": graded})
    added = filled.loc[len(studies) :]
    reported: dict[object, set[str]] = {}
    for study_id, label in zip(studies["ID"], studies["mutation"], strict=True):
        if label is None or not isinstance(label, str):
            continue
        reported.setdefault(study_id, set()).update(
            part.strip() for chunk in label.split("/") for part in chunk.split("&")
        )
    offenders = [
        (study_id, allele)
        for study_id, allele in zip(added["ID"], added["mutation"], strict=True)
        if isinstance(allele, str) and allele in reported.get(study_id, set())
    ]
    assert offenders == [], f"absence declared for an allele the survey reports: {offenders[:5]}"


@pytest.mark.skipif(not _EFFICACY.exists(), reason="the WHO efficacy download is not committed")
def test_the_real_efficacy_download_reaches_the_outcome_contract() -> None:
    pytest.importorskip("openpyxl")
    from dse.ingest.who_threats_map import read_efficacy_studies

    efficacy = read_efficacy_studies(_EFFICACY)
    assert len(efficacy) > 1_500
    assert (efficacy["treatment_failure"] >= 0.0).all()
    assert (efficacy["treatment_failure"] <= 1.0).all()
    assert set(efficacy["follow_up_days"]) <= {28, 42}


#: The ``pfk13`` alleles the knowledge base grades ``validated``, which is the set the
#: published ``phi`` figures are measured over.  Spelled out here rather than loaded,
#: because the point of the test below is that the published number depends on this choice
#: and no document named it: the first draft of ``WHO_THREATS_MAP.md`` reported 0.0198
#: without saying that the full graded set gives 0.0203 and ``C580Y``/``R561H`` alone 0.0230.
_VALIDATED_PFK13: frozenset[str] = frozenset(
    {
        "F446I",
        "N458Y",
        "M476I",
        "Y493H",
        "R539T",
        "I543T",
        "P553L",
        "R561H",
        "P574L",
        "C580Y",
        "C469Y",
        "A675V",
    }
)


@pytest.mark.skipif(
    not (_MARKERS.exists() and _EFFICACY.exists()),
    reason="both WHO downloads are needed to anchor phi",
)
def test_the_published_phi_figures_recompute_from_the_committed_workbooks() -> None:
    """The test the first review said was missing, and it would have caught four findings.

    Every figure in ``WHO_THREATS_MAP.md`` section 5 is recomputed here from the two files
    in ``data/who/``, with the allele set, the follow-up and both ceilings stated, because
    the number moves with all of them and none of them was written down. If WHO republishes
    the download, this fails and the document has to be re-derived rather than quietly
    becoming false.
    """
    pytest.importorskip("openpyxl")
    from dse.ingest.who_threats_map import read_efficacy_studies, read_marker_studies

    studies = read_marker_studies(_MARKERS)
    efficacy = read_efficacy_studies(_EFFICACY)
    filled = declare_unobserved_absent(studies, alleles={"pfk13": _VALIDATED_PFK13})
    frequencies = build_marker_frequencies(filled)
    wild_type = build_wild_type_fractions(filled)

    expected = {
        "Artemether-lumefantrine": (0.0162, 13_973, 200),
        "Artesunate-amodiaquine": (0.0149, 6_176, 78),
    }
    for therapy, (phi, patients, arms) in expected.items():
        anchor = anchor_phi_from_efficacy(
            efficacy,
            frequencies,
            wild_type=wild_type,
            therapy=therapy,
            marker_gene="pfk13",
            alleles=_VALIDATED_PFK13,
            follow_up_days=28,
        )
        assert anchor is not None, therapy
        assert math.isclose(anchor.phi, phi, abs_tol=5e-5), f"{therapy}: {anchor.phi}"
        assert anchor.patients == patients, f"{therapy}: {anchor.patients}"
        assert anchor.arms == arms, f"{therapy}: {anchor.arms}"
        # The mixture the patients came from is what bounds the bias, and it must stay far
        # enough below the admission ceiling that the correction is small.
        assert anchor.mutant_mass_mean <= 0.006, f"{therapy}: {anchor.mutant_mass_mean}"
        assert anchor.mutant_mass_max <= 0.02


@pytest.mark.skipif(
    not (_MARKERS.exists() and _EFFICACY.exists()),
    reason="both WHO downloads are needed to pair them",
)
def test_the_two_downloads_pair_in_enough_places_to_be_worth_joining() -> None:
    """The number the contribution rests on, pinned so a bad merge cannot hide.

    426 country-year-site triples carry both a marker survey and an efficacy study. If a
    future change to either reader drops that towards zero the join still "works" and
    answers nothing, which is exactly the failure this asserts against.
    """
    pytest.importorskip("openpyxl")
    from dse.ingest.who_threats_map import read_efficacy_studies, read_marker_studies

    markers = read_marker_studies(_MARKERS)
    efficacy = read_efficacy_studies(_EFFICACY)
    marker_keys = set(zip(markers["region_code"], markers["year"], strict=True))
    efficacy_keys = set(zip(efficacy["region_code"], efficacy["year_start"], strict=True))
    # 254 at the time of writing. The bound is tight on purpose: an earlier `> 200` let a
    # 21% regression pass unnoticed, and this is the number the contribution rests on.
    assert len(marker_keys & efficacy_keys) >= 250


# --------------------------------------------------------- what the outcome column holds
#
# ``docs/PCR_CORRECTION.md`` settles whether ``TREATMENT_FAILURE_PP`` counts recrudescence
# only.  It does.  These four tests are what that document points a reader at: the first
# refuses a species the finding does not cover, and the other three re-derive from the real
# download the internal evidence the document quotes, so a future WHO file that silently
# changed method would fail here rather than in a dissertation.


def test_a_relapsing_species_is_refused_rather_than_anchored() -> None:
    """A relapse is not a drug failure, and no genotyping tells the two apart.

    ``None`` means "no data qualified".  Asking for *P. vivax* is not that; it is asking
    for a quantity the source cannot hold, so it raises.
    """
    efficacy = _efficacy((("UG", 2020, "AL", 500, 0.02),))
    efficacy["species"] = "P. vivax"
    frequencies = _frequencies((("UG", 2020, "C580Y", 0.0),))
    with pytest.raises(ValueError, match="relapse"):
        anchor_phi_from_efficacy(
            efficacy,
            frequencies,
            wild_type=_wild_type((("UG", 2020, 1.0),)),
            therapy="AL",
            marker_gene="pfk13",
            alleles={"C580Y"},
            species="P. vivax",
        )


@pytest.mark.skipif(not _EFFICACY.exists(), reason="the WHO efficacy download is not committed")
def test_the_failure_rates_look_like_a_recrudescence_only_indicator() -> None:
    """Internal evidence for §4, re-derived rather than quoted.

    Two patterns, either of which breaking would mean the published quantity had changed.
    A majority of *exact* zeros cannot happen in a 28-day uncorrected rate across these
    high-transmission settings; and the Kaplan-Meier estimate sits at or below the
    per-protocol fraction because the corrected survival analysis censors reinfected
    patients, where an uncorrected one would accrue them as events and run above it.
    """
    pytest.importorskip("openpyxl")
    from dse.ingest.who_threats_map import TREATMENT_FAILURE_IS_PCR_CORRECTED, read_efficacy_studies

    assert TREATMENT_FAILURE_IS_PCR_CORRECTED
    efficacy = read_efficacy_studies(_EFFICACY)
    falciparum = efficacy[efficacy["species"] == "P. falciparum"]
    assert (falciparum["treatment_failure"] == 0.0).mean() > 0.5

    both = efficacy.dropna(subset=["treatment_failure_km"])
    difference = both["treatment_failure_km"] - both["treatment_failure"]
    assert difference.mean() <= 0.0
    assert int((difference > 1e-9).sum()) * 5 < int((difference < -1e-9).sum())


@pytest.mark.skipif(not _EFFICACY.exists(), reason="the WHO efficacy download is not committed")
def test_the_measured_anchor_rests_only_on_twenty_eight_day_arms() -> None:
    """A day-28 and a day-42 failure rate are different quantities (§4).

    ``phi`` is defined in :mod:`dse.decision.combine` as 28-day PCR-corrected
    recrudescence.  The therapies that produced an anchor are 28-day therapies in this
    source; piperaquine's 42-day window belongs to a therapy that produced none.  If a
    later download moved artemether-lumefantrine to 42 days, pooling would silently mix
    two outcomes, and this is where that shows.
    """
    pytest.importorskip("openpyxl")
    from dse.ingest.who_threats_map import read_efficacy_studies

    efficacy = read_efficacy_studies(_EFFICACY)
    falciparum = efficacy[efficacy["species"] == "P. falciparum"]
    for therapy in ("Artemether-lumefantrine", "Artesunate-amodiaquine"):
        arms = falciparum[falciparum["therapy"] == therapy]
        assert len(arms) > 100
        assert (arms["follow_up_days"] == 28).mean() > 0.99


@pytest.mark.skipif(not _EFFICACY.exists(), reason="the WHO efficacy download is not committed")
def test_the_one_country_who_flags_as_uncorrected_is_not_in_this_download() -> None:
    """§6.2: WHO's 2020 report names Haiti's chloroquine studies as not PCR corrected.

    Those rows are absent here, which is why the per-row caveat stays a caveat rather than
    a known contamination. If a later download adds them, this fails and the document's
    §6.2 has to be rewritten before any figure from it is quoted.
    """
    pytest.importorskip("openpyxl")
    from dse.ingest.who_threats_map import read_efficacy_studies

    efficacy = read_efficacy_studies(_EFFICACY)
    assert "HT" not in set(efficacy["region_code"])
