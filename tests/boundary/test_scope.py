"""Every count `docs/SCOPE.md` quotes, re-measured from the committed WHO download.

A prose document cannot be unit-tested.  The numbers in one can, and these are the numbers
a reader would act on: how much of the efficacy download falls outside the framework's
species scope, which genes exist, and what Pakistan's record actually contains.

The design rule here is that **no number is written twice**.  The document's §8 ledger is
the only place a value is spelled, and this module parses that block and re-measures each
key from ``data/who/``.  Hard-coding the same integer in a test would make the test a copy
of the document rather than a check on it: both would drift together on the next download,
and the failure this module exists to produce -- "the document says 1 714 and the file says
something else" -- could not happen.

The one thing this module does spell out is the *set of keys*: a ledger that silently loses
a line would otherwise pass.  ``test_the_ledger_covers_every_measured_key`` is what makes
deleting a row from the ledger a failure rather than a quiet narrowing of the check.
"""

from __future__ import annotations

import pathlib
import re
from typing import Final

import pandas as pd
import pytest

from dse.ingest.who_threats_map import (
    RELAPSING_SPECIES,
    anchor_phi_from_efficacy,
    build_marker_frequencies,
    build_wild_type_fractions,
    declare_unobserved_absent,
    read_efficacy_studies,
    read_marker_studies,
)

pytestmark = pytest.mark.boundary

_ROOT: Final = pathlib.Path(__file__).resolve().parents[2]
_SCOPE: Final = _ROOT / "docs" / "SCOPE.md"
_DATA: Final = _ROOT / "data" / "who"
_MARKERS: Final = _DATA / "MTM_MOLECULAR_MARKER_STUDY_20261226.xlsx"
_EFFICACY: Final = _DATA / "MTM_THERAPEUTIC_EFFICACY_STUDY_20261226.xlsx"

#: The alleles `data/knowledge/antimalarial_resistance.yaml` grades `validated` that
#: Pakistan actually reports.  Named here rather than loaded from the knowledge base
#: because §6.2's claim is about *these two specifically*: if the knowledge base grades a
#: third Pakistan allele, the document's 0.016 becomes wrong and this test must fail rather
#: than silently track the change.  `test_the_knowledge_base_still_grades_only_these_two`
#: is the half that notices.
_PAKISTAN_VALIDATED_PFK13: Final[frozenset[str]] = frozenset({"C469Y", "M476I"})

#: Every key the ledger must carry.  A ledger missing one of these is a document that has
#: quietly stopped being checked.
_REQUIRED_KEYS: Final[frozenset[str]] = frozenset(
    {
        "marker_rows_total",
        "marker_rows_falciparum",
        "marker_gene_pfk13",
        "marker_gene_pfplasmepsin2-3",
        "marker_gene_pfmdr1",
        "marker_gene_pfcrt",
        "efficacy_arms_total",
        "efficacy_arms_falciparum",
        "efficacy_arms_vivax",
        "efficacy_arms_malariae",
        "efficacy_arms_ovale",
        "efficacy_arms_knowlesi",
        "efficacy_arms_non_falciparum",
        "pakistan_efficacy_arms",
        "pakistan_arms_al",
        "pakistan_arms_assp",
        "pakistan_arms_dhappq",
        "pakistan_arms_chloroquine",
        "pakistan_al_zero_failure_arms",
        "pakistan_al_patients",
        "pakistan_al_duplicated_arms",
        "pakistan_marker_rows",
        "pakistan_marker_sites",
        "pakistan_marker_rows_pfk13",
        "pakistan_marker_rows_pfmdr1",
        "pakistan_pfk13_distinct_mutant_alleles",
        "pakistan_pfk13_mutant_mass_2015",
        "pakistan_pfk13_validated_mass_2015",
        "pakistan_pfk13_validated_mass_2019",
    }
)


def _ledger() -> dict[str, float]:
    """Parse the ``ledger`` fenced block out of ``docs/SCOPE.md``."""
    text = _SCOPE.read_text(encoding="utf-8")
    match = re.search(r"```ledger\n(.*?)```", text, flags=re.DOTALL)
    assert match is not None, f"{_SCOPE} carries no ```ledger``` block"
    values: dict[str, float] = {}
    for raw_line in match.group(1).splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        key, _, raw = line.partition("=")
        values[key.strip()] = float(raw.strip())
    return values


@pytest.fixture(scope="module")
def ledger() -> dict[str, float]:
    return _ledger()


@pytest.fixture(scope="module")
def markers() -> pd.DataFrame:
    pytest.importorskip("openpyxl")
    return read_marker_studies(_MARKERS)


@pytest.fixture(scope="module")
def efficacy() -> pd.DataFrame:
    pytest.importorskip("openpyxl")
    return read_efficacy_studies(_EFFICACY)


def test_the_ledger_covers_every_measured_key(ledger: dict[str, float]) -> None:
    """Deleting a ledger row must fail the suite, not narrow it."""
    assert set(ledger) >= _REQUIRED_KEYS, sorted(_REQUIRED_KEYS - set(ledger))


# ------------------------------------------------------------------ the species boundary


@pytest.mark.skipif(not _EFFICACY.exists(), reason="the WHO efficacy download is not committed")
def test_the_species_split_is_what_the_scope_statement_says(
    efficacy: pd.DataFrame, ledger: dict[str, float]
) -> None:
    """§5's table, re-measured.

    This is the count that bounds the framework's reach before any other filter, so it is
    the one a reader is most likely to carry away from the document.
    """
    counts = efficacy["species"].value_counts()
    assert len(efficacy) == ledger["efficacy_arms_total"]
    for species, key in (
        ("P. falciparum", "efficacy_arms_falciparum"),
        ("P. vivax", "efficacy_arms_vivax"),
        ("P. malariae", "efficacy_arms_malariae"),
        ("P. ovale", "efficacy_arms_ovale"),
        ("P. knowlesi", "efficacy_arms_knowlesi"),
    ):
        assert counts[species] == ledger[key], species
    non_falciparum = int((efficacy["species"] != "P. falciparum").sum())
    assert non_falciparum == ledger["efficacy_arms_non_falciparum"]
    # The arithmetic the document asserts, not just the parts.
    assert non_falciparum + counts["P. falciparum"] == len(efficacy)


@pytest.mark.skipif(
    not (_EFFICACY.exists() and _MARKERS.exists()),
    reason="both WHO downloads are needed to anchor phi",
)
def test_the_species_filter_really_drops_non_falciparum_arms(
    efficacy: pd.DataFrame, markers: pd.DataFrame
) -> None:
    """Written so it fails if the filter is removed.

    ``anchor_phi_from_efficacy`` selects on ``species``.  A filter that stopped filtering
    would quietly pool arms of a different quantity into ``phi`` -- for *P. vivax* and
    *P. ovale*, a relapse rate -- and every downstream number would still look like a
    probability.  So this asserts two things that cannot both survive the filter's removal:
    the relapsing species raise rather than returning a number, and the anchor computed over
    the whole download differs from the one computed over *P. falciparum* alone.

    The second half is what bites.  Deleting the ``species`` raise alone leaves the first
    half failing loudly; deleting the ``species`` *selection* leaves the raise intact and
    only the patient count betrays it.

    The relapsing species are spelled out here rather than iterated from
    ``RELAPSING_SPECIES``, because mutating that constant to ``frozenset()`` made the loop
    run zero times and the whole module passed.  A test that reads its own expectation out
    of the thing under test is not a test.
    """
    assert (
        frozenset({"P. vivax", "P. ovale"}) == RELAPSING_SPECIES
    ), "docs/SCOPE.md section 5 names these two and no others"
    alleles = ("C580Y", "R561H", None)
    studies = declare_unobserved_absent(markers, alleles={"pfk13": {"C580Y", "R561H"}})
    frequencies = build_marker_frequencies(studies)
    wild_type = build_wild_type_fractions(studies)
    kwargs: dict[str, object] = {
        "frequencies": frequencies,
        "wild_type": wild_type,
        "therapy": "Artemether-lumefantrine",
        "marker_gene": "pfk13",
        "alleles": alleles,
        "follow_up_days": 28,
    }

    for species in ("P. vivax", "P. ovale"):
        with pytest.raises(ValueError, match="relapse"):
            anchor_phi_from_efficacy(efficacy, species=species, **kwargs)  # type: ignore[arg-type]

    honest = anchor_phi_from_efficacy(efficacy, species="P. falciparum", **kwargs)  # type: ignore[arg-type]
    assert honest is not None, "the real download must anchor P. falciparum at all"

    # Every arm relabelled falciparum is exactly what dropping the selection would feed in.
    unfiltered = efficacy.copy()
    unfiltered["species"] = "P. falciparum"
    leaked = anchor_phi_from_efficacy(unfiltered, species="P. falciparum", **kwargs)  # type: ignore[arg-type]
    assert leaked is not None
    assert (
        leaked.patients > honest.patients
    ), "the species selection is not reducing the patient count, so it is not selecting"


# --------------------------------------------------------------------- the marker download


@pytest.mark.skipif(not _MARKERS.exists(), reason="the WHO marker download is not committed")
def test_the_marker_download_is_falciparum_only_and_carries_four_genes(
    markers: pd.DataFrame, ledger: dict[str, float]
) -> None:
    """§5 and §6.1.

    The gene list is the binding fact behind §6.1: ``pfdhfr`` and ``pfdhps`` are absent, so
    sulfadoxine-pyrimethamine -- 36% of Pakistan's clinical record -- cannot be reached at
    either end.  Asserting the four genes present is how the absence of the other two is
    pinned without asserting a negative about a file that may grow.
    """
    assert len(markers) == ledger["marker_rows_total"]
    species = markers["PLASMODIUM_SPECIES"].value_counts()
    assert species["P. falciparum"] == ledger["marker_rows_falciparum"]
    assert set(species.index) == {"P. falciparum"}, "a non-falciparum marker row now exists"

    genes = markers["marker_gene"].value_counts()
    assert set(genes.index) == {"pfk13", "pfplasmepsin2-3", "pfmdr1", "pfcrt"}
    for gene in genes.index:
        assert genes[gene] == ledger[f"marker_gene_{gene}"], gene
    assert {"pfdhfr", "pfdhps"}.isdisjoint(
        genes.index
    ), "a sulfadoxine-pyrimethamine gene has appeared; docs/SCOPE.md section 6.1 is now wrong"


# ------------------------------------------------------------------- the Pakistan instance


@pytest.mark.skipif(not _EFFICACY.exists(), reason="the WHO efficacy download is not committed")
def test_the_pakistan_clinical_record_is_what_the_scope_statement_says(
    efficacy: pd.DataFrame, ledger: dict[str, float]
) -> None:
    """§6's table, §6.1's share and §6.5's duplication."""
    pakistan = efficacy[efficacy["region_code"] == "PK"]
    assert len(pakistan) == ledger["pakistan_efficacy_arms"]

    by_therapy = pakistan["therapy"].value_counts()
    assert by_therapy["Artemether-lumefantrine"] == ledger["pakistan_arms_al"]
    assert by_therapy["Artesunate+sulfadoxine-pyrimethamine"] == ledger["pakistan_arms_assp"]
    assert by_therapy["Dihydroartemisinin-piperaquine"] == ledger["pakistan_arms_dhappq"]
    assert by_therapy["Chloroquine"] == ledger["pakistan_arms_chloroquine"]

    al = pakistan[pakistan["therapy"] == "Artemether-lumefantrine"]
    assert int((al["treatment_failure"] == 0.0).sum()) == ledger["pakistan_al_zero_failure_arms"]
    assert int(al["sample_size"].sum()) == ledger["pakistan_al_patients"]

    # Section 6.5: arms that repeat another arm's site, year, denominator and outcome.
    repeated = al.duplicated(
        subset=["year_start", "site_name", "sample_size", "treatment_failure"], keep="first"
    )
    assert int(repeated.sum()) == ledger["pakistan_al_duplicated_arms"]
    assert al["study_id"].nunique() == len(
        al
    ), "the duplicates share a study_id, so they are not the distinct-row defect 6.5 describes"


@pytest.mark.skipif(not _MARKERS.exists(), reason="the WHO marker download is not committed")
def test_the_pakistan_marker_record_is_what_the_scope_statement_says(
    markers: pd.DataFrame, ledger: dict[str, float]
) -> None:
    """§6.4's thinness, and §6.2's allele count."""
    pakistan = markers[markers["region_code"] == "PK"]
    assert len(pakistan) == ledger["pakistan_marker_rows"]
    assert pakistan["SITE_NAME"].nunique() == ledger["pakistan_marker_sites"]

    genes = pakistan["marker_gene"].value_counts()
    assert genes["pfk13"] == ledger["pakistan_marker_rows_pfk13"]
    assert genes["pfmdr1"] == ledger["pakistan_marker_rows_pfmdr1"]

    # Section 6.4: surveys this thin exist, which is why minimum_denominator exists.
    assert int(pakistan["denominator"].min()) <= 2

    mutant = pakistan[
        (pakistan["genotype_kind"] == "mutant") & (pakistan["marker_gene"] == "pfk13")
    ]
    assert mutant["mutation"].nunique() == ledger["pakistan_pfk13_distinct_mutant_alleles"]


@pytest.mark.skipif(not _MARKERS.exists(), reason="the WHO marker download is not committed")
def test_the_pakistan_pfk13_signal_is_low_and_not_absent(
    markers: pd.DataFrame, ledger: dict[str, float]
) -> None:
    """§6.2, the correction this document exists partly to carry.

    Two separate numbers, because conflating them is the error: the **observed** mutant mass
    in 2015 and the **validated** part of it the decision layer may act on.  A test that
    pinned only the second would let "Pakistan is wild type" back in.
    """
    pakistan = markers[(markers["region_code"] == "PK") & (markers["marker_gene"] == "pfk13")]
    mutant_2015 = pakistan[(pakistan["year"] == 2015) & (pakistan["genotype_kind"] == "mutant")]

    observed = float(mutant_2015["proportion"].sum())
    assert observed == pytest.approx(ledger["pakistan_pfk13_mutant_mass_2015"], abs=5e-4)
    assert observed > 0.0, "pfk13 is NOT absent from Pakistan"

    validated = float(
        mutant_2015[mutant_2015["mutation"].isin(_PAKISTAN_VALIDATED_PFK13)]["proportion"].sum()
    )
    assert validated == pytest.approx(ledger["pakistan_pfk13_validated_mass_2015"], abs=5e-4)
    assert 0.0 < validated < observed, (
        "the validated mass must be a strict part of the observed mass; equal means the "
        "grading filter has stopped filtering, and zero means section 6.2 is wrong"
    )

    mutant_2019 = pakistan[(pakistan["year"] == 2019) & (pakistan["genotype_kind"] == "mutant")]
    validated_2019 = float(
        mutant_2019[mutant_2019["mutation"].isin(_PAKISTAN_VALIDATED_PFK13)]["proportion"].sum()
    )
    assert validated_2019 == pytest.approx(ledger["pakistan_pfk13_validated_mass_2019"], abs=5e-4)


@pytest.mark.skipif(not _MARKERS.exists(), reason="the WHO marker download is not committed")
def test_the_knowledge_base_still_grades_only_these_two_pakistan_alleles(
    markers: pd.DataFrame,
) -> None:
    """§6.2's "18 reported, 2 graded" claim, against the knowledge base itself.

    Without this, ``_PAKISTAN_VALIDATED_PFK13`` is an assertion about the knowledge base
    that nothing checks, and grading a third Pakistan allele would leave §6.2's 0.016
    wrong while every test above still passed.
    """
    from dse.mechanism.knowledge_base import load_resistance_markers

    curated = load_resistance_markers(_ROOT / "data" / "knowledge" / "antimalarial_resistance.yaml")
    pfk13 = curated[curated["marker_gene"] == "pfk13"]

    pakistan = markers[
        (markers["region_code"] == "PK")
        & (markers["marker_gene"] == "pfk13")
        & (markers["genotype_kind"] == "mutant")
    ]
    reported = set(pakistan["mutation"].dropna().astype(str))

    graded = reported & set(pfk13["mutation"].astype(str))
    assert graded == set(_PAKISTAN_VALIDATED_PFK13), (
        "the knowledge base's coverage of Pakistan's pfk13 alleles has changed; "
        "docs/SCOPE.md section 6.2 must be re-measured"
    )
    validated = set(pfk13[pfk13["association_strength"] == "validated"]["mutation"].astype(str))
    assert validated >= graded, "a graded Pakistan allele is no longer `validated`"
