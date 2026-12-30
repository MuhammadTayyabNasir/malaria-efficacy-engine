"""Boundary tests for the Layer 3 to Layer 4 join.

These run against the **real** mechanism knowledge base rather than a fixture, because the
properties under test are properties of the curated data as much as of the code: that
lumefantrine's marker selects towards wild type, that chloroquine is exposed to two genes,
that the partner drugs carry no validated marker. A fixture would let the data drift away
from the assumptions the module is built on without any test noticing.
"""

from __future__ import annotations

import pandas as pd
import pytest

from dse.decision import (
    DecisionInputs,
    DecisionPolicy,
    EvidenceBasis,
    PhiSource,
    Provenance,
    TherapyScope,
    assemble_component,
    decide,
)
from dse.decision.assemble import AssemblyError
from dse.mechanism import load_resistance_markers, markers_for_drug

REGION = "UGA"
YEAR = 2020

#: The reference pair from docs/FAILURE_RESPONSE_CURVE.md section 3, for artemisinin.
PHI_WT, PHI_RES = 0.311, 0.759

VALIDATED = frozenset({"validated"})

pytestmark = pytest.mark.boundary

# The assembly itself needs no chemistry, but these tests read the *real* knowledge base on
# purpose, and loading it re-derives every SMILES' InChIKey -- which needs RDKit.  The CI job
# that exercises the core with the optional engines absent must therefore skip them, exactly as
# it skips ``test_mechanism_kb.py``.  Keeping the real data is the deliberate trade: a fixture
# would let the knowledge base drift away from the assumptions in ``assemble.py`` unnoticed.
rdkit = pytest.importorskip("rdkit", reason="the mechanism knowledge base verifies structures")


@pytest.fixture(scope="module")
def markers() -> pd.DataFrame:
    return load_resistance_markers()


def _frequencies(
    gene: str,
    mutations: list[str | None],
    *,
    frequency: float = 0.02,
    denominator: int = 120,
    imputed: bool = False,
    region: str = REGION,
    year: int = YEAR,
) -> pd.DataFrame:
    """A Layer 3 table carrying one row per named allele."""
    return pd.DataFrame(
        [
            {
                "region_code": region,
                "year": year,
                "marker_gene": gene,
                "mutation": item,
                "marker_frequency": frequency,
                "denominator": denominator,
                "is_imputed": imputed,
                "source": "test",
            }
            for item in mutations
        ]
    )


def _validated_pfk13(markers: pd.DataFrame) -> list[str | None]:
    rows = markers_for_drug(markers, "artemisinin")
    return sorted(rows[rows["association_strength"] == "validated"]["mutation"])


def _artemisinin(markers: pd.DataFrame, **kwargs: object) -> pd.DataFrame:
    return _frequencies("pfk13", _validated_pfk13(markers), **kwargs)  # type: ignore[arg-type]


# --------------------------------------------------------------------------------------
# The path that works
# --------------------------------------------------------------------------------------


def test_a_component_is_assembled_from_one_gene_and_its_frequencies(
    markers: pd.DataFrame,
) -> None:
    alleles = _validated_pfk13(markers)
    component = assemble_component(
        "artemisinin",
        markers=markers,
        frequencies=_artemisinin(markers),
        region_code=REGION,
        year=YEAR,
        phi_wild_type=PHI_WT,
        phi_marker=PHI_RES,
        phi_source=PhiSource.CLINICAL,
        accepted_strengths=VALIDATED,
    )

    assert component.name == "artemisinin"
    assert component.basis is EvidenceBasis.VALIDATED
    assert len(component.classes) == 2
    assert component.frequency_mass == pytest.approx(1.0)

    resistant = next(item for item in component.classes if item.is_resistant)
    assert resistant.local_frequency == pytest.approx(0.02 * len(alleles))
    assert resistant.failure_probability == PHI_RES


def test_alleles_at_one_locus_add_rather_than_multiply(markers: pd.DataFrame) -> None:
    """The assumption the module is built on, asserted rather than left in prose.

    A parasite carries one ``pfk13`` allele, so the marker-carrying fraction is the sum over
    accepted alleles. Were they combined as independent probabilities the mass would be
    ``1 - 0.98 ** n``, which is smaller, and the component would understate resistance.
    """
    alleles = _validated_pfk13(markers)
    component = assemble_component(
        "artemisinin",
        markers=markers,
        frequencies=_artemisinin(markers),
        region_code=REGION,
        year=YEAR,
        phi_wild_type=PHI_WT,
        phi_marker=PHI_RES,
        phi_source=PhiSource.CLINICAL,
        accepted_strengths=VALIDATED,
    )
    resistant = next(item for item in component.classes if item.is_resistant)

    additive = 0.02 * len(alleles)
    independent = 1.0 - 0.98 ** len(alleles)
    assert resistant.local_frequency == pytest.approx(additive)
    assert additive > independent


def test_the_expected_failure_matches_the_mixture_computed_by_hand(
    markers: pd.DataFrame,
) -> None:
    alleles = _validated_pfk13(markers)
    component = assemble_component(
        "artemisinin",
        markers=markers,
        frequencies=_artemisinin(markers),
        region_code=REGION,
        year=YEAR,
        phi_wild_type=PHI_WT,
        phi_marker=PHI_RES,
        phi_source=PhiSource.CLINICAL,
        accepted_strengths=VALIDATED,
    )
    mass = 0.02 * len(alleles)
    assert component.expected_failure() == pytest.approx((1.0 - mass) * PHI_WT + mass * PHI_RES)


def test_an_imputed_frequency_marks_the_whole_component_imputed(
    markers: pd.DataFrame,
) -> None:
    """One borrowed row is enough: a component is only as local as its weakest row."""
    frequencies = _artemisinin(markers)
    frequencies.loc[0, "is_imputed"] = True

    component = assemble_component(
        "artemisinin",
        markers=markers,
        frequencies=frequencies,
        region_code=REGION,
        year=YEAR,
        phi_wild_type=PHI_WT,
        phi_marker=PHI_RES,
        phi_source=PhiSource.CLINICAL,
        accepted_strengths=VALIDATED,
    )
    assert all(item.provenance is Provenance.IMPUTED for item in component.classes)


def test_the_phi_source_passes_through_untouched(markers: pd.DataFrame) -> None:
    """The module supplies ``pi``; it must never relabel where ``phi`` came from."""
    component = assemble_component(
        "artemisinin",
        markers=markers,
        frequencies=_artemisinin(markers),
        region_code=REGION,
        year=YEAR,
        phi_wild_type=PHI_WT,
        phi_marker=PHI_RES,
        phi_source=PhiSource.ASSUMED,
        accepted_strengths=VALIDATED,
    )
    assert component.weakest_phi_source() is PhiSource.ASSUMED


# --------------------------------------------------------------------------------------
# Lumefantrine: the mutation is not the resistant allele
# --------------------------------------------------------------------------------------


def test_the_knowledge_base_still_records_lumefantrine_as_wild_type_selection(
    markers: pd.DataFrame,
) -> None:
    """Pins the data fact the inversion logic exists for.

    If this fails, the knowledge base has changed and the inversion branch below is testing
    something that no longer happens.
    """
    rows = markers_for_drug(markers, "lumefantrine")
    assert "wild_type_allele_selection" in set(rows["mutation_kind"])


def test_selection_towards_wild_type_puts_the_elevated_phi_on_the_wild_type_class(
    markers: pd.DataFrame,
) -> None:
    """Lumefantrine selects towards ``pfmdr1`` N86, so wild type is the tolerant class.

    Reading "mutation present" as "resistant" would invert this drug's answer, which is why
    the module reads ``mutation_kind`` rather than counting mutations.
    """
    component = assemble_component(
        "lumefantrine",
        markers=markers,
        frequencies=_frequencies("pfmdr1", ["N86"], frequency=0.3),
        region_code=REGION,
        year=YEAR,
        phi_wild_type=0.1,
        phi_marker=0.5,
        phi_source=PhiSource.CLINICAL,
        accepted_strengths=frozenset({"yet_to_be_validated"}),
    )

    resistant = next(item for item in component.classes if item.is_resistant)
    assert resistant.label.endswith("wild type")
    assert resistant.failure_probability == 0.5
    assert resistant.local_frequency == pytest.approx(0.7)


# --------------------------------------------------------------------------------------
# The refusals, each for a different reason
# --------------------------------------------------------------------------------------


def test_an_unknown_drug_is_refused_and_not_treated_as_marker_free(
    markers: pd.DataFrame,
) -> None:
    with pytest.raises(AssemblyError, match="holds nothing about"):
        assemble_component(
            "aspirin",
            markers=markers,
            frequencies=_artemisinin(markers),
            region_code=REGION,
            year=YEAR,
            phi_wild_type=PHI_WT,
            phi_marker=PHI_RES,
            phi_source=PhiSource.CLINICAL,
        )


@pytest.mark.parametrize("drug", ["chloroquine", "piperaquine"])
def test_a_drug_exposed_to_two_genes_is_refused_rather_than_assuming_linkage(
    markers: pd.DataFrame, drug: str
) -> None:
    """Combining two loci needs their joint distribution, which marker frequencies lack."""
    with pytest.raises(AssemblyError, match="more than one gene"):
        assemble_component(
            drug,
            markers=markers,
            frequencies=_frequencies("pfcrt", ["H97Y"]),
            region_code=REGION,
            year=YEAR,
            phi_wild_type=PHI_WT,
            phi_marker=PHI_RES,
            phi_source=PhiSource.CLINICAL,
        )


def test_a_partner_drug_with_no_validated_marker_is_refused_by_default(
    markers: pd.DataFrame,
) -> None:
    """WHO's position, not this module's: resistance expected, no marker validated.

    This is why an artemisinin-based combination cannot be assembled as a pair today, and
    the refusal is the honest output rather than a gap to be filled with a default.
    """
    with pytest.raises(AssemblyError, match="no marker usable as a genotype class"):
        assemble_component(
            "lumefantrine",
            markers=markers,
            frequencies=_frequencies("pfmdr1", ["N86"]),
            region_code=REGION,
            year=YEAR,
            phi_wild_type=PHI_WT,
            phi_marker=PHI_RES,
            phi_source=PhiSource.CLINICAL,
        )


def test_a_missing_allele_frequency_is_refused_not_read_as_absent(
    markers: pd.DataFrame,
) -> None:
    """The failure mode Layer 4 exists to refuse: a survey gap reading as no resistance."""
    alleles = _validated_pfk13(markers)
    partial = _frequencies("pfk13", alleles[:-1])

    with pytest.raises(AssemblyError, match="has no frequency"):
        assemble_component(
            "artemisinin",
            markers=markers,
            frequencies=partial,
            region_code=REGION,
            year=YEAR,
            phi_wild_type=PHI_WT,
            phi_marker=PHI_RES,
            phi_source=PhiSource.CLINICAL,
            accepted_strengths=VALIDATED,
        )


def test_the_wrong_year_is_a_missing_frequency_and_not_a_silent_fallback(
    markers: pd.DataFrame,
) -> None:
    with pytest.raises(AssemblyError, match="has no frequency"):
        assemble_component(
            "artemisinin",
            markers=markers,
            frequencies=_artemisinin(markers, year=2019),
            region_code=REGION,
            year=YEAR,
            phi_wild_type=PHI_WT,
            phi_marker=PHI_RES,
            phi_source=PhiSource.CLINICAL,
            accepted_strengths=VALIDATED,
        )


def test_the_wrong_region_is_a_missing_frequency_and_not_a_silent_fallback(
    markers: pd.DataFrame,
) -> None:
    with pytest.raises(AssemblyError, match="has no frequency"):
        assemble_component(
            "artemisinin",
            markers=markers,
            frequencies=_artemisinin(markers, region="KEN"),
            region_code=REGION,
            year=YEAR,
            phi_wild_type=PHI_WT,
            phi_marker=PHI_RES,
            phi_source=PhiSource.CLINICAL,
            accepted_strengths=VALIDATED,
        )


def test_a_thin_survey_is_refused_when_a_minimum_denominator_is_asked_for(
    markers: pd.DataFrame,
) -> None:
    with pytest.raises(AssemblyError, match="below the 30 this call requires"):
        assemble_component(
            "artemisinin",
            markers=markers,
            frequencies=_artemisinin(markers, denominator=4),
            region_code=REGION,
            year=YEAR,
            phi_wild_type=PHI_WT,
            phi_marker=PHI_RES,
            phi_source=PhiSource.CLINICAL,
            accepted_strengths=VALIDATED,
            minimum_denominator=30,
        )


def test_frequencies_summing_above_one_are_refused_and_never_clipped(
    markers: pd.DataFrame,
) -> None:
    """A sum above one means the rows double-count or mix loci. Clipping would hide that."""
    with pytest.raises(AssemblyError, match="Alleles at one locus are mutually exclusive"):
        assemble_component(
            "artemisinin",
            markers=markers,
            frequencies=_artemisinin(markers, frequency=0.5),
            region_code=REGION,
            year=YEAR,
            phi_wild_type=PHI_WT,
            phi_marker=PHI_RES,
            phi_source=PhiSource.CLINICAL,
            accepted_strengths=VALIDATED,
        )


# --------------------------------------------------------------------------------------
# Boundaries on the frequency itself
# --------------------------------------------------------------------------------------


@pytest.mark.parametrize("mass", [0.0, 1.0])
def test_the_extremes_of_frequency_assemble_without_a_degenerate_class(
    markers: pd.DataFrame, mass: float
) -> None:
    """Zero and one are legitimate survey findings, not errors.

    At either extreme one class carries no weight, and Layer 4's mixture handles that
    arithmetically. What must not happen is a refusal, because "no resistance found in 120
    isolates" is a real and useful answer.
    """
    component = assemble_component(
        "mefloquine",
        markers=markers,
        frequencies=_frequencies("pfmdr1", [None], frequency=mass),
        region_code=REGION,
        year=YEAR,
        phi_wild_type=0.1,
        phi_marker=0.6,
        phi_source=PhiSource.CLINICAL,
    )
    assert component.frequency_mass == pytest.approx(1.0)
    assert component.expected_failure() == pytest.approx(0.1 + mass * 0.5)


def test_a_denominator_below_one_is_refused_by_the_contract(markers: pd.DataFrame) -> None:
    """A frequency measured in zero isolates is not a measurement."""
    with pytest.raises(Exception, match="denominator"):
        assemble_component(
            "mefloquine",
            markers=markers,
            frequencies=_frequencies("pfmdr1", [None], denominator=0),
            region_code=REGION,
            year=YEAR,
            phi_wild_type=0.1,
            phi_marker=0.6,
            phi_source=PhiSource.CLINICAL,
        )


def test_a_copy_number_marker_is_labelled_as_amplified_rather_than_by_a_codon(
    markers: pd.DataFrame,
) -> None:
    """``pfmdr1`` amplification has no codon, and the label must not imply one."""
    component = assemble_component(
        "mefloquine",
        markers=markers,
        frequencies=_frequencies("pfmdr1", [None], frequency=0.15),
        region_code=REGION,
        year=YEAR,
        phi_wild_type=0.1,
        phi_marker=0.6,
        phi_source=PhiSource.CLINICAL,
    )
    resistant = next(item for item in component.classes if item.is_resistant)
    assert resistant.label == "pfmdr1 amplified"


def test_widening_to_an_ungraded_strength_yields_an_unknown_basis_not_a_crash(
    markers: pd.DataFrame,
) -> None:
    """A caller may insist on an ungraded marker, and the component must say so.

    ``yet_to_be_validated`` is WHO's "resistance expected, no marker validated". Accepting it
    is a choice the caller is allowed to make, and the returned basis is ``UNKNOWN`` so that
    ``DecisionPolicy.require_measured_resistance`` refuses it downstream rather than this
    module deciding on the caller's behalf.
    """
    component = assemble_component(
        "lumefantrine",
        markers=markers,
        frequencies=_frequencies("pfmdr1", ["N86"], frequency=0.3),
        region_code=REGION,
        year=YEAR,
        phi_wild_type=0.1,
        phi_marker=0.5,
        phi_source=PhiSource.CLINICAL,
        accepted_strengths=frozenset({"yet_to_be_validated"}),
    )
    assert component.basis is EvidenceBasis.UNKNOWN


def test_a_strength_the_knowledge_base_does_not_use_is_rejected(
    markers: pd.DataFrame,
) -> None:
    """Catches a typo in a caller's filter before it silently accepts nothing."""
    with pytest.raises(ValueError, match="not strengths the knowledge base uses"):
        assemble_component(
            "artemisinin",
            markers=markers,
            frequencies=_artemisinin(markers),
            region_code=REGION,
            year=YEAR,
            phi_wild_type=PHI_WT,
            phi_marker=PHI_RES,
            phi_source=PhiSource.CLINICAL,
            accepted_strengths=frozenset({"validated", "very_validated"}),
        )


def test_the_component_a_basis_comes_from_is_its_weakest_accepted_marker(
    markers: pd.DataFrame,
) -> None:
    """Accepting validated and candidate alleles together gives a candidate component."""
    rows = markers_for_drug(markers, "artemisinin")
    both = sorted(
        rows[rows["association_strength"].isin({"validated", "candidate_or_associated"})][
            "mutation"
        ]
    )
    component = assemble_component(
        "artemisinin",
        markers=markers,
        frequencies=_frequencies("pfk13", both, frequency=0.001),
        region_code=REGION,
        year=YEAR,
        phi_wild_type=PHI_WT,
        phi_marker=PHI_RES,
        phi_source=PhiSource.CLINICAL,
        accepted_strengths=frozenset({"validated", "candidate_or_associated"}),
    )
    assert component.basis is EvidenceBasis.CANDIDATE


def test_the_join_reaches_a_decision_end_to_end(markers: pd.DataFrame) -> None:
    """Layer 2 and Layer 3 in, an answer out -- the thing the project is for.

    Nothing here is a mock. The markers are the curated knowledge base, the frequencies are
    in Layer 3's own contract, and ``decide`` is Layer 4 unchanged. What the test pins is
    that the three meet at all, and that the answer carries where it came from.
    """
    component = assemble_component(
        "artemisinin",
        markers=markers,
        frequencies=_artemisinin(markers),
        region_code=REGION,
        year=YEAR,
        phi_wild_type=PHI_WT,
        phi_marker=PHI_RES,
        phi_source=PhiSource.CLINICAL,
        accepted_strengths=VALIDATED,
    )
    decision = decide(
        DecisionInputs(
            inchikey="BLUAFEHZUWYNDE-NNWCWBAJSA-N",
            region_code=REGION,
            year=YEAR,
            therapy=TherapyScope.whole("Artemisinin", ("artemisinin",)),
            chemistry_score=0.93,
            components=(component,),
        ),
        policy=DecisionPolicy(),
    )

    assert decision.withheld is None
    assert decision.predicted_failure == pytest.approx(component.expected_failure())
    assert decision.probability == pytest.approx(1.0 - component.expected_failure())
    assert decision.component_failures == {
        "artemisinin": pytest.approx(component.expected_failure())
    }
    assert decision.weakest_basis is EvidenceBasis.VALIDATED
    assert decision.weakest_phi_source is PhiSource.CLINICAL
    assert not decision.rests_on_predicted_phi
    assert decision.chemistry_score == 0.93


def test_a_high_chemistry_score_does_not_move_the_assembled_answer(
    markers: pd.DataFrame,
) -> None:
    """The dashed line in ARCHITECTURE_LAYERS.md, asserted on a real assembled component.

    A molecule Layer 1 is certain about and one it is hopeless about must produce the same
    failure probability, because the answer comes from Layers 2 and 3.
    """

    def _answer(score: float) -> float | None:
        component = assemble_component(
            "artemisinin",
            markers=markers,
            frequencies=_artemisinin(markers),
            region_code=REGION,
            year=YEAR,
            phi_wild_type=PHI_WT,
            phi_marker=PHI_RES,
            phi_source=PhiSource.CLINICAL,
            accepted_strengths=VALIDATED,
        )
        return decide(
            DecisionInputs(
                inchikey="BLUAFEHZUWYNDE-NNWCWBAJSA-N",
                region_code=REGION,
                year=YEAR,
                therapy=TherapyScope.whole("Artemisinin", ("artemisinin",)),
                chemistry_score=score,
                components=(component,),
            ),
            policy=DecisionPolicy(),
        ).predicted_failure

    assert _answer(0.99) == pytest.approx(_answer(0.01))


def test_a_two_component_therapy_assembles_and_multiplies_across_components(
    markers: pd.DataFrame,
) -> None:
    """Sulfadoxine-pyrimethamine: the one real combination whose components are both single-gene.

    This is the fullest demonstration the curated evidence supports -- Layer 2 and Layer 3 in,
    two components out, combined by Layer 4 -- and it also pins the across-component
    multiplication that the pooled form used to destroy. The ``phi`` values are invented for
    the test and labelled ``ASSUMED``; what is asserted is the arithmetic and the labelling,
    never that this therapy works anywhere.
    """
    components = []
    for drug, gene in (("sulfadoxine", "pfdhps"), ("pyrimethamine", "pfdhfr")):
        alleles = sorted(
            {item for item in markers_for_drug(markers, drug)["mutation"] if pd.notna(item)}
        )
        components.append(
            assemble_component(
                drug,
                markers=markers,
                frequencies=_frequencies(gene, list(alleles), frequency=0.05, denominator=200),
                region_code=REGION,
                year=YEAR,
                phi_wild_type=0.15,
                phi_marker=0.65,
                phi_source=PhiSource.ASSUMED,
            )
        )

    decision = decide(
        DecisionInputs(
            inchikey="ZXSQEZNORDWBGZ-UHFFFAOYSA-N",
            region_code=REGION,
            year=YEAR,
            therapy=TherapyScope.whole(
                "Sulfadoxine-pyrimethamine", ("sulfadoxine", "pyrimethamine")
            ),
            chemistry_score=0.5,
            components=tuple(components),
        ),
        # Entitled to permissiveness: the ``phi`` values here are invented and labelled
        # ``ASSUMED`` on purpose, and what is asserted is the across-component
        # multiplication and the labelling, never that this therapy works anywhere. The
        # default policy refuses an assumed ``phi``, which is why this says so by name.
        policy=DecisionPolicy(require_clinical_phi=False),
    )

    expected = components[0].expected_failure() * components[1].expected_failure()
    assert decision.withheld is None
    assert decision.predicted_failure == pytest.approx(expected)
    assert decision.probability == pytest.approx(1.0 - expected)
    assert set(decision.component_failures) == {"sulfadoxine", "pyrimethamine"}
    # The labelling that keeps this from reading as a measurement.
    assert decision.weakest_phi_source is PhiSource.ASSUMED


def test_a_strict_policy_refuses_the_assembled_therapy_whose_phi_was_assumed(
    markers: pd.DataFrame,
) -> None:
    """Assembly supplies ``pi`` honestly; it cannot make an invented ``phi`` acceptable."""
    component = assemble_component(
        "artemisinin",
        markers=markers,
        frequencies=_artemisinin(markers),
        region_code=REGION,
        year=YEAR,
        phi_wild_type=PHI_WT,
        phi_marker=PHI_RES,
        phi_source=PhiSource.ASSUMED,
        accepted_strengths=VALIDATED,
    )
    decision = decide(
        DecisionInputs(
            inchikey="BLUAFEHZUWYNDE-NNWCWBAJSA-N",
            region_code=REGION,
            year=YEAR,
            therapy=TherapyScope.whole("Artemisinin", ("artemisinin",)),
            chemistry_score=0.93,
            components=(component,),
        ),
        policy=DecisionPolicy(require_clinical_phi=True),
    )
    assert decision.withheld is not None
    assert decision.probability is None


# --------------------------------------------------------------------------------------
# WHO's 2026 compendium: the grades that may and may not become a genotype class
# --------------------------------------------------------------------------------------


def test_the_accepted_strengths_cannot_admit_a_potential_marker() -> None:
    """WHO's weakest grade must not become a failure probability.

    The compendium defines a potential marker as one supported by a *single* evidence
    domain.  For lumefantrine that domain is the laboratory, with no clinical and no
    genetic-epidemiology support at all, under a summary text saying the review "did not
    identify any validated or candidate molecular markers associated with lumefantrine
    resistance".  Admitting it would let Layer 4 attach a 28-day treatment-failure
    probability to a genotype class WHO says has no established link to any outcome.
    """
    from dse.decision.assemble import ACCEPTED_STRENGTHS, STRENGTH_BASIS

    assert "potential_marker" not in ACCEPTED_STRENGTHS
    # Known to the vocabulary, so widening is a deliberate act and not a KeyError.
    assert STRENGTH_BASIS["potential_marker"] is EvidenceBasis.UNKNOWN


def test_lumefantrine_is_refused_and_the_refusal_names_the_potential_grade(
    markers: pd.DataFrame,
) -> None:
    """The refusal must say which grades were found, so a reader can check WHO rather than us."""
    with pytest.raises(AssemblyError, match="no marker usable as a genotype class") as caught:
        assemble_component(
            "lumefantrine",
            markers=markers,
            frequencies=_frequencies("pfmdr1", [None]),
            region_code=REGION,
            year=YEAR,
            phi_wild_type=PHI_WT,
            phi_marker=PHI_RES,
            phi_source=PhiSource.CLINICAL,
        )
    assert "potential_marker" in str(caught.value)


def test_a_potential_marker_admitted_on_purpose_still_cannot_reach_an_answer(
    markers: pd.DataFrame,
) -> None:
    """Widening is allowed, but the resulting basis is UNKNOWN and the policy refuses it.

    Two gates, not one: a caller who overrides ``ACCEPTED_STRENGTHS`` does not thereby get
    a number out of the decision layer.
    """
    component = assemble_component(
        "lumefantrine",
        markers=markers,
        frequencies=_frequencies("pfmdr1", [None]),
        region_code=REGION,
        year=YEAR,
        phi_wild_type=PHI_WT,
        phi_marker=PHI_RES,
        phi_source=PhiSource.CLINICAL,
        accepted_strengths=frozenset({"potential_marker"}),
    )
    assert component.basis is EvidenceBasis.UNKNOWN

    decision = decide(
        DecisionInputs(
            inchikey="DYLGFOYVTXJFJP-MYYYXRDXSA-N",
            region_code=REGION,
            year=YEAR,
            therapy=TherapyScope.whole("Lumefantrine", ("lumefantrine",)),
            chemistry_score=0.9,
            components=(component,),
        )
    )
    assert decision.answered is False
    assert decision.probability is None


def test_the_same_gene_and_alteration_is_graded_per_drug_and_never_per_gene(
    markers: pd.DataFrame,
) -> None:
    """``pfmdr1`` amplification: validated for mefloquine, merely potential for lumefantrine.

    One gene, one alteration, two grades, in the same WHO document.  This is the fact that
    makes reading a frequency table by gene symbol alone unsafe, and it is the mistake
    recorded in ``docs/REVIEW_PR8.md``.  If these two ever carry the same grade, something
    has copied one across to the other.
    """

    def amplification(drug: str) -> set[str]:
        rows = markers_for_drug(markers, drug)
        return set(
            rows[rows["mutation_kind"] == "copy_number_amplification"]["association_strength"]
        )

    assert amplification("mefloquine") == {"validated"}
    assert amplification("lumefantrine") == {"potential_marker"}
    assert amplification("mefloquine") != amplification("lumefantrine")


def test_amodiaquine_has_candidate_markers_but_is_still_refused_for_two_genes(
    markers: pd.DataFrame,
) -> None:
    """The 2026 compendium upgraded amodiaquine; the refusal moved, it did not disappear.

    WHO's 2022 strategy said there were no known validated markers for amodiaquine.  Its
    2026 compendium grades two as ``Candidate marker (Epi. & Lab.)``: ``Pfmdr1 N86Y`` and
    the five-locus ``Pfcrt`` 7G8 haplotype.  ``candidate_or_associated`` *is* accepted, so
    the grading gate now opens -- and the next gate holds, because those two markers are in
    two different genes and marker frequencies do not carry their joint distribution.
    """
    rows = markers_for_drug(markers, "amodiaquine")
    candidates = rows[rows["association_strength"] == "candidate_or_associated"]
    assert set(candidates["marker_gene"]) == {"pfmdr1", "pfcrt"}

    with pytest.raises(AssemblyError, match="exposed to more than one gene"):
        assemble_component(
            "amodiaquine",
            markers=markers,
            frequencies=_frequencies("pfmdr1", ["N86Y"]),
            region_code=REGION,
            year=YEAR,
            phi_wild_type=PHI_WT,
            phi_marker=PHI_RES,
            phi_source=PhiSource.CLINICAL,
        )


def test_bare_k76t_is_not_amodiaquines_candidate_haplotype(markers: pd.DataFrame) -> None:
    """The committed WHO download carries bare ``K76T``; amodiaquine's candidate is not that.

    The compendium grades bare ``pfcrt K76T`` as a *validated* marker of **chloroquine**
    resistance and grades amodiaquine against the five-locus haplotype
    ``C72S+K76T+A220S+N326D+I356L`` instead.  ``data/who/`` carries bare ``K76T`` in 205
    rows over 10 countries and nothing that identifies the haplotype, so if these two ever
    became the same string the download would silently answer a different drug's question.
    """
    amodiaquine_pfcrt = markers_for_drug(markers, "amodiaquine")
    alleles = set(amodiaquine_pfcrt[amodiaquine_pfcrt["marker_gene"] == "pfcrt"]["mutation"])
    assert alleles == {"C72S+K76T+A220S+N326D+I356L"}
    assert "K76T" not in alleles
