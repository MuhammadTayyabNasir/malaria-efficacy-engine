"""Layer 4 must refuse to dress ignorance up as good news.

The decision layer's arithmetic is simple enough to check by hand.  What these tests are
really for is the set of states where a plausible number would be wrong, and above all the
one the module exists to protect: a drug nobody has characterised must not score like a
drug whose resistance mechanisms are known and locally rare.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from dse.decision import (
    Decision,
    DecisionInputs,
    DecisionPolicy,
    EvidenceBasis,
    LocalResistance,
    MechanismExposure,
    Provenance,
    decide,
)

ABSENT_FREQUENCY = float("nan")


def _inputs(
    *,
    chemistry_score: float = 0.9,
    exposures: tuple[MechanismExposure, ...] = (),
    local_resistance: tuple[LocalResistance, ...] = (),
) -> DecisionInputs:
    return DecisionInputs(
        inchikey="WHOCARESAAAAAA-UHFFFAOYSA-N",
        region_code="PAK",
        year=2016,
        chemistry_score=chemistry_score,
        exposures=exposures,
        local_resistance=local_resistance,
    )


# --- the arithmetic -------------------------------------------------------------------


def test_one_mechanism_multiplies_potency_by_the_local_survival_rate() -> None:
    decision = decide(
        _inputs(
            chemistry_score=0.9,
            exposures=(MechanismExposure("pfcrt", 1.0, EvidenceBasis.VALIDATED),),
            local_resistance=(LocalResistance("pfcrt", 0.8, Provenance.MEASURED),),
        )
    )

    assert decision.answered
    assert decision.resistance_pressure == pytest.approx(0.8)
    assert decision.probability == pytest.approx(0.9 * 0.2)


def test_mechanisms_are_weighted_by_exposure_not_averaged_flat() -> None:
    decision = decide(
        _inputs(
            chemistry_score=1.0,
            exposures=(
                MechanismExposure("pfcrt", 0.75),
                MechanismExposure("pfmdr1", 0.25),
            ),
            local_resistance=(
                LocalResistance("pfcrt", 0.8, Provenance.MEASURED),
                LocalResistance("pfmdr1", 0.0, Provenance.MEASURED),
            ),
        )
    )

    # 0.75*0.8 + 0.25*0.0 = 0.6, over a total weight of 1.0. A flat mean would give 0.4.
    assert decision.resistance_pressure == pytest.approx(0.6)


def test_a_measured_zero_leaves_the_chemistry_score_untouched() -> None:
    decision = decide(
        _inputs(
            chemistry_score=0.83,
            exposures=(MechanismExposure("pfkelch13", 1.0),),
            local_resistance=(LocalResistance("pfkelch13", 0.0, Provenance.MEASURED),),
        )
    )

    assert decision.probability == pytest.approx(0.83)
    assert decision.resistance_pressure == pytest.approx(0.0)


# --- the distinction the module exists for ----------------------------------------------


def test_an_uncharacterised_drug_does_not_score_like_a_locally_clean_one() -> None:
    """The decisive case. Naive arithmetic gives both the same cheerful number."""
    known_and_clean = decide(
        _inputs(
            chemistry_score=0.9,
            exposures=(MechanismExposure("pfcrt", 1.0, EvidenceBasis.VALIDATED),),
            local_resistance=(LocalResistance("pfcrt", 0.0, Provenance.MEASURED),),
        )
    )
    uncharacterised = decide(
        _inputs(
            chemistry_score=0.9,
            exposures=(MechanismExposure("unknown", 0.0, EvidenceBasis.UNKNOWN),),
        )
    )

    assert known_and_clean.probability == pytest.approx(0.9)
    assert uncharacterised.probability is None
    assert uncharacterised.withheld is not None
    assert "ignorance about the compound" in uncharacterised.withheld


def test_a_drug_with_no_exposures_at_all_is_withheld_not_scored() -> None:
    decision = decide(_inputs(chemistry_score=0.95))

    assert decision.probability is None
    assert decision.unexplained_exposure == pytest.approx(1.0)
    assert decision.weakest_basis is EvidenceBasis.UNKNOWN


def test_withholding_never_substitutes_the_chemistry_score_for_the_answer() -> None:
    """Returning layer 1's score here would answer a different question silently."""
    decision = decide(_inputs(chemistry_score=0.99))

    assert decision.probability is None
    assert decision.chemistry_score == pytest.approx(0.99), "it is reported, but not as the answer"


def test_probability_and_withheld_are_mutually_exclusive() -> None:
    answered = decide(
        _inputs(
            exposures=(MechanismExposure("pfcrt", 1.0),),
            local_resistance=(LocalResistance("pfcrt", 0.5, Provenance.MEASURED),),
        )
    )
    refused = decide(_inputs())

    for decision in (answered, refused):
        assert (decision.probability is None) != (decision.withheld is None)
        assert decision.answered is (decision.probability is not None)


# --- missing local context ---------------------------------------------------------------


def test_no_local_data_for_any_exposed_mechanism_is_withheld() -> None:
    decision = decide(
        _inputs(
            exposures=(MechanismExposure("pfkelch13", 1.0),),
            local_resistance=(LocalResistance("pfcrt", 0.4, Provenance.MEASURED),),
        )
    )

    assert decision.probability is None
    assert "pfkelch13" in str(decision.withheld)
    assert "potent anywhere" in str(decision.withheld)


def test_an_explicitly_absent_figure_counts_as_no_data_not_as_zero() -> None:
    decision = decide(
        _inputs(
            exposures=(MechanismExposure("pfcrt", 1.0),),
            local_resistance=(LocalResistance("pfcrt", ABSENT_FREQUENCY, Provenance.ABSENT),),
        )
    )

    assert decision.probability is None, "absent must not behave like a measured zero"


def test_an_absent_figure_may_not_carry_a_number() -> None:
    """A number beside ABSENT would be indistinguishable from a measurement."""
    with pytest.raises(ValueError, match="absent"):
        LocalResistance("pfcrt", 0.0, Provenance.ABSENT)


def test_partial_coverage_within_the_policy_is_answered_and_flagged() -> None:
    decision = decide(
        _inputs(
            chemistry_score=1.0,
            exposures=(
                MechanismExposure("pfcrt", 0.8),
                MechanismExposure("pfmdr1", 0.2),
            ),
            local_resistance=(LocalResistance("pfcrt", 0.5, Provenance.MEASURED),),
        )
    )

    assert decision.answered
    assert decision.unexplained_exposure == pytest.approx(0.2)
    # Renormalised over the covered weight, not diluted by the missing one.
    assert decision.resistance_pressure == pytest.approx(0.5)


def test_partial_coverage_beyond_the_policy_is_withheld() -> None:
    decision = decide(
        _inputs(
            exposures=(
                MechanismExposure("pfcrt", 0.5),
                MechanismExposure("pfmdr1", 0.5),
            ),
            local_resistance=(LocalResistance("pfcrt", 0.5, Provenance.MEASURED),),
        )
    )

    assert decision.probability is None
    assert "50%" in str(decision.withheld)
    assert "25%" in str(decision.withheld), "the policy it breached must be stated"


def test_the_coverage_threshold_is_a_policy_not_a_constant() -> None:
    inputs = _inputs(
        exposures=(MechanismExposure("pfcrt", 0.5), MechanismExposure("pfmdr1", 0.5)),
        local_resistance=(LocalResistance("pfcrt", 0.5, Provenance.MEASURED),),
    )

    assert decide(inputs).probability is None
    assert decide(inputs, policy=DecisionPolicy(max_unexplained_exposure=0.5)).answered


# --- provenance ---------------------------------------------------------------------------


def test_an_imputed_figure_is_used_but_marked() -> None:
    decision = decide(
        _inputs(
            exposures=(MechanismExposure("pfcrt", 1.0),),
            local_resistance=(LocalResistance("pfcrt", 0.3, Provenance.IMPUTED),),
        )
    )

    assert decision.answered
    assert decision.rests_on_imputed is True


def test_a_measured_figure_is_not_marked_as_imputed() -> None:
    decision = decide(
        _inputs(
            exposures=(MechanismExposure("pfcrt", 1.0),),
            local_resistance=(LocalResistance("pfcrt", 0.3, Provenance.MEASURED),),
        )
    )

    assert decision.rests_on_imputed is False


def test_one_imputed_mechanism_marks_the_whole_decision() -> None:
    decision = decide(
        _inputs(
            exposures=(MechanismExposure("pfcrt", 0.5), MechanismExposure("pfmdr1", 0.5)),
            local_resistance=(
                LocalResistance("pfcrt", 0.3, Provenance.MEASURED),
                LocalResistance("pfmdr1", 0.3, Provenance.IMPUTED),
            ),
        )
    )

    assert decision.rests_on_imputed is True


def test_a_strict_policy_refuses_to_answer_from_imputed_figures() -> None:
    decision = decide(
        _inputs(
            exposures=(MechanismExposure("pfcrt", 1.0),),
            local_resistance=(LocalResistance("pfcrt", 0.3, Provenance.IMPUTED),),
        ),
        policy=DecisionPolicy(require_measured_resistance=True),
    )

    assert decision.probability is None
    assert "pfcrt" in str(decision.withheld)


def test_the_weakest_evidence_basis_is_reported_not_the_best() -> None:
    decision = decide(
        _inputs(
            exposures=(
                MechanismExposure("pfcrt", 0.5, EvidenceBasis.VALIDATED),
                MechanismExposure("pfmdr1", 0.5, EvidenceBasis.CANDIDATE),
            ),
            local_resistance=(
                LocalResistance("pfcrt", 0.1, Provenance.MEASURED),
                LocalResistance("pfmdr1", 0.1, Provenance.MEASURED),
            ),
        )
    )

    assert decision.weakest_basis is EvidenceBasis.CANDIDATE


# --- the layer boundary ---------------------------------------------------------------------


def test_the_chemistry_input_is_one_number_so_a_feature_matrix_cannot_be_passed() -> None:
    """Layer 4 consumes layer 1's output, never its features; see docs/EPIDEMIOLOGY_JOIN.md."""
    with pytest.raises((ValueError, TypeError)):
        _inputs(chemistry_score=np.zeros(2048, dtype=np.float32))  # type: ignore[arg-type]


# --- input validation -----------------------------------------------------------------------


@pytest.mark.parametrize("score", [-0.01, 1.01, math.inf, math.nan])
def test_a_chemistry_score_outside_zero_to_one_is_refused(score: float) -> None:
    with pytest.raises(ValueError, match="probability"):
        _inputs(chemistry_score=score)


@pytest.mark.parametrize("weight", [-0.1, 1.1, math.nan])
def test_an_exposure_weight_outside_zero_to_one_is_refused(weight: float) -> None:
    with pytest.raises(ValueError, match="weight"):
        MechanismExposure("pfcrt", weight)


@pytest.mark.parametrize("frequency", [-0.1, 1.1])
def test_a_resistance_frequency_outside_zero_to_one_is_refused(frequency: float) -> None:
    with pytest.raises(ValueError, match="frequency"):
        LocalResistance("pfcrt", frequency, Provenance.MEASURED)


def test_an_unnamed_mechanism_is_refused() -> None:
    with pytest.raises(ValueError, match="named"):
        MechanismExposure("", 1.0)


def test_naming_a_mechanism_twice_is_refused_rather_than_silently_resolved() -> None:
    with pytest.raises(ValueError, match="more than once"):
        _inputs(
            exposures=(MechanismExposure("pfcrt", 0.5), MechanismExposure("pfcrt", 0.5)),
        )


def test_naming_a_resistance_figure_twice_is_refused_too() -> None:
    with pytest.raises(ValueError, match="more than once"):
        _inputs(
            exposures=(MechanismExposure("pfcrt", 1.0),),
            local_resistance=(
                LocalResistance("pfcrt", 0.1, Provenance.MEASURED),
                LocalResistance("pfcrt", 0.9, Provenance.MEASURED),
            ),
        )


def test_the_decision_carries_the_region_and_year_it_answered_for() -> None:
    """A probability with no place or date attached is the thing this project is not."""
    decision = decide(
        _inputs(
            exposures=(MechanismExposure("pfcrt", 1.0),),
            local_resistance=(LocalResistance("pfcrt", 0.2, Provenance.MEASURED),),
        )
    )

    assert isinstance(decision, Decision)
    assert (decision.region_code, decision.year) == ("PAK", 2016)


# --- the response curve, which is an open question ------------------------------------------


def test_the_response_curve_is_named_on_the_policy_rather_than_hard_coded() -> None:
    """The shape of the curve is unsettled, so the choice has to be visible and swappable."""
    from dse.decision import ResponseCurve

    assert DecisionPolicy().response_curve is ResponseCurve.LINEAR


def test_the_linear_curve_is_exactly_one_minus_pressure() -> None:
    """Pinned so that replacing the curve cannot change this one silently."""
    decision = decide(
        _inputs(
            chemistry_score=0.6,
            exposures=(MechanismExposure("pfcrt", 1.0),),
            local_resistance=(LocalResistance("pfcrt", 0.25, Provenance.MEASURED),),
        )
    )

    assert decision.probability == pytest.approx(0.6 * 0.75)
