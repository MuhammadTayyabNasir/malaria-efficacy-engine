"""Layer 4 must reproduce the literature's arithmetic, and must refuse to dress ignorance up.

Two kinds of test live here.  The first kind ties this code to published numbers: if the
form drifts, the reproduction tests fail and say so against a citation rather than against
a previous run of itself.  The second kind covers the states where a plausible number would
be wrong -- above all the one the module exists for, where a drug nobody has characterised
must not score like a drug whose markers are known and locally rare.

Reference values throughout are the monotherapy day-28 PCR-corrected failure probabilities
from Nguyen et al.'s 64-genotype table, as recorded in `docs/FAILURE_RESPONSE_CURVE.md`.
"""

from __future__ import annotations

import math
import pathlib

import numpy as np
import pytest

import dse
from dse.decision import (
    ComponentRefusal,
    Decision,
    DecisionInputs,
    DecisionPolicy,
    EvidenceBasis,
    GenotypeClass,
    PhiSource,
    Provenance,
    ResponseCurve,
    TherapyComponent,
    TherapyScope,
    decide,
)

# Nguyen et al., monotherapy failure probabilities (phi).
_CLIN = PhiSource.CLINICAL

ART_WT, ART_RES = 0.311, 0.759
PPQ_WT, PPQ_RES = 0.101, 0.787
LUM_86Y, LUM_N86 = 0.172, 0.281


def _component(
    name: str,
    *,
    resistant_fraction: float,
    phi_wt: float,
    phi_res: float,
    provenance: Provenance = Provenance.MEASURED,
    phi_source: PhiSource = PhiSource.CLINICAL,
    basis: EvidenceBasis = EvidenceBasis.VALIDATED,
) -> TherapyComponent:
    """A two-class component, which the published table makes exact for art, PPQ and MQ."""
    return TherapyComponent(
        name=name,
        classes=(
            GenotypeClass(f"{name}_wt", 1.0 - resistant_fraction, phi_wt, provenance, phi_source),
            GenotypeClass(
                f"{name}_res",
                resistant_fraction,
                phi_res,
                provenance,
                phi_source,
                is_resistant=True,
            ),
        ),
        basis=basis,
    )


_ART = _component("artemisinin", resistant_fraction=0.2, phi_wt=ART_WT, phi_res=ART_RES)
"""A component whose phi values are the published clinical ones."""


def _inputs(
    *,
    components: tuple[TherapyComponent, ...],
    chemistry_score: float = 0.9,
    therapy: TherapyScope | None = None,
) -> DecisionInputs:
    """Inputs whose therapy scope accounts for exactly the components given.

    Most tests here are about the arithmetic or the refusals and not about labelling, so
    the scope defaults to a whole therapy over the components passed.  A test that is about
    labelling supplies its own.
    """
    names = tuple(item.name for item in components)
    if therapy is None:
        therapy = (
            TherapyScope.whole("-".join(names), names)
            if names
            # A drug nobody has characterised has a therapy name and no modelled component,
            # so its scope declares the one component and refuses it. That is the state
            # itself, not a workaround for it.
            else TherapyScope(
                therapy="Uncharacterised monotherapy",
                declared=("the compound",),
                modelled=(),
                refused=(
                    ComponentRefusal(
                        name="the compound",
                        reason="no therapy component is characterised for it",
                    ),
                ),
            )
        )
    return DecisionInputs(
        inchikey="WHOCARESAAAAAA-UHFFFAOYSA-N",
        region_code="UGA",
        year=2024,
        therapy=therapy,
        chemistry_score=chemistry_score,
        components=components,
    )


# --- reproducing the published numbers ---------------------------------------------------


def test_the_worked_example_reproduces_the_documented_figures() -> None:
    """Artemether-lumefantrine, northern Uganda 2024, from FAILURE_RESPONSE_CURVE.md 6.2."""
    decision = decide(
        _inputs(
            components=(
                _component(
                    "artemisinin", resistant_fraction=0.2636, phi_wt=ART_WT, phi_res=ART_RES
                ),
                _component(
                    "lumefantrine", resistant_fraction=0.90, phi_wt=LUM_86Y, phi_res=LUM_N86
                ),
            )
        )
    )

    assert decision.component_failures["artemisinin"] == pytest.approx(0.429, abs=5e-4)
    assert decision.component_failures["lumefantrine"] == pytest.approx(0.270, abs=5e-4)
    assert decision.predicted_failure == pytest.approx(0.116, abs=5e-4)
    assert decision.probability == pytest.approx(0.884, abs=5e-4)


@pytest.mark.parametrize(
    ("art_phi", "table_efficacy", "row"),
    [
        (ART_WT, 0.913, "KNY--C1"),
        (ART_RES, 0.787, "KNY--Y1"),
    ],
)
def test_pure_genotypes_reproduce_rows_of_the_published_table(
    art_phi: float, table_efficacy: float, row: str
) -> None:
    """A fixed genotype is the mixture with all its mass on one class."""
    decision = decide(
        _inputs(
            components=(
                _component("artemisinin", resistant_fraction=0.0, phi_wt=art_phi, phi_res=art_phi),
                _component("lumefantrine", resistant_fraction=0.0, phi_wt=LUM_N86, phi_res=LUM_N86),
            )
        )
    )

    assert decision.probability == pytest.approx(table_efficacy, abs=1e-3), row


def test_failures_multiply_across_components_rather_than_efficacies() -> None:
    """Multiplying efficacies instead is wrong by tens of points, not a rounding matter."""
    art = _component("artemisinin", resistant_fraction=0.0, phi_wt=ART_WT, phi_res=ART_WT)
    ppq = _component("piperaquine", resistant_fraction=0.0, phi_wt=PPQ_WT, phi_res=PPQ_WT)

    decision = decide(_inputs(components=(art, ppq)))

    assert decision.predicted_failure == pytest.approx(ART_WT * PPQ_WT)
    efficacy_product = (1 - ART_WT) * (1 - PPQ_WT)
    assert abs(decision.probability - efficacy_product) > 0.3, "the two are nowhere near"


def test_frequencies_mix_linearly_within_one_component() -> None:
    component = _component("artemisinin", resistant_fraction=0.25, phi_wt=ART_WT, phi_res=ART_RES)

    assert component.expected_failure() == pytest.approx(0.75 * ART_WT + 0.25 * ART_RES)


def test_the_form_generates_the_partner_drug_interaction_on_its_own() -> None:
    """The reason components are not pooled: an additive pressure term cannot do this.

    Adding artemisinin resistance costs far more on a piperaquine-resistant background than
    on a sensitive one.  `docs/FAILURE_RESPONSE_CURVE.md` 5.4 reports about 4 points against
    about 35, matching the empirical contrast.
    """

    def failure(*, art_res: float, ppq_res: float) -> float:
        decision = decide(
            _inputs(
                components=(
                    _component(
                        "artemisinin", resistant_fraction=art_res, phi_wt=ART_WT, phi_res=ART_RES
                    ),
                    _component(
                        "piperaquine", resistant_fraction=ppq_res, phi_wt=PPQ_WT, phi_res=PPQ_RES
                    ),
                )
            )
        )
        assert decision.predicted_failure is not None
        return decision.predicted_failure

    on_sensitive = failure(art_res=1.0, ppq_res=0.0) - failure(art_res=0.0, ppq_res=0.0)
    on_resistant = failure(art_res=1.0, ppq_res=1.0) - failure(art_res=0.0, ppq_res=1.0)

    assert on_sensitive == pytest.approx(0.045, abs=5e-3)
    assert on_resistant == pytest.approx(0.353, abs=5e-3)
    assert on_resistant > 7 * on_sensitive, "the interaction is the point, not a correction"


# --- the correction to my own earlier form --------------------------------------------------


def test_the_legacy_curve_is_kept_only_to_show_how_wrong_it_was() -> None:
    """Same inputs, both forms: the gap is reproducible here and not only in prose."""
    inputs = _inputs(
        components=(
            _component("artemisinin", resistant_fraction=0.2636, phi_wt=ART_WT, phi_res=ART_RES),
            _component("lumefantrine", resistant_fraction=0.90, phi_wt=LUM_86Y, phi_res=LUM_N86),
        )
    )

    evidence_based = decide(inputs)
    legacy = decide(inputs, policy=DecisionPolicy(response_curve=ResponseCurve.LINEAR_SURVIVAL))

    assert evidence_based.predicted_failure == pytest.approx(0.116, abs=5e-4)
    assert legacy.predicted_failure == pytest.approx(0.582, abs=5e-4)
    assert legacy.predicted_failure > 4 * evidence_based.predicted_failure


def test_the_evidence_based_curve_is_the_default() -> None:
    assert DecisionPolicy().response_curve is ResponseCurve.GENOTYPE_MIXTURE


def test_the_legacy_curve_ignores_the_failure_probabilities_entirely() -> None:
    """Which is its defect, stated as a test: phi can be anything and nothing changes."""
    lenient = _inputs(
        components=(_component("artemisinin", resistant_fraction=0.4, phi_wt=0.01, phi_res=0.02),)
    )
    severe = _inputs(
        components=(_component("artemisinin", resistant_fraction=0.4, phi_wt=0.30, phi_res=0.95),)
    )
    policy = DecisionPolicy(response_curve=ResponseCurve.LINEAR_SURVIVAL)

    assert decide(lenient, policy=policy).predicted_failure == pytest.approx(
        decide(severe, policy=policy).predicted_failure
    )
    assert decide(lenient).predicted_failure != pytest.approx(decide(severe).predicted_failure)


def test_the_curve_used_is_recorded_on_the_decision() -> None:
    inputs = _inputs(
        components=(
            _component("artemisinin", resistant_fraction=0.1, phi_wt=ART_WT, phi_res=ART_RES),
        )
    )

    assert decide(inputs).curve is ResponseCurve.GENOTYPE_MIXTURE
    legacy = decide(inputs, policy=DecisionPolicy(response_curve=ResponseCurve.LINEAR_SURVIVAL))
    assert legacy.curve is ResponseCurve.LINEAR_SURVIVAL


# --- what the form structurally cannot say ---------------------------------------------------


def test_certainty_of_success_is_unreachable_while_any_drug_can_fail() -> None:
    """phi_wt > 0 always, so a perfectly sensitive population still carries risk."""
    decision = decide(
        _inputs(
            components=(
                _component("artemisinin", resistant_fraction=0.0, phi_wt=ART_WT, phi_res=ART_RES),
            )
        )
    )

    assert decision.probability is not None
    assert decision.probability < 1.0


def test_certainty_of_failure_is_unreachable_at_published_resistance_values() -> None:
    """With every marker fixed at 100%, artemether-lumefantrine still works most of the time."""
    decision = decide(
        _inputs(
            components=(
                _component("artemisinin", resistant_fraction=1.0, phi_wt=ART_WT, phi_res=ART_RES),
                _component("lumefantrine", resistant_fraction=1.0, phi_wt=LUM_86Y, phi_res=LUM_N86),
            )
        )
    )

    assert decision.predicted_failure is not None
    assert decision.predicted_failure < 0.5, "the old form asserted certainty here"


def test_the_chemistry_score_does_not_enter_the_arithmetic() -> None:
    """Multiplying potency by survival was a category error; layer 1 must feed phi instead.

    Until that calibration exists, layer 1 does not reach layer 4, and this test records
    that gap rather than letting it look connected.
    """
    components = (
        _component("artemisinin", resistant_fraction=0.3, phi_wt=ART_WT, phi_res=ART_RES),
    )

    low = decide(_inputs(components=components, chemistry_score=0.01))
    high = decide(_inputs(components=components, chemistry_score=0.99))

    assert low.probability == pytest.approx(high.probability)
    assert (low.chemistry_score, high.chemistry_score) == (0.01, 0.99), "but it is still recorded"


def test_the_chemistry_input_is_one_number_so_a_feature_matrix_cannot_be_passed() -> None:
    with pytest.raises((ValueError, TypeError)):
        _inputs(
            components=(_component("a", resistant_fraction=0.0, phi_wt=0.2, phi_res=0.3),),
            chemistry_score=np.zeros(2048, dtype=np.float32),  # type: ignore[arg-type]
        )


# --- the distinction the module exists for -------------------------------------------------


def test_an_uncharacterised_drug_does_not_score_like_a_locally_clean_one() -> None:
    """The decisive case. Naive arithmetic gives both the same cheerful number."""
    known_and_clean = decide(
        _inputs(
            components=(
                _component("artemisinin", resistant_fraction=0.0, phi_wt=ART_WT, phi_res=ART_RES),
            )
        )
    )
    uncharacterised = decide(_inputs(components=()))

    assert known_and_clean.answered
    assert uncharacterised.probability is None
    assert "ignorance about the compound" in str(uncharacterised.withheld)


def test_a_component_with_no_known_marker_is_withheld_not_assumed_clean() -> None:
    """There is no frequency that means "unknown", which is why this is structural."""
    decision = decide(
        _inputs(
            components=(
                _component(
                    "novel_partner",
                    resistant_fraction=0.0,
                    phi_wt=0.2,
                    phi_res=0.2,
                    basis=EvidenceBasis.UNKNOWN,
                ),
            )
        )
    )

    assert decision.probability is None
    assert "novel_partner" in str(decision.withheld)
    assert "no frequency that means" in str(decision.withheld)


def test_a_component_with_no_local_genotype_data_is_withheld() -> None:
    decision = decide(
        _inputs(
            components=(
                _component("artemisinin", resistant_fraction=0.2, phi_wt=ART_WT, phi_res=ART_RES),
                TherapyComponent("lumefantrine", (), EvidenceBasis.VALIDATED),
            )
        )
    )

    assert decision.probability is None
    assert "lumefantrine" in str(decision.withheld)
    assert "potent anywhere" in str(decision.withheld)


def test_withholding_never_substitutes_the_chemistry_score_for_the_answer() -> None:
    decision = decide(_inputs(components=(), chemistry_score=0.99))

    assert decision.probability is None
    assert decision.chemistry_score == pytest.approx(0.99), "reported, but not as the answer"


def test_probability_and_withheld_are_mutually_exclusive() -> None:
    answered = decide(
        _inputs(
            components=(
                _component("artemisinin", resistant_fraction=0.1, phi_wt=ART_WT, phi_res=ART_RES),
            )
        )
    )
    refused = decide(_inputs(components=()))

    for decision in (answered, refused):
        assert (decision.probability is None) != (decision.withheld is None)
        assert decision.answered is (decision.probability is not None)


def test_unaccounted_parasites_are_refused_rather_than_renormalised() -> None:
    """Frequencies short of 1 mean layer 3 missed something; filling it in would be a guess."""
    decision = decide(
        _inputs(
            components=(
                TherapyComponent(
                    "artemisinin",
                    (
                        GenotypeClass("wt", 0.5, ART_WT, Provenance.MEASURED, _CLIN),
                        GenotypeClass(
                            "res", 0.2, ART_RES, Provenance.MEASURED, _CLIN, is_resistant=True
                        ),
                    ),
                    EvidenceBasis.VALIDATED,
                ),
            )
        )
    )

    assert decision.probability is None
    assert "0.700" in str(decision.withheld)
    assert "Renormalising" in str(decision.withheld)


def test_a_small_rounding_shortfall_is_tolerated() -> None:
    decision = decide(
        _inputs(
            components=(
                TherapyComponent(
                    "artemisinin",
                    (
                        GenotypeClass("wt", 0.7, ART_WT, Provenance.MEASURED, _CLIN),
                        GenotypeClass(
                            "res",
                            0.2999,
                            ART_RES,
                            Provenance.MEASURED,
                            _CLIN,
                            is_resistant=True,
                        ),
                    ),
                    EvidenceBasis.VALIDATED,
                ),
            )
        )
    )

    assert decision.answered


# --- provenance -------------------------------------------------------------------------------


def test_an_imputed_frequency_is_used_but_marked() -> None:
    decision = decide(
        _inputs(
            components=(
                _component(
                    "artemisinin",
                    resistant_fraction=0.3,
                    phi_wt=ART_WT,
                    phi_res=ART_RES,
                    provenance=Provenance.IMPUTED,
                ),
            )
        ),
        # Entitled to permissiveness: this test is about the *flag*, not the policy. An
        # imputed frequency is refused by default since the DRAP assessment, so asking
        # whether an answer carries ``rests_on_imputed`` requires an answer to exist.
        policy=DecisionPolicy(require_measured_resistance=False),
    )

    assert decision.answered
    assert decision.rests_on_imputed is True


def test_a_measured_frequency_is_not_marked_as_imputed() -> None:
    decision = decide(
        _inputs(
            components=(
                _component("artemisinin", resistant_fraction=0.3, phi_wt=ART_WT, phi_res=ART_RES),
            )
        )
    )

    assert decision.rests_on_imputed is False


def test_a_strict_policy_refuses_to_answer_from_imputed_frequencies() -> None:
    decision = decide(
        _inputs(
            components=(
                _component(
                    "artemisinin",
                    resistant_fraction=0.3,
                    phi_wt=ART_WT,
                    phi_res=ART_RES,
                    provenance=Provenance.IMPUTED,
                ),
            )
        ),
        policy=DecisionPolicy(require_measured_resistance=True),
    )

    assert decision.probability is None
    assert "artemisinin" in str(decision.withheld)


def test_the_weakest_evidence_basis_is_reported_not_the_best() -> None:
    decision = decide(
        _inputs(
            components=(
                _component(
                    "artemisinin",
                    resistant_fraction=0.1,
                    phi_wt=ART_WT,
                    phi_res=ART_RES,
                    basis=EvidenceBasis.VALIDATED,
                ),
                _component(
                    "partner",
                    resistant_fraction=0.1,
                    phi_wt=PPQ_WT,
                    phi_res=PPQ_RES,
                    basis=EvidenceBasis.CANDIDATE,
                ),
            )
        )
    )

    assert decision.weakest_basis is EvidenceBasis.CANDIDATE


# --- input validation ----------------------------------------------------------------------------


@pytest.mark.parametrize("score", [-0.01, 1.01, math.inf, math.nan])
def test_a_chemistry_score_outside_zero_to_one_is_refused(score: float) -> None:
    with pytest.raises(ValueError, match="probability"):
        _inputs(
            components=(_component("a", resistant_fraction=0.0, phi_wt=0.2, phi_res=0.3),),
            chemistry_score=score,
        )


@pytest.mark.parametrize("value", [-0.1, 1.1, math.nan])
def test_a_frequency_outside_zero_to_one_is_refused(value: float) -> None:
    with pytest.raises(ValueError, match="local_frequency"):
        GenotypeClass("wt", value, 0.3, Provenance.MEASURED, _CLIN)


@pytest.mark.parametrize("value", [-0.1, 1.1, math.nan])
def test_a_failure_probability_outside_zero_to_one_is_refused(value: float) -> None:
    with pytest.raises(ValueError, match="failure_probability"):
        GenotypeClass("wt", 0.5, value, Provenance.MEASURED, _CLIN)


def test_an_unlabelled_genotype_class_is_refused() -> None:
    with pytest.raises(ValueError, match="labelled"):
        GenotypeClass("", 0.5, 0.3, Provenance.MEASURED, _CLIN)


def test_an_unnamed_component_is_refused() -> None:
    with pytest.raises(ValueError, match="named"):
        TherapyComponent("", ())


def test_naming_a_genotype_class_twice_is_refused() -> None:
    with pytest.raises(ValueError, match="more than once"):
        TherapyComponent(
            "artemisinin",
            (
                GenotypeClass("wt", 0.5, ART_WT, Provenance.MEASURED, _CLIN),
                GenotypeClass("wt", 0.5, ART_RES, Provenance.MEASURED, _CLIN),
            ),
        )


def test_naming_a_component_twice_is_refused() -> None:
    component = _component("artemisinin", resistant_fraction=0.1, phi_wt=ART_WT, phi_res=ART_RES)
    with pytest.raises(ValueError, match="more than once"):
        _inputs(components=(component, component))


def test_the_decision_carries_the_region_and_year_it_answered_for() -> None:
    """A probability with no place or date attached is the thing this project is not."""
    decision = decide(
        _inputs(
            components=(
                _component("artemisinin", resistant_fraction=0.2, phi_wt=ART_WT, phi_res=ART_RES),
            )
        )
    )

    assert isinstance(decision, Decision)
    assert (decision.region_code, decision.year) == ("UGA", 2024)


# ---------------------------------------------------------------------------
# Where phi came from.  phi is the only input here that is not local, and until the
# EC50-to-phi conversion exists it is supplied from outside the framework entirely.
# These tests are about keeping that visible rather than about the arithmetic.
# ---------------------------------------------------------------------------


def test_a_failure_probability_cannot_be_supplied_without_saying_where_it_came_from() -> None:
    """The field has no default, so forgetting it is a TypeError and not a silent default.

    A default of ``CLINICAL`` would let an assumed number be reported as an observed one,
    and a default of ``ASSUMED`` would mislabel the published values this layer reproduces.
    Neither is safe, so there is no default.
    """
    with pytest.raises(TypeError, match="phi_source"):
        GenotypeClass("wt", 0.5, ART_WT, Provenance.MEASURED)  # type: ignore[call-arg]


def test_the_weakest_phi_source_in_a_component_is_the_one_reported() -> None:
    component = TherapyComponent(
        "artemisinin",
        (
            GenotypeClass("wt", 0.5, ART_WT, Provenance.MEASURED, PhiSource.CLINICAL),
            GenotypeClass("res", 0.5, ART_RES, Provenance.MEASURED, PhiSource.ASSUMED),
        ),
        EvidenceBasis.VALIDATED,
    )
    assert component.weakest_phi_source() is PhiSource.ASSUMED


def test_a_decision_resting_on_a_predicted_phi_says_so() -> None:
    decision = decide(
        _inputs(
            components=(
                _component(
                    "artemisinin",
                    resistant_fraction=0.2,
                    phi_wt=ART_WT,
                    phi_res=ART_RES,
                    phi_source=PhiSource.PREDICTED,
                ),
            )
        ),
        # Entitled to permissiveness for the same reason as the imputed-frequency test
        # above: a predicted phi is refused by default, and this asserts that an answer
        # resting on one is *marked*, which needs an answer.
        policy=DecisionPolicy(require_clinical_phi=False),
    )
    assert decision.answered
    assert decision.rests_on_predicted_phi
    assert decision.weakest_phi_source is PhiSource.PREDICTED


def test_a_decision_on_clinical_values_is_not_flagged_as_predicted() -> None:
    decision = decide(_inputs(components=(_ART,)))
    assert decision.answered
    assert not decision.rests_on_predicted_phi
    assert decision.weakest_phi_source is PhiSource.CLINICAL


def test_a_strict_policy_refuses_a_phi_that_was_not_observed() -> None:
    inputs = _inputs(
        components=(
            _component(
                "artemisinin",
                resistant_fraction=0.2,
                phi_wt=ART_WT,
                phi_res=ART_RES,
                phi_source=PhiSource.ASSUMED,
            ),
        )
    )
    decision = decide(inputs, policy=DecisionPolicy(require_clinical_phi=True))
    assert not decision.answered
    assert decision.probability is None
    assert decision.withheld is not None
    assert "artemisinin (assumed)" in decision.withheld
    assert "measured treatment-failure rate" in decision.withheld


def test_both_strict_policies_are_on_by_default_so_that_not_choosing_refuses() -> None:
    """The DRAP regulatory assessment's condition 3, asserted on the defaults themselves.

    Both flags were off, so the configuration that answers was what a caller got for not
    choosing and the configuration that refuses had to be asked for. For a layer whose
    output is a treatment-failure probability that is the wrong way round. An imputed
    frequency and a non-clinical ``phi`` are now each refused unless the caller says in
    their own code that they accept it.

    What this costs is visible two tests up and in the imputed-frequency test: exactly two
    tests in this module now pass a permissive policy by name, both of them asserting that
    a *flag* is set rather than that an answer may be given. Nothing that reproduces a
    published figure needed loosening, because those reproductions supply clinical ``phi``
    over measured frequencies already.
    """
    assert DecisionPolicy().require_clinical_phi is True
    assert DecisionPolicy().require_measured_resistance is True

    predicted = _component(
        "artemisinin",
        resistant_fraction=0.2,
        phi_wt=ART_WT,
        phi_res=ART_RES,
        phi_source=PhiSource.PREDICTED,
    )
    imputed = _component(
        "artemisinin",
        resistant_fraction=0.2,
        phi_wt=ART_WT,
        phi_res=ART_RES,
        provenance=Provenance.IMPUTED,
    )
    for component in (predicted, imputed):
        assert not decide(_inputs(components=(component,))).answered
    # A clinical phi over measured frequencies still answers under the default: the
    # reversal refuses unobserved inputs, not every input.
    assert decide(_inputs(components=(_ART,))).answered


def test_a_withheld_decision_still_reports_where_its_phi_would_have_come_from() -> None:
    decision = decide(
        _inputs(components=(TherapyComponent("artemisinin", (), EvidenceBasis.VALIDATED),))
    )
    assert not decision.answered
    assert decision.weakest_phi_source is PhiSource.ASSUMED
    assert not decision.rests_on_predicted_phi


def test_no_predicted_phi_is_produced_because_the_conversion_is_ill_posed() -> None:
    """Pins a finding, not a pending state: layer 1 does not reach this layer.

    ``docs/EC50_CALIBRATION.md`` establishes that potency cannot be converted into ``phi``
    at all.  The published model's ``EC50`` is dimensionless -- every drug is dosed at
    ``C_0 = 1.0`` -- so a laboratory IC50 has no scale to enter on; normalising by each
    drug's own ``C_max`` leaves a 164-fold spread of discrepancy across drugs whose fitted
    values span 1.67-fold, and those values return ``phi`` of 0.001 to 0.004 for drugs that
    fail most of the time in the field.  Layer 1 is in any case a binary classifier, so
    there is no predicted ``EC50`` for a conversion to consume.

    So this is not a test waiting to be made obsolete.  If it fails, something in ``src``
    has begun producing a predicted ``phi``, and whatever that is needs the evidence in
    that document answered before it is believed.
    """
    source_root = pathlib.Path(dse.__file__).parent
    producers = sorted(
        path.relative_to(source_root).as_posix()
        for path in source_root.rglob("*.py")
        if "PhiSource.PREDICTED" in path.read_text(encoding="utf-8") and path.name != "combine.py"
    )
    assert producers == [], f"a predicted phi is now produced by {producers}"


# --- a result may not wear a therapy's name when only part of the therapy was modelled ---


def test_a_therapy_name_cannot_be_attached_to_an_incomplete_component_set() -> None:
    """The defect that produced a 31-point error presented as an AL prediction.

    Lumefantrine's markers are graded ``yet_to_be_validated``, so ``assemble_component``
    refuses that half and only artemether is modelled.  The regulatory assessment received
    the artemether-only figure under the name "Artemether-lumefantrine".  A scope that
    declares both components and models one must therefore have **no therapy name at all**:
    the name is not withheld by convention, it does not exist.
    """
    scope = TherapyScope(
        therapy="Artemether-lumefantrine",
        declared=("artemether", "lumefantrine"),
        modelled=("artemether",),
        refused=(
            ComponentRefusal(
                name="lumefantrine",
                reason="its markers are graded ['yet_to_be_validated']",
            ),
        ),
    )
    assert scope.complete is False
    assert scope.therapy_name is None
    assert "Artemether-lumefantrine" not in scope.label
    assert "artemether component only" in scope.label
    assert "lumefantrine refused" in scope.label
    assert "yet_to_be_validated" in scope.label


def test_a_scope_whose_refusals_do_not_account_for_the_therapy_is_refused() -> None:
    """``modelled`` and ``refused`` must partition ``declared``, with nothing unexplained.

    Without this a caller could declare both components, model one, refuse none, and
    present a complete therapy name over a partial result -- the same error by another
    route.
    """
    with pytest.raises(ValueError, match="does not account for"):
        TherapyScope(
            therapy="Artemether-lumefantrine",
            declared=("artemether", "lumefantrine"),
            modelled=("artemether",),
            refused=(),
        )


def test_a_decision_carries_the_scope_so_a_caller_cannot_drop_the_labelling() -> None:
    """The label is on the result, not on a rendering step a caller may skip."""
    scope = TherapyScope(
        therapy="Artemisinin-lumefantrine",
        declared=("artemisinin", "lumefantrine"),
        modelled=("lumefantrine",),
        refused=(ComponentRefusal(name="artemisinin", reason="no usable marker"),),
    )
    # ``_ART`` is the artemisinin component, which is the half this scope says was refused.
    with pytest.raises(ValueError, match="may not describe a different set of components"):
        _inputs(components=(_ART,), therapy=scope)


def test_a_whole_therapy_keeps_its_name() -> None:
    """The restriction bites only on partial results; a complete one reads normally."""
    scope = TherapyScope.whole("Sulfadoxine-pyrimethamine", ("sulfadoxine", "pyrimethamine"))
    assert scope.complete is True
    assert scope.therapy_name == "Sulfadoxine-pyrimethamine"
    assert scope.label == "Sulfadoxine-pyrimethamine"


# --------------------------------------------------------------------------------------
# The unmeasured component: what a partial therapy's answer may claim
# --------------------------------------------------------------------------------------


def _al_scope() -> TherapyScope:
    """Artemether-lumefantrine with the lumefantrine half refused, as it really is."""
    return TherapyScope(
        therapy="Artemether-lumefantrine",
        declared=("artemisinin", "lumefantrine"),
        modelled=("artemisinin",),
        refused=(
            ComponentRefusal(
                name="lumefantrine",
                reason="its markers are graded ['potential_marker', 'yet_to_be_validated']",
            ),
        ),
    )


def test_an_unmodelled_component_turns_the_answer_from_a_point_into_a_bound() -> None:
    """A partial therapy may not report a point probability as if it were the answer.

    WHO's 2026 compendium grades lumefantrine's only marker ``Potential marker (Lab.)`` --
    one evidence domain, laboratory alone -- so the half cannot be modelled and the
    arithmetic runs on artemether.  What comes back must say what that costs.
    """
    decision = decide(_inputs(components=(_ART,), therapy=_al_scope()))

    assert decision.answered is True
    assert decision.bound is not None
    assert decision.bound.unmodelled == ("lumefantrine",)
    # The point answer is the bound's LOWER end, not its middle and not its upper end.
    assert decision.bound.lower == pytest.approx(decision.probability)
    assert decision.bound.upper == pytest.approx(1.0)
    assert decision.bound.lower <= decision.probability <= decision.bound.upper


def test_the_bound_holds_for_every_value_the_unmodelled_component_could_take() -> None:
    """The bound is a bound, checked against the arithmetic rather than asserted.

    ``F = prod(q_c)``, so the true answer for the whole therapy is
    ``1 - q_artemisinin * q_lumefantrine`` for the ``q_lumefantrine`` nobody can measure.
    Sweeping that unknown across the whole of ``[0, 1]`` -- which is its entire range, so
    this is exhaustive rather than a sample -- every resulting answer must fall inside the
    bound the partial result reported.  If any did not, the partial result would be
    claiming more than the evidence allows.
    """
    partial = decide(_inputs(components=(_ART,), therapy=_al_scope()))
    assert partial.bound is not None

    for q_unmodelled in np.linspace(0.0, 1.0, 101):
        # phi identical in both classes makes this component's ``q_c`` exactly the sweep
        # value, whatever the genotype mixture is.
        unmodelled = _component(
            "lumefantrine",
            resistant_fraction=0.37,
            phi_wt=float(q_unmodelled),
            phi_res=float(q_unmodelled),
        )
        whole = decide(_inputs(components=(_ART, unmodelled)))
        assert whole.probability is not None
        # Compared against the bound's own numbers rather than through ``contains``: a
        # ``contains`` that answered True to everything would make this sweep vacuous, and
        # a mutation run proved it does.
        assert partial.bound.lower <= whole.probability <= partial.bound.upper, (
            f"q_lumefantrine={q_unmodelled} puts P(works)={whole.probability} outside the "
            f"bound [{partial.bound.lower}, {partial.bound.upper}] the partial result "
            "reported, so that bound is not a bound"
        )

    # Both ends are attained, so the bound is tight and not merely true.
    worst = decide(
        _inputs(
            components=(
                _ART,
                _component("lumefantrine", resistant_fraction=0.37, phi_wt=1.0, phi_res=1.0),
            )
        )
    )
    best = decide(
        _inputs(
            components=(
                _ART,
                _component("lumefantrine", resistant_fraction=0.37, phi_wt=0.0, phi_res=0.0),
            )
        )
    )
    assert worst.probability == pytest.approx(partial.bound.lower)
    assert best.probability == pytest.approx(partial.bound.upper)


def test_the_reported_probability_never_exceeds_what_the_modelled_components_permit() -> None:
    """The invariant stated as the regulator would read it, over several mixtures."""
    for resistant_fraction in (0.0, 0.05, 0.4, 0.8, 1.0):
        component = _component(
            "artemisinin",
            resistant_fraction=resistant_fraction,
            phi_wt=ART_WT,
            phi_res=ART_RES,
        )
        decision = decide(_inputs(components=(component,), therapy=_al_scope()))
        assert decision.bound is not None
        assert decision.probability is not None
        modelled_failure = component.expected_failure()
        # What the modelled components alone permit: F can only shrink from here.
        assert decision.bound.lower == pytest.approx(1.0 - modelled_failure)
        assert decision.bound.lower <= decision.probability <= decision.bound.upper


def test_a_partial_result_still_cannot_wear_the_whole_therapys_name() -> None:
    """PR #11's guard must survive the bound: an interval is not a licence to use the name."""
    decision = decide(_inputs(components=(_ART,), therapy=_al_scope()))

    assert decision.therapy_name is None
    assert decision.bound is not None
    assert "Artemether-lumefantrine" not in decision.label
    assert "lumefantrine refused" in decision.label


def test_a_whole_therapy_gets_a_point_answer_and_no_bound() -> None:
    """The bound exists only where something was not modelled."""
    partner = _component("piperaquine", resistant_fraction=0.1, phi_wt=PPQ_WT, phi_res=PPQ_RES)
    decision = decide(_inputs(components=(_ART, partner)))

    assert decision.therapy_name is not None
    assert decision.bound is None


def test_a_withheld_decision_states_no_bound() -> None:
    """Withholding declines to state a probability, so it may not state an interval either."""
    assumed = _component(
        "artemisinin",
        resistant_fraction=0.2,
        phi_wt=ART_WT,
        phi_res=ART_RES,
        phi_source=PhiSource.ASSUMED,
    )
    decision = decide(_inputs(components=(assumed,), therapy=_al_scope()))

    assert decision.answered is False
    assert decision.withheld is not None
    assert decision.bound is None


def test_the_legacy_curve_gets_no_bound_because_its_figure_is_not_a_product() -> None:
    """A bound follows from ``F = prod(q_c)``, and the legacy curve does not compute that.

    The legacy form averages resistant-class frequencies and ignores ``phi`` entirely, so
    its per-component figure is not a failure probability and no bound follows from it.
    Emitting one anyway would be arithmetic borrowed from a model that was not run -- a
    number carrying the authority of a derivation that does not apply to it.

    A mutation run removed this guard and every other test still passed, which is why this
    one exists.
    """
    policy = DecisionPolicy(response_curve=ResponseCurve.LINEAR_SURVIVAL)
    decision = decide(_inputs(components=(_ART,), therapy=_al_scope()), policy=policy)

    assert decision.answered is True
    assert decision.bound is None

    # The same inputs under the genotype mixture do get one, so the difference is the curve
    # and not something else about this call.
    mixture = decide(_inputs(components=(_ART,), therapy=_al_scope()))
    assert mixture.bound is not None


def test_contains_rejects_what_lies_outside_the_bound() -> None:
    """``contains`` is tested on both sides of both ends, not only on values inside it.

    A first mutation run set this method to ``return True`` and all 176 tests still passed,
    because every caller of it was asserting a value that was genuinely inside.  A helper
    only ever asked about true cases is a helper no test constrains.
    """
    from dse.decision import ProbabilityBound

    bound = ProbabilityBound(lower=0.25, upper=0.75, unmodelled=("lumefantrine",))

    assert bound.contains(0.25) is True
    assert bound.contains(0.5) is True
    assert bound.contains(0.75) is True
    assert bound.contains(0.2499) is False
    assert bound.contains(0.7501) is False
    assert bound.contains(0.0) is False
    assert bound.contains(1.0) is False
    assert bound.width == pytest.approx(0.5)


def test_an_inverted_or_unattributed_bound_is_refused() -> None:
    """The type cannot be built into a shape that would misreport."""
    from dse.decision import ProbabilityBound

    with pytest.raises(ValueError, match="inverted"):
        ProbabilityBound(lower=0.8, upper=0.2, unmodelled=("lumefantrine",))
    with pytest.raises(ValueError, match="must name at least one"):
        ProbabilityBound(lower=0.2, upper=0.8, unmodelled=())
    with pytest.raises(ValueError, match="probability in"):
        ProbabilityBound(lower=-0.1, upper=0.8, unmodelled=("lumefantrine",))
