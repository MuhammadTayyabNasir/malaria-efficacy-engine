"""Tests for censored-potency interpretation.

The direction of the inequality is the highest-stakes single line in the project: a
sign error here relabels every inactive compound as active, the dataset stays as
broken as it was before the fix, and nothing downstream complains.  So the direction
is pinned from several independent angles -- worked numeric examples, exhaustive
relation sweeps, boundary analysis on the threshold, and a property test that asserts
an upper bound can *never* produce an active label however the inputs are chosen.
"""

from __future__ import annotations

import math

import pandas as pd
import pytest
from hypothesis import assume, given
from hypothesis import strategies as st

from dse.ingest.censoring import (
    LOWER_BOUND_RELATIONS,
    UNIT_TO_MOLAR,
    UPPER_BOUND_RELATIONS,
    CensoredOutcome,
    bound_to_pchembl,
    classify_censored,
    derive_censored_labels,
    summarise_outcomes,
)

THRESHOLD = 6.0


# --------------------------------------------------------------------------------------
# Unit conversion
# --------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("value", "units", "expected"),
    [
        (1.0, "M", 0.0),
        (1.0, "mM", 3.0),
        (1.0, "uM", 6.0),
        (1.0, "nM", 9.0),
        (1.0, "pM", 12.0),
        (10_000.0, "nM", 5.0),  # 10 uM, the classic screening cutoff
        (10.0, "uM", 5.0),  # same concentration, different units
        (100.0, "nM", 7.0),
    ],
)
def test_bound_to_pchembl_matches_the_definition(value: float, units: str, expected: float) -> None:
    result = bound_to_pchembl(value, units)
    assert result is not None
    assert result == pytest.approx(expected, abs=1e-12)


def test_micro_sign_and_greek_mu_agree() -> None:
    """ChEMBL emits both U+00B5 and U+03BC for micromolar; they must not diverge."""
    assert bound_to_pchembl(10.0, "µM") == bound_to_pchembl(10.0, "μM")
    assert bound_to_pchembl(10.0, "µM") == bound_to_pchembl(10.0, "uM")


@pytest.mark.parametrize("units", ["ug.mL-1", "%", "mg/kg", "", "nmol", None])
def test_non_molar_units_are_refused_not_guessed(units: str | None) -> None:
    """Converting mass concentration needs a molecular weight; assuming one invents data."""
    assert bound_to_pchembl(10.0, units) is None


@pytest.mark.parametrize("value", [0.0, -1.0, float("nan"), float("inf"), None])
def test_unloggable_values_return_none(value: float | None) -> None:
    """A zero concentration is a data error, not a very small concentration."""
    assert bound_to_pchembl(value, "nM") is None


@pytest.mark.boundary
@given(
    exponent=st.floats(min_value=-9.0, max_value=3.0, allow_nan=False),
    unit=st.sampled_from(sorted(UNIT_TO_MOLAR)),
)
def test_conversion_is_invertible(exponent: float, unit: str) -> None:
    """pChEMBL and concentration are the same information in two coordinates."""
    value = 10.0**exponent
    pchembl = bound_to_pchembl(value, unit)
    assert pchembl is not None
    recovered = 10.0 ** (-pchembl) / UNIT_TO_MOLAR[unit]
    assert recovered == pytest.approx(value, rel=1e-9)


@pytest.mark.property
@given(value=st.floats(min_value=1e-6, max_value=1e6, allow_nan=False, allow_infinity=False))
def test_unit_rescaling_is_metamorphic(value: float) -> None:
    """1000x the number in nM is the same concentration as the number in uM."""
    assert bound_to_pchembl(value * 1000.0, "nM") == pytest.approx(
        bound_to_pchembl(value, "uM"), abs=1e-9
    )


# --------------------------------------------------------------------------------------
# Direction: the part that must not be backwards
# --------------------------------------------------------------------------------------


def test_weak_upper_bound_proves_inactivity() -> None:
    """ "IC50 > 10 uM" is a compound that did not work. pChEMBL < 5.0 < 6.0."""
    result = classify_censored(">", 10_000.0, "nM", threshold=THRESHOLD)
    assert result.outcome is CensoredOutcome.INACTIVE
    assert result.label == 0
    assert result.is_upper_bound is True
    assert result.pchembl_bound == pytest.approx(5.0)


def test_strong_lower_bound_proves_activity() -> None:
    """ "IC50 < 10 nM" is a potent compound. pChEMBL > 8.0 > 6.0."""
    result = classify_censored("<", 10.0, "nM", threshold=THRESHOLD)
    assert result.outcome is CensoredOutcome.ACTIVE
    assert result.label == 1
    assert result.is_upper_bound is False
    assert result.pchembl_bound == pytest.approx(8.0)


def test_upper_bound_above_the_threshold_is_indeterminate() -> None:
    """ "IC50 > 1 nM" allows pChEMBL anywhere in [0, 9); it straddles the cut."""
    result = classify_censored(">", 1.0, "nM", threshold=THRESHOLD)
    assert result.outcome is CensoredOutcome.INDETERMINATE
    assert result.label is None


def test_lower_bound_below_the_threshold_is_indeterminate() -> None:
    """ "IC50 < 1 mM" allows pChEMBL anywhere above 3; it straddles the cut."""
    result = classify_censored("<", 1.0, "mM", threshold=THRESHOLD)
    assert result.outcome is CensoredOutcome.INDETERMINATE
    assert result.label is None


@pytest.mark.parametrize("relation", sorted(UPPER_BOUND_RELATIONS))
def test_no_upper_bound_relation_ever_yields_active(relation: str) -> None:
    """Exhaustive over the relation vocabulary, swept across nine orders of magnitude."""
    for exponent in range(-1, 8):
        result = classify_censored(relation, 10.0**exponent, "nM", threshold=THRESHOLD)
        assert result.label != 1, f"{relation} {10.0**exponent} nM produced an active label"


@pytest.mark.parametrize("relation", sorted(LOWER_BOUND_RELATIONS))
def test_no_lower_bound_relation_ever_yields_inactive(relation: str) -> None:
    for exponent in range(-1, 8):
        result = classify_censored(relation, 10.0**exponent, "nM", threshold=THRESHOLD)
        assert result.label != 0, f"{relation} {10.0**exponent} nM produced an inactive label"


@pytest.mark.property
@given(
    relation=st.sampled_from(sorted(UPPER_BOUND_RELATIONS)),
    value=st.floats(min_value=1e-9, max_value=1e9, allow_nan=False, allow_infinity=False),
    unit=st.sampled_from(sorted(UNIT_TO_MOLAR)),
    threshold=st.floats(min_value=0.0, max_value=14.0, allow_nan=False),
)
def test_upper_bounds_never_prove_activity(
    relation: str, value: float, unit: str, threshold: float
) -> None:
    """The load-bearing invariant: weakness is never evidence of potency."""
    result = classify_censored(relation, value, unit, threshold=threshold)
    assert result.label in (0, None)
    assert result.outcome is not CensoredOutcome.ACTIVE


@pytest.mark.property
@given(
    relation=st.sampled_from(sorted(LOWER_BOUND_RELATIONS)),
    value=st.floats(min_value=1e-9, max_value=1e9, allow_nan=False, allow_infinity=False),
    unit=st.sampled_from(sorted(UNIT_TO_MOLAR)),
    threshold=st.floats(min_value=0.0, max_value=14.0, allow_nan=False),
)
def test_lower_bounds_never_prove_inactivity(
    relation: str, value: float, unit: str, threshold: float
) -> None:
    result = classify_censored(relation, value, unit, threshold=threshold)
    assert result.label in (1, None)
    assert result.outcome is not CensoredOutcome.INACTIVE


@pytest.mark.property
@given(
    relation=st.sampled_from(sorted(UPPER_BOUND_RELATIONS | LOWER_BOUND_RELATIONS)),
    value=st.floats(min_value=1e-9, max_value=1e9, allow_nan=False, allow_infinity=False),
    unit=st.sampled_from(sorted(UNIT_TO_MOLAR)),
    threshold=st.floats(min_value=0.0, max_value=14.0, allow_nan=False),
)
def test_a_label_is_consistent_with_its_own_bound(
    relation: str, value: float, unit: str, threshold: float
) -> None:
    """Whenever a label is produced, the bound it came from must actually imply it.

    This re-derives the implication independently of the branch under test: if the
    whole admissible interval for pChEMBL falls on one side of the threshold, the
    label must match that side.
    """
    result = classify_censored(relation, value, unit, threshold=threshold)
    if result.label is None:
        return
    bound = result.pchembl_bound
    assert bound is not None
    if result.is_upper_bound:
        # Admissible region is [PCHEMBL_MIN, bound]; every point must be inactive.
        assert bound <= threshold
        assert result.label == 0
    else:
        assert bound >= threshold
        assert result.label == 1


# --------------------------------------------------------------------------------------
# Boundary analysis on the threshold itself
# --------------------------------------------------------------------------------------


@pytest.mark.boundary
def test_strictness_decides_the_exact_boundary_case() -> None:
    """At pbound == threshold the two relations genuinely differ, and must.

    ``IC50 > 1 uM`` means pChEMBL strictly below 6.0, which is inactive at a 6.0 cut.
    ``IC50 >= 1 uM`` allows pChEMBL to *equal* 6.0, which the labelling rule
    (``>= threshold`` is active) calls active -- so it cannot be claimed inactive.
    """
    strict = classify_censored(">", 1.0, "uM", threshold=6.0)
    assert strict.pchembl_bound == pytest.approx(6.0)
    assert strict.outcome is CensoredOutcome.INACTIVE

    non_strict = classify_censored(">=", 1.0, "uM", threshold=6.0)
    assert non_strict.pchembl_bound == pytest.approx(6.0)
    assert non_strict.outcome is CensoredOutcome.INDETERMINATE


@pytest.mark.boundary
def test_lower_bound_at_the_boundary_is_active_either_way() -> None:
    """``<`` gives pChEMBL > 6 and ``<=`` gives pChEMBL >= 6; both are active at 6.0."""
    for relation in ("<", "<="):
        result = classify_censored(relation, 1.0, "uM", threshold=6.0)
        assert result.outcome is CensoredOutcome.ACTIVE, relation


@pytest.mark.boundary
@pytest.mark.parametrize(
    ("value", "units", "expected"),
    [
        (1.0, "M", CensoredOutcome.INACTIVE),  # pChEMBL 0.0, the minimum
        (10.0, "M", CensoredOutcome.BOUND_OUT_OF_RANGE),  # pChEMBL -1.0, below the window
        (0.01, "pM", CensoredOutcome.INDETERMINATE),  # pChEMBL 14.0, the maximum
        (0.001, "pM", CensoredOutcome.BOUND_OUT_OF_RANGE),  # pChEMBL 15.0, above it
    ],
)
def test_bounds_outside_the_physical_window_are_rejected(
    value: float, units: str, expected: CensoredOutcome
) -> None:
    assert classify_censored(">", value, units, threshold=THRESHOLD).outcome is expected


# --------------------------------------------------------------------------------------
# Non-censored and malformed input
# --------------------------------------------------------------------------------------


@pytest.mark.parametrize("relation", ["=", "", None, "  ", "unknown"])
def test_uncensored_relations_are_passed_through(relation: str | None) -> None:
    result = classify_censored(relation, 100.0, "nM", threshold=THRESHOLD)
    assert result.outcome is CensoredOutcome.NOT_CENSORED
    assert result.label is None


def test_approximate_is_not_treated_as_a_bound() -> None:
    """``~`` is an imprecise point estimate, so it yields no interval at all."""
    result = classify_censored("~", 100.0, "nM", threshold=THRESHOLD)
    assert result.outcome is CensoredOutcome.APPROXIMATE
    assert result.label is None
    assert result.pchembl_bound is None


def test_unconvertible_units_are_distinguished_from_malformed_numbers() -> None:
    """The two failures have different causes and need different fixes."""
    assert (
        classify_censored(">", 10.0, "ug.mL-1", threshold=THRESHOLD).outcome
        is CensoredOutcome.UNCONVERTIBLE_UNITS
    )
    assert (
        classify_censored(">", 0.0, "nM", threshold=THRESHOLD).outcome is CensoredOutcome.MALFORMED
    )


def test_whitespace_around_the_relation_is_tolerated() -> None:
    assert classify_censored(" > ", 10_000.0, "nM", threshold=THRESHOLD).label == 0


# --------------------------------------------------------------------------------------
# Frame-level API
# --------------------------------------------------------------------------------------


def _frame(rows: list[tuple[str | None, float | None, str | None]]) -> pd.DataFrame:
    return pd.DataFrame(rows, columns=["standard_relation", "standard_value", "standard_units"])


def test_derive_labels_preserves_the_index_for_joining_back() -> None:
    frame = _frame([(">", 10_000.0, "nM"), ("=", 50.0, "nM"), ("<", 1.0, "nM")])
    frame.index = pd.Index([7, 8, 9])
    verdicts = derive_censored_labels(frame, threshold=THRESHOLD)
    assert list(verdicts.index) == [7, 8, 9]
    assert verdicts.loc[7, "censored_label"] == 0
    assert verdicts.loc[8, "censored_outcome"] == str(CensoredOutcome.NOT_CENSORED)
    assert verdicts.loc[9, "censored_label"] == 1


def test_derive_labels_on_an_empty_frame_returns_the_contract() -> None:
    verdicts = derive_censored_labels(_frame([]), threshold=THRESHOLD)
    assert verdicts.empty
    assert set(verdicts.columns) == {
        "censored_outcome",
        "pchembl_bound",
        "censored_label",
        "is_upper_bound",
    }


def test_summarise_includes_every_outcome_even_at_zero() -> None:
    """A missing key would be indistinguishable from a stage that never ran."""
    verdicts = derive_censored_labels(_frame([(">", 10_000.0, "nM")]), threshold=THRESHOLD)
    summary = summarise_outcomes(verdicts)
    assert set(summary) == {str(outcome) for outcome in CensoredOutcome}
    assert summary[str(CensoredOutcome.INACTIVE)] == 1
    assert summary[str(CensoredOutcome.ACTIVE)] == 0
    assert sum(summary.values()) == 1


def test_summary_total_accounts_for_every_row() -> None:
    frame = _frame(
        [
            (">", 10_000.0, "nM"),
            (">", 1.0, "nM"),
            ("<", 1.0, "nM"),
            ("=", 50.0, "nM"),
            ("~", 50.0, "nM"),
            (">", 10.0, "ug.mL-1"),
            (">", 0.0, "nM"),
        ]
    )
    summary = summarise_outcomes(derive_censored_labels(frame, threshold=THRESHOLD))
    assert sum(summary.values()) == len(frame)


@pytest.mark.property
@given(
    threshold=st.floats(min_value=4.0, max_value=9.0, allow_nan=False),
    exponent=st.integers(min_value=-2, max_value=7),
)
def test_raising_the_threshold_only_adds_inactives(threshold: float, exponent: int) -> None:
    """Monotonicity: a stricter definition of "active" can never create an active.

    An upper bound that was indeterminate at a low threshold may become decisive as
    the threshold rises, but never the other way round.
    """
    assume(threshold + 1.0 <= 14.0)
    low = classify_censored(">", 10.0**exponent, "nM", threshold=threshold)
    high = classify_censored(">", 10.0**exponent, "nM", threshold=threshold + 1.0)
    if low.outcome is CensoredOutcome.INACTIVE:
        assert high.outcome is CensoredOutcome.INACTIVE


def test_worked_example_from_the_findings_document() -> None:
    """The concrete case named in docs/FINDINGS_PHASE1.md as the bias to fix.

    A screen reporting "IC50 > 10 uM, inactive" must land as a labelled inactive, not
    be deleted.  This is the whole point of the module.
    """
    result = classify_censored(">", 10.0, "uM", threshold=6.0)
    assert result.label == 0
    assert math.isclose(result.pchembl_bound or 0.0, 5.0)
