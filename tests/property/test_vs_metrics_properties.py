"""Properties of binary virtual-screening metrics across varied base rates and ties."""

from __future__ import annotations

import math

import numpy as np
import pytest
from hypothesis import given
from hypothesis import strategies as st

from dse.eval import (
    average_precision,
    balanced_accuracy_at,
    bedroc,
    calibration_report,
    enrichment_factor,
    matthews_corrcoef_at,
    rie,
    roc_auc,
)

pytestmark = pytest.mark.property

_RANKINGS = st.lists(st.tuples(st.integers(0, 1), st.integers(-20, 20)), max_size=40)
_FRACTIONS = st.floats(min_value=0.001, max_value=1)
_ALPHAS = st.floats(min_value=0.01, max_value=80)


@given(_RANKINGS, _FRACTIONS, _ALPHAS)
def test_metrics_respect_their_bounds(rows, fraction, alpha) -> None:
    """Normalization must hold as prevalence, tie groups and early weighting vary."""
    labels, scores = zip(*rows, (0, -1), (1, 1), strict=True)
    baseline = np.mean(labels)
    assert 0 <= roc_auc(labels, scores) <= 1
    assert 0 <= average_precision(labels, scores) <= 1
    assert 0 <= bedroc(labels, scores, alpha=alpha) <= 1
    assert 0 <= enrichment_factor(labels, scores, fraction=fraction) <= 1 / baseline + 1e-12
    assert 0 <= rie(labels, scores, alpha=alpha) <= 1 / baseline + 1e-12
    assert -1 <= matthews_corrcoef_at(labels, scores, threshold=0) <= 1
    assert 0 <= balanced_accuracy_at(labels, scores, threshold=0) <= 1
    report = calibration_report(labels, (np.asarray(scores) + 20) / 40)
    assert 0 <= report["brier_score"] <= 1
    assert 0 <= report["ece"] <= 1


@given(_RANKINGS, _FRACTIONS, _ALPHAS)
def test_early_recognition_depends_only_on_rank(rows, fraction, alpha) -> None:
    """Rescaling scores while preserving order and ties cannot affect early recognition."""
    labels, scores = zip(*rows, (0, -1), (1, 1), strict=True)
    transformed = [math.exp(score / 4) for score in scores]
    assert enrichment_factor(labels, scores, fraction=fraction) == pytest.approx(
        enrichment_factor(labels, transformed, fraction=fraction)
    )
    assert bedroc(labels, scores, alpha=alpha) == pytest.approx(
        bedroc(labels, transformed, alpha=alpha)
    )


@given(
    st.lists(st.integers(0, 1), max_size=40),
    st.lists(st.integers(0, 1), max_size=40),
    st.floats(min_value=0.5, max_value=5),
)
def test_bedroc_rewards_moving_an_active_earlier(prefix, suffix, alpha) -> None:
    """Swapping an active with the immediately preceding inactive must improve BEDROC."""
    labels = [*prefix, 0, 1, *suffix]
    scores = np.arange(len(labels), 0, -1)
    before = bedroc(labels, scores, alpha=alpha)
    labels[len(prefix) : len(prefix) + 2] = [1, 0]
    assert bedroc(labels, scores, alpha=alpha) > before
