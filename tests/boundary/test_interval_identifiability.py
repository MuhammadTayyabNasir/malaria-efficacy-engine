"""A cluster bootstrap over too few clusters has no interval to report.

The case that forced this rule: the screen regime's entire assay footprint is four
assays, and once they are grouped by connected component they become **one**. Every
bootstrap draw is then the identical row set, so both percentile bounds equal the point
estimate and the interval has zero width. Printed as "[0.83, 0.83]" that reads as an
extraordinarily precise result when it is the absence of one.

The floor is derived, not chosen: a cluster bootstrap over *k* clusters draws multisets
of size *k* from *k*, of which there are ``C(2k-1, k)``; the finest tail probability such
a distribution can express is the reciprocal of that, so an ``alpha/2`` quantile needs
``C(2k-1, k) >= 2/alpha``. At alpha = 0.05 that is 40 resamples, and the counts run
1, 3, 10, 35, 126 — so five clusters, and four is not a near miss.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from dse.eval.metrics import bootstrap_ci, minimum_clusters, roc_auc

pytestmark = pytest.mark.boundary


@pytest.mark.parametrize(
    ("alpha", "expected"),
    [(0.5, 3), (0.2, 3), (0.05, 5), (0.01, 6)],
)
def test_the_floor_is_the_smallest_k_whose_resamples_can_express_the_tail(
    alpha: float, expected: int
) -> None:
    assert minimum_clusters(alpha) == expected
    assert math.comb(2 * expected - 1, expected) >= 2 / alpha
    if expected > 1:
        assert math.comb(2 * (expected - 1) - 1, expected - 1) < 2 / alpha


@pytest.mark.parametrize("alpha", [0.0, 1.0, -0.1, 2.0, float("nan"), float("inf"), float("-inf")])
def test_the_floor_rejects_an_impossible_alpha(alpha: float) -> None:
    """Both infinities are here because the guard is a bare chained comparison.

    ``not 0.0 < alpha < 1.0`` rejects NaN and both infinities on its own, which is why the
    ``math.isfinite`` call that used to sit beside it was redundant. Without these cases
    that equivalence would rest on reading the code rather than on running it.
    """
    with pytest.raises(ValueError, match="alpha"):
        minimum_clusters(alpha)


def _clustered(n_clusters: int, per_cluster: int = 8):
    groups = np.repeat(np.arange(n_clusters), per_cluster)
    scores = np.arange(groups.size, dtype=float)
    labels = (scores % 2).astype(int)
    return labels, scores, groups


def test_one_cluster_reports_the_point_estimate_and_no_interval() -> None:
    """The degenerate case itself: every draw is the same rows, so width would be zero."""
    labels, scores, groups = _clustered(1, per_cluster=40)
    result = bootstrap_ci(labels, scores, roc_auc, groups=groups, n=200, seed=42)

    assert result["estimate"] is not None
    assert result["lower"] is None and result["upper"] is None
    assert result["n_clusters"] == 1
    assert result["interval_suppressed"] is not None
    assert "1 distinct resamples" in result["interval_suppressed"]


def test_without_the_rule_one_cluster_would_print_a_zero_width_interval() -> None:
    """Shows what is being prevented, by opting out of the floor explicitly."""
    labels, scores, groups = _clustered(1, per_cluster=40)
    unguarded = bootstrap_ci(labels, scores, roc_auc, groups=groups, n=200, seed=42, min_clusters=1)
    assert unguarded["lower"] == unguarded["upper"] == unguarded["estimate"]
    assert unguarded["interval_suppressed"] is None


@pytest.mark.parametrize("n_clusters", [2, 3, 4])
def test_below_the_floor_no_interval_is_reported(n_clusters: int) -> None:
    """Four clusters included: 35 distinct resamples cannot place a 2.5% tail."""
    labels, scores, groups = _clustered(n_clusters)
    result = bootstrap_ci(labels, scores, roc_auc, groups=groups, n=200, seed=42)
    assert result["lower"] is None and result["upper"] is None
    assert result["n_clusters"] == n_clusters
    assert "cannot identify" in (result["interval_suppressed"] or "")


@pytest.mark.parametrize("n_clusters", [5, 6, 12])
def test_at_or_above_the_floor_the_interval_is_reported(n_clusters: int) -> None:
    labels, scores, groups = _clustered(n_clusters)
    result = bootstrap_ci(labels, scores, roc_auc, groups=groups, n=200, seed=42)
    assert result["interval_suppressed"] is None
    assert result["lower"] is not None and result["upper"] is not None
    # Ordered and of non-zero width. Deliberately NOT asserted to straddle the point
    # estimate: a percentile interval need not contain it, and demanding that would be
    # asserting the absence of bootstrap bias rather than the presence of an interval.
    assert result["lower"] < result["upper"]


def test_the_point_estimate_is_identical_whether_or_not_the_interval_is_suppressed() -> None:
    """Suppression withholds the interval; it must never alter the number itself."""
    labels, scores, groups = _clustered(3)
    guarded = bootstrap_ci(labels, scores, roc_auc, groups=groups, n=200, seed=42)
    unguarded = bootstrap_ci(labels, scores, roc_auc, groups=groups, n=200, seed=42, min_clusters=1)
    assert guarded["estimate"] == unguarded["estimate"]
    assert guarded["n_usable"] == unguarded["n_usable"]


def test_row_resampling_is_not_subject_to_the_cluster_floor() -> None:
    """All-singleton clusters fall back to row draws; that is not a degenerate bootstrap."""
    labels = [0, 1, 1, 0, 1, 0]
    scores = [0.1, 0.2, 0.4, 0.5, 0.7, 0.9]
    by_row = bootstrap_ci(labels, scores, roc_auc, n=200, seed=7)
    by_cluster = bootstrap_ci(labels, scores, roc_auc, groups=list("abcdef"), n=200, seed=7)
    assert by_row["interval_suppressed"] is None
    assert by_cluster["interval_suppressed"] is None
    assert by_cluster["lower"] == by_row["lower"]
