"""Worked examples and boundary cases for virtual-screening evaluation."""

from __future__ import annotations

import math
from functools import partial

import numpy as np
import pytest
from sklearn.metrics import (
    average_precision_score,
    balanced_accuracy_score,
    brier_score_loss,
    matthews_corrcoef,
    roc_auc_score,
)

from dse.eval import (
    average_precision,
    balanced_accuracy_at,
    bedroc,
    best_threshold,
    bootstrap_ci,
    calibration_report,
    delong_test,
    enrichment_factor,
    evaluate_ranking,
    matthews_corrcoef_at,
    rie,
    roc_auc,
)

pytestmark = pytest.mark.boundary

_SCORES = [0.875, 0.625, 0.375, 0.125]


@pytest.mark.parametrize(
    ("labels", "expected"),
    [
        pytest.param([1, 1, 0, 0], (1, 1, 2, 1, 24 / 15, 1, 1), id="perfect"),
        pytest.param([0, 0, 1, 1], (0, 5 / 12, 0, 0, 6 / 15, -1, 0), id="reversed"),
        pytest.param([1, 0, 0, 1], (0.5, 0.75, 1, 2 / 3, 18 / 15, 0, 0.5), id="random"),
    ],
)
def test_hand_calculated_ranking_metrics(labels, expected) -> None:
    """Reversed ordering or a swapped normalization would distort these small cases."""
    # The actives occupy weights 8+4, 2+1, or 8+1. A random ordering has mean weight 15/4.
    alpha = 4 * math.log(2)
    assert (
        roc_auc(labels, _SCORES),
        average_precision(labels, _SCORES),
        enrichment_factor(labels, _SCORES, fraction=0.5),
        bedroc(labels, _SCORES, alpha=alpha),
        rie(labels, _SCORES, alpha=alpha),
        matthews_corrcoef_at(labels, _SCORES, threshold=0.5),
        balanced_accuracy_at(labels, _SCORES, threshold=0.5),
    ) == pytest.approx(expected)


@pytest.mark.parametrize(
    ("labels", "expected"),
    [([1, 1, 0, 0], 0.625), ([0, 0, 1, 1], math.inf), ([1, 0, 0, 1], 0.875)],
)
@pytest.mark.parametrize("objective", ["mcc", "balanced_accuracy"])
def test_best_threshold(labels, expected, objective) -> None:
    """Cutoff search needs real score breakpoints and the option to predict no actives."""
    assert best_threshold(labels, _SCORES, objective=objective) == expected


def test_threshold_search_uses_the_requested_objective() -> None:
    """MCC and balanced accuracy can select different cutoffs on imbalanced data."""
    labels = [1, 0, 0, 1, 0, 0, 0]
    scores = [7, 6, 5, 4, 3, 2, 1]
    assert best_threshold(labels, scores, objective="mcc") == 7
    assert best_threshold(labels, scores, objective="balanced_accuracy") == 4


def test_sklearn_agreement_with_ties() -> None:
    """Tie handling and threshold inclusivity must agree with standard binary metrics."""
    labels = [0, 1, 1, 0, 0, 1, 0]
    scores = np.array([0.1, 0.2, 0.7, 0.7, 0.4, 0.4, 0.3])
    predicted = scores >= 0.4
    assert roc_auc(labels, scores) == pytest.approx(roc_auc_score(labels, scores))
    assert average_precision(labels, scores) == pytest.approx(
        average_precision_score(labels, scores)
    )
    assert matthews_corrcoef_at(labels, scores, threshold=0.4) == pytest.approx(
        matthews_corrcoef(labels, predicted)
    )
    assert balanced_accuracy_at(labels, scores, threshold=0.4) == pytest.approx(
        balanced_accuracy_score(labels, predicted)
    )
    assert calibration_report(labels, scores)["brier_score"] == pytest.approx(
        brier_score_loss(labels, scores)
    )


def test_high_auc_can_hide_a_poor_top_one_percent() -> None:
    """ROC AUC alone can obscure a shortlist where most compounds are inactive."""
    # Among 1,000 compounds, only 90 are active. Eight inactives outrank everything.
    # Most actives still beat 731 inactives, so global discrimination looks good.
    labels = np.array([0] * 8 + [1] * 2 + [0] * 171 + [1] * 88 + [0] * 731)
    scores = np.arange(labels.size, 0, -1)
    top_one_percent = labels[:10]
    assert roc_auc(labels, scores) == pytest.approx(0.80, abs=0.01)
    assert top_one_percent.mean() < 0.25
    assert enrichment_factor(labels, scores, fraction=0.01) == pytest.approx(0.20 / 0.09)


def test_enrichment_fraction_boundaries() -> None:
    """A cutoff must reject zero, include one compound at 1/N and cover all at one."""
    labels = [1, 0, 0, 1]
    with pytest.raises(ValueError, match="fraction"):
        enrichment_factor(labels, _SCORES, fraction=0)
    assert enrichment_factor(labels, _SCORES, fraction=0.25) == 2.0
    assert enrichment_factor(labels, _SCORES, fraction=0.01) == 2.0
    assert enrichment_factor(labels, _SCORES, fraction=1) == 1.0


def test_enrichment_decimal_cutoff_on_an_exact_rank() -> None:
    """Binary floating-point rounding must not move the 15th compound into the top 14%."""
    labels = [0] * 14 + [1] + [0] * 85
    assert enrichment_factor(labels, np.arange(100, 0, -1), fraction=0.14) == 0


@pytest.mark.parametrize("labels", ([1, 0, 0, 0], [0, 0, 0, 1]))
def test_all_tied_has_chance_enrichment(labels) -> None:
    """Arbitrary order within an all-tied list cannot change shortlist enrichment."""
    scores = [0.5] * 4
    assert enrichment_factor(labels, scores, fraction=0.25) == 1.0
    assert rie(labels, scores, alpha=4 * math.log(2)) == pytest.approx(1.0)
    assert bedroc(labels, scores, alpha=4 * math.log(2)) == pytest.approx(11 / 28)


def test_tie_crossing_only_part_of_the_shortlist() -> None:
    """Only the cutoff tie group should share credit with ranks beyond the shortlist."""
    assert enrichment_factor([1, 1, 0, 0], [3, 2, 2, 1], fraction=0.5) == 1.5


@pytest.mark.parametrize("alpha", [1e-300, 1e300])
def test_bedroc_normalization_at_extreme_alpha(alpha) -> None:
    """Small alpha can cancel the denominator and large alpha can underflow raw weights."""
    assert bedroc([1, 1, 0, 0], _SCORES, alpha=alpha) == pytest.approx(1)
    assert bedroc([0, 0, 1, 1], _SCORES, alpha=alpha) == pytest.approx(0)


@pytest.mark.parametrize(
    ("labels", "brier", "ece"),
    [
        ([1, 1, 0, 0], 5 / 64, 0.25),
        ([0, 0, 1, 1], 37 / 64, 0.75),
        ([1, 0, 0, 1], 21 / 64, 0.25),
    ],
)
def test_calibration_known_answers(labels, brier, ece) -> None:
    """Brier and ECE measure different errors even for identical ranking scores."""
    result = calibration_report(labels, _SCORES, bins=2)
    assert result["brier_score"] == pytest.approx(brier)
    assert result["ece"] == pytest.approx(ece)


def test_calibration_boundaries_and_empty_bins() -> None:
    """Exact bin boundaries and 1.0 must each be counted once, with empty bins visible."""
    report = calibration_report([0, 1, 0, 1], [0, 0.25, 0.25, 1], bins=4)
    assert report["bins"] == [
        {"lower": 0, "upper": 0.25, "count": 1, "mean_probability": 0, "fraction_positive": 0},
        {
            "lower": 0.25,
            "upper": 0.5,
            "count": 2,
            "mean_probability": 0.25,
            "fraction_positive": 0.5,
        },
        {
            "lower": 0.5,
            "upper": 0.75,
            "count": 0,
            "mean_probability": None,
            "fraction_positive": None,
        },
        {"lower": 0.75, "upper": 1, "count": 1, "mean_probability": 1, "fraction_positive": 1},
    ]
    assert report["ece"] == pytest.approx(1 / 8)


@pytest.mark.parametrize(("scores", "auc"), [([0, 1], 1), ([1, 0], 0), ([0.5, 0.5], 0.5)])
def test_bootstrap_discards_single_class_draws(scores, auc) -> None:
    """Every usable two-sample draw has the original AUC, so skipped draws cannot lower it."""
    report = bootstrap_ci([0, 1], scores, roc_auc, n=100, seed=42)
    assert 0 < report["n_usable"] < 100
    assert report["lower"] == report["upper"] == report["estimate"] == auc
    assert report == bootstrap_ci([0, 1], scores, roc_auc, n=100, seed=42)


def test_bootstrap_reports_missing_interval() -> None:
    """With only a single-class draw, reporting numeric interval bounds would invent evidence."""
    assert bootstrap_ci([0, 1], [0, 1], roc_auc, n=1, seed=4) == {
        "estimate": 1,
        "lower": None,
        "upper": None,
        "n_usable": 0,
        "n_clusters": None,
        "interval_suppressed": "No bootstrap draw contained both classes.",
    }


def test_bootstrap_percentiles_use_paired_resamples(monkeypatch) -> None:
    """Unequal draw scores distinguish the percentile interval from a normal approximation."""
    indices = iter([[0, 0, 1], [0, 1, 2], [1, 2, 2], [2, 2, 2]])

    class FixedDraws:
        def integers(self, high, *, size):
            assert high == size == 3
            return next(indices)

    monkeypatch.setattr(np.random, "default_rng", lambda seed: FixedDraws())
    # The active beats the first inactive and loses to the second.
    # The usable resamples have AUCs 1, 1/2 and 0.
    assert bootstrap_ci([0, 1, 0], [0, 1, 2], roc_auc, n=4, alpha=0.5) == {
        "estimate": 0.5,
        "lower": 0.25,
        "upper": 0.75,
        "n_usable": 3,
        "n_clusters": None,
        "interval_suppressed": None,
    }


def test_bootstrap_singleton_clusters_match_row_resampling() -> None:
    labels = [0, 1, 1, 0, 1, 0]
    scores = [0.1, 0.2, 0.4, 0.5, 0.7, 0.9]
    by_row = bootstrap_ci(labels, scores, roc_auc, n=200, seed=7)
    by_cluster = bootstrap_ci(labels, scores, roc_auc, groups=list("fedcba"), n=200, seed=7)

    # Singleton clusters reuse the same seeded row indices, so no tolerance is needed.
    assert by_cluster == {**by_row, "n_clusters": len(labels)}


def test_bootstrap_widens_interval_for_correlated_clusters() -> None:
    # Ten assays of 40 exact replicates, with overlapping scores between classes.
    assay_labels = [0, 0, 1, 1, 0, 1, 0, 1, 0, 1]
    labels = np.repeat(assay_labels, 40)
    scores = np.repeat(np.arange(len(assay_labels)), 40)
    groups = np.repeat([f"assay-{i}" for i in range(len(assay_labels))], 40)
    by_row = bootstrap_ci(labels, scores, roc_auc, seed=42)
    by_cluster = bootstrap_ci(labels, scores, roc_auc, groups=groups, seed=42)

    assert by_cluster["n_clusters"] == len(assay_labels)
    assert by_cluster["estimate"] == by_row["estimate"]
    assert by_row["lower"] is not None and by_row["upper"] is not None
    assert by_cluster["lower"] is not None and by_cluster["upper"] is not None
    row_width = by_row["upper"] - by_row["lower"]
    cluster_width = by_cluster["upper"] - by_cluster["lower"]
    assert row_width > 0
    ratio = cluster_width / row_width
    print(f"AUC interval widths: clustered={cluster_width:.6f}, row={row_width:.6f}, {ratio=:.3f}x")
    assert ratio > 3


def test_bootstrap_keeps_whole_clusters_with_one_dominant_cluster() -> None:
    groups = np.repeat([0, 1, 2, 3], [73, 9, 9, 9])
    scores = np.arange(groups.size)
    labels = scores % 2
    draw_sizes: set[int] = set()

    def check_whole_clusters(draw_labels, draw_scores) -> float:
        draw_sizes.add(draw_scores.size)
        copies = np.bincount(draw_scores.astype(int), minlength=groups.size)
        cluster_copies = [np.unique(copies[groups == group]) for group in range(4)]
        assert all(len(counts) == 1 for counts in cluster_copies)
        assert sum(counts[0] for counts in cluster_copies) == 4
        return roc_auc(draw_labels, draw_scores)

    # min_clusters=1 on purpose: this test exercises whole-cluster resampling mechanics,
    # not the interval. Four clusters is below the identifiability floor, so the default
    # would (correctly) refuse to report bounds here.
    result = bootstrap_ci(
        labels, scores, check_whole_clusters, groups=groups, n=100, seed=42, min_clusters=1
    )
    assert result["n_clusters"] == 4
    assert result["n_usable"] == 100
    assert len(draw_sizes) > 1
    assert 0 <= result["lower"] < result["upper"] <= 1


@pytest.mark.parametrize("groups", [["too short"], [["a"], ["b"]]])
def test_bootstrap_requires_one_cluster_label_per_row(groups) -> None:
    with pytest.raises(ValueError, match="one label per sample"):
        bootstrap_ci([0, 1], [0, 1], roc_auc, groups=groups)


def test_delong_covariance_is_paired() -> None:
    """These two rankings differ on just one active/inactive pair, pinning paired variance."""
    labels = [1, 1, 0, 0]
    first, second = [4, 2, 3, 1], [4, 1, 3, 2]
    # Row and column placement differences are both [0, 1/2] up to ordering.
    result = delong_test(labels, first, second)
    assert result == pytest.approx(
        {
            "auc_difference": 0.25,
            "standard_error": math.sqrt(1 / 8),
            "z": math.sqrt(0.5),
            "p_value": 0.4795001222,
        }
    )
    swapped = delong_test(labels, second, first)
    assert swapped["z"] == -result["z"]
    assert swapped["p_value"] == result["p_value"]


def test_delong_zero_variance_cases() -> None:
    """Identical rankings and opposite perfect rankings need distinct zero-variance results."""
    labels = [1, 1, 0, 0]
    perfect, reversed_scores = [4, 3, 2, 1], [1, 2, 3, 4]
    assert delong_test(labels, perfect, perfect) == {
        "auc_difference": 0,
        "standard_error": 0,
        "z": 0,
        "p_value": 1,
    }
    assert delong_test(labels, perfect, reversed_scores) == {
        "auc_difference": 1,
        "standard_error": 0,
        "z": math.inf,
        "p_value": 0,
    }


def test_delong_tied_scores_are_half_wins() -> None:
    """A tied null model must yield AUC one-half when compared with a perfect ranking."""
    result = delong_test([1, 1, 0, 0], [1, 1, 1, 1], _SCORES)
    assert result["auc_difference"] == -0.5


def test_delong_refuses_mismatched_lengths() -> None:
    """Unpaired score rows would make the covariance calculation invalid."""
    with pytest.raises(ValueError, match="same length"):
        delong_test([1, 1, 0, 0], _SCORES, [1, 0, 0])


def test_delong_requires_two_samples_in_each_class() -> None:
    """A singleton class cannot estimate its sample variance for DeLong."""
    with pytest.raises(ValueError, match="at least two"):
        delong_test([1, 0, 0], [2, 1, 0], [0, 1, 2])


def test_evaluate_ranking_keeps_fixed_thresholds_and_fractions() -> None:
    """A report must retain caller-provided cutoffs and avoid optimizing on the test labels."""
    report = evaluate_ranking([1, 1, 0, 0], _SCORES, thresholds=(0.75, 0.5), ef_fractions=(0.25, 1))
    assert report["roc_auc"] == report["average_precision"] == report["bedroc"] == 1
    assert report["rie"] > 1
    assert report["enrichment_factor"] == {0.25: 2, 1: 1}
    assert report["thresholds"][0.75] == pytest.approx(
        {"mcc": 1 / math.sqrt(3), "balanced_accuracy": 0.75}
    )
    assert report["thresholds"][0.5] == {"mcc": 1, "balanced_accuracy": 1}


def _compare_to_self(labels, scores):
    return delong_test(labels, scores, scores)


@pytest.mark.parametrize(
    "metric",
    [
        roc_auc,
        average_precision,
        partial(enrichment_factor, fraction=0.01),
        bedroc,
        rie,
        partial(matthews_corrcoef_at, threshold=0.5),
        partial(balanced_accuracy_at, threshold=0.5),
        best_threshold,
        partial(bootstrap_ci, metric=roc_auc),
        _compare_to_self,
        evaluate_ranking,
    ],
)
@pytest.mark.parametrize(
    ("labels", "scores", "error"),
    [
        ([], [], "nonempty"),
        ([1], [0.5], "Both active and inactive"),
        ([1, 1], [0.4, 0.6], "Both active and inactive"),
        ([0, 0], [0.4, 0.6], "Both active and inactive"),
        ([0, 1], [0.4, math.nan], "finite"),
    ],
)
def test_metrics_reject_undefined_inputs(metric, labels, scores, error) -> None:
    """Degenerate data must not silently become a usable model statistic."""
    with pytest.raises(ValueError, match=error):
        metric(labels, scores)


@pytest.mark.parametrize(
    ("labels", "scores", "error"), [([], [], "nonempty"), ([0, 1], [0, math.nan], "finite")]
)
def test_calibration_rejects_empty_and_nan_inputs(labels, scores, error) -> None:
    """Reliability summaries cannot be computed from missing or nonfinite probabilities."""
    with pytest.raises(ValueError, match=error):
        calibration_report(labels, scores)


@pytest.mark.parametrize(("labels", "scores"), [([1], [0]), ([1, 1], [0, 0]), ([0, 0], [1, 1])])
def test_calibration_is_defined_on_single_class_data(labels, scores) -> None:
    """A confidently wrong probability has maximal error even with only one observed class."""
    report = calibration_report(labels, scores)
    assert report["brier_score"] == report["ece"] == 1


@pytest.mark.parametrize(
    ("metric", "error"),
    [
        (partial(enrichment_factor, fraction=1.1), "fraction"),
        (partial(bedroc, alpha=0), "alpha"),
        (partial(rie, alpha=math.inf), "alpha"),
        (partial(matthews_corrcoef_at, threshold=math.nan), "threshold"),
        (partial(best_threshold, objective="accuracy"), "objective"),
        (partial(bootstrap_ci, metric=roc_auc, n=0), "n must"),
        (partial(bootstrap_ci, metric=roc_auc, alpha=1), "alpha"),
        (partial(calibration_report, bins=0), "bins"),
    ],
)
def test_invalid_metric_parameters(metric, error) -> None:
    """Invalid knobs must fail at the metric boundary instead of changing its meaning."""
    with pytest.raises(ValueError, match=error):
        metric([0, 1], [0.4, 0.6])


def test_calibration_refuses_out_of_range_scores() -> None:
    """A raw model score outside [0, 1] cannot be placed in probability bins."""
    with pytest.raises(ValueError, match="Probabilities"):
        calibration_report([0, 1], [0.4, 1.1])


@pytest.mark.parametrize(
    ("labels", "scores", "error"),
    [([[0, 1]], [[0, 1]], "one-dimensional"), ([0, 2], [0, 1], "binary")],
)
def test_validation_refuses_bad_shapes_and_nonbinary_labels(labels, scores, error) -> None:
    """Flattening or coercing malformed labels could silently change the ranking population."""
    with pytest.raises(ValueError, match=error):
        roc_auc(labels, scores)


class TestConditionsStaticAnalysisMisreads:
    """Both branches below were reported as constant by SonarQube rule S2583.

    Neither is. The analyser cannot evaluate ``np.finfo`` and misreads Python's chained
    comparison, so it concluded that one branch was unreachable and that one guard
    always fired. These tests pin the real behaviour, so that acting on such a report --
    deleting the "unreachable" limb, or "repairing" the guard -- fails loudly here
    instead of silently changing a reported metric.
    """

    def test_tiny_alpha_takes_the_linear_limb(self) -> None:
        """Alpha below float64 epsilon selects linear weights, not exponential ones."""
        from dse.eval.metrics import FLOAT64_EPS

        labels = [1, 0, 1, 0, 1, 0, 1, 0]
        scores = [0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2]
        limit = bedroc(labels, scores, alpha=FLOAT64_EPS / 2)
        ordinary = bedroc(labels, scores, alpha=0.5)
        assert math.isfinite(limit)
        # Distinct values prove the limb is both reachable and doing something.
        assert limit != pytest.approx(ordinary)
        # The alpha -> 0 limit weights ranks linearly, which for a perfectly alternating
        # list is the fraction of actives above the midpoint: 5/8.
        assert limit == pytest.approx(0.625)

    @pytest.mark.parametrize("alpha", [0.01, 0.05, 0.5, 0.99])
    def test_bootstrap_accepts_alpha_inside_the_interval(self, alpha: float) -> None:
        """The guard does not fire for any alpha in (0, 1)."""
        rng = np.random.default_rng(0)
        labels = rng.integers(0, 2, size=60)
        scores = rng.random(60)
        result = bootstrap_ci(labels, scores, roc_auc, n=25, alpha=alpha, seed=7)
        assert result["lower"] is not None
        assert result["upper"] is not None
        assert result["lower"] <= result["upper"]

    @pytest.mark.parametrize("alpha", [0.0, 1.0, -0.1, 1.5, math.inf, math.nan])
    def test_bootstrap_rejects_alpha_outside_the_interval(self, alpha: float) -> None:
        """The guard fires for every alpha outside (0, 1), NaN included."""
        labels = [1, 0, 1, 0, 1, 0]
        scores = [0.9, 0.8, 0.7, 0.6, 0.5, 0.4]
        with pytest.raises(ValueError, match="alpha must be in"):
            bootstrap_ci(labels, scores, roc_auc, n=5, alpha=alpha, seed=1)
