"""Evaluate binary virtual-screening rankings and reported probabilities.

All functions take nonempty, aligned, one-dimensional inputs with binary labels
(0 for inactive, 1 for active) and finite scores. Invalid inputs raise
ValueError. Both classes are required, except for calibration, where a
single sample or a single-class set still has a defined Brier score and ECE.
Higher scores rank first.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Iterable
from typing import Final, TypedDict

import numpy as np
from numpy.typing import ArrayLike, NDArray
from sklearn.metrics import average_precision_score, roc_auc_score

#: Smallest float64 step above 1.0. Below this, the exponential rank weighting that
#: BEDROC is built on collapses to its linear limit, so the alpha -> 0 branch is a real
#: regime and not a guard. Hoisted to a module constant because it is a fixed property
#: of the float type rather than something to recompute per call.
FLOAT64_EPS: Final[float] = float(np.finfo(np.float64).eps)

_Vector = NDArray[np.float64]
_Metric = Callable[[_Vector, _Vector], float]


class _CalibrationBin(TypedDict):
    lower: float
    upper: float
    count: int
    mean_probability: float | None
    fraction_positive: float | None


class _CalibrationReport(TypedDict):
    bins: list[_CalibrationBin]
    brier_score: float
    ece: float


class _BootstrapResult(TypedDict):
    estimate: float
    lower: float | None
    upper: float | None
    n_usable: int
    n_clusters: int | None
    interval_suppressed: str | None


class _DeLongResult(TypedDict):
    auc_difference: float
    standard_error: float
    z: float
    p_value: float


class _ThresholdMetrics(TypedDict):
    mcc: float
    balanced_accuracy: float


class _RankingReport(TypedDict):
    roc_auc: float
    average_precision: float
    bedroc: float
    rie: float
    enrichment_factor: dict[float, float]
    thresholds: dict[float, _ThresholdMetrics]


def _validate(
    y_true: ArrayLike, scores: ArrayLike, *, require_both: bool = True
) -> tuple[_Vector, _Vector]:
    labels = np.asarray(y_true, dtype=np.float64)
    values = np.asarray(scores, dtype=np.float64)
    if labels.ndim != 1 or values.ndim != 1:
        raise ValueError("Labels and scores must be one-dimensional.")
    if labels.size != values.size:
        raise ValueError("Labels and scores must have the same length.")
    if labels.size == 0:
        raise ValueError("Labels and scores must be nonempty.")
    if not np.all((labels == 0) | (labels == 1)):
        raise ValueError("Labels must be binary (0 or 1).")
    if not np.all(np.isfinite(values)):
        raise ValueError("Scores must be finite.")
    if require_both and (not labels.any() or labels.all()):
        raise ValueError("Both active and inactive labels are required.")
    return labels, values


def roc_auc(y_true: ArrayLike, scores: ArrayLike) -> float:
    """Return ROC AUC, counting a tie between classes as half a win."""
    labels, values = _validate(y_true, scores)
    return float(roc_auc_score(labels, values))


def average_precision(y_true: ArrayLike, scores: ArrayLike) -> float:
    """Return average precision using recall increments to weight precision."""
    labels, values = _validate(y_true, scores)
    return float(average_precision_score(labels, values))


def _rank_groups(
    labels: _Vector, values: _Vector
) -> tuple[_Vector, NDArray[np.intp], NDArray[np.intp]]:
    order = np.argsort(-values)
    ranked = values[order]
    starts = np.r_[0, np.flatnonzero(ranked[1:] != ranked[:-1]) + 1]
    ends = np.r_[starts[1:], values.size]
    return labels[order], starts, ends


def enrichment_factor(y_true: ArrayLike, scores: ArrayLike, *, fraction: float) -> float:
    """Return enrichment over chance in the first ceil(fraction * N) ranks.

    The fraction must be in (0, 1]. If a tie straddles the cutoff, credit
    each included rank with the active proportion of the entire tied group.
    This is the expectation over uniform tie-breaking, so an all-tied
    ranking gives EF = 1 at every valid fraction.
    """
    labels, values = _validate(y_true, scores)
    if not 0 < fraction <= 1:
        raise ValueError("fraction must be in (0, 1].")
    below = int(fraction * labels.size)
    # Compare the covered fraction to avoid rounding 0.14 * 100 up to 15.
    cutoff = below + (fraction > below / labels.size)
    if cutoff == labels.size:
        return 1.0
    ranked, starts, ends = _rank_groups(labels, values)
    active_fraction = np.add.reduceat(ranked, starts) / (ends - starts)
    included = np.clip(cutoff - starts, 0, ends - starts)
    return float((active_fraction @ included) / (cutoff * labels.mean()))


def _rank_exponents(size: int, alpha: float) -> _Vector:
    if not math.isfinite(alpha) or alpha <= 0:
        raise ValueError("alpha must be positive and finite.")
    # Shifting the first rank to zero multiplies all weights by a common
    # factor, which cancels in both metrics and keeps the largest weight at 1.
    return -alpha * (np.arange(size, dtype=np.float64) / size)


def _active_weight(labels: _Vector, values: _Vector, weights: _Vector) -> float:
    ranked, starts, ends = _rank_groups(labels, values)
    active_fraction = np.add.reduceat(ranked, starts) / (ends - starts)
    return float(active_fraction @ np.add.reduceat(weights, starts))


def rie(y_true: ArrayLike, scores: ArrayLike, *, alpha: float = 20.0) -> float:
    """Return robust initial enhancement relative to a uniformly random ranking.

    Alpha must be positive and finite. Each tied group shares its average
    exponential rank weight across its members.
    """
    labels, values = _validate(y_true, scores)
    weights = np.exp(_rank_exponents(labels.size, alpha))
    return _active_weight(labels, values, weights) / float(weights.sum() * labels.mean())


def bedroc(y_true: ArrayLike, scores: ArrayLike, *, alpha: float = 20.0) -> float:
    """Return Truchon and Bayly's BEDROC in [0, 1].

    Alpha must be positive and finite. With alpha = 20, roughly 80% of
    the maximum contribution comes from the top 8% of the list. BEDROC
    depends on the active ratio. Compare only datasets with the same base
    rate. Tied groups share their average exponential rank weight.

    References
    ----------
    Truchon and Bayly (2007), doi:10.1021/ci600426e.
    """
    labels, values = _validate(y_true, scores)
    exponents = _rank_exponents(labels.size, alpha)
    if alpha < FLOAT64_EPS:
        # The limiting BEDROC as alpha approaches zero uses linear rank weights.
        weights = -np.arange(labels.size, dtype=np.float64)
    elif alpha < 1:
        # Subtract the common constant before summing to avoid cancellation.
        weights = np.expm1(exponents)
    else:
        weights = np.exp(exponents)
    n_active = int(labels.sum())
    worst = float(weights[-n_active:].sum())
    best = float(weights[:n_active].sum())
    observed = _active_weight(labels, values, weights)
    return min(1.0, max(0.0, (observed - worst) / (best - worst)))


def _threshold_counts(labels: _Vector, values: _Vector, threshold: float) -> tuple[int, int]:
    if math.isnan(threshold):
        raise ValueError("threshold must not be NaN.")
    positive = values >= threshold
    return int(labels[positive].sum()), int(positive.sum())


def _mcc(tp: ArrayLike, predicted_positive: ArrayLike, n_active: int, size: int) -> _Vector:
    positive = np.asarray(predicted_positive, dtype=np.float64)
    numerator = np.asarray(tp, dtype=np.float64) * size - positive * n_active
    denominator = np.sqrt(positive * (size - positive) * n_active * (size - n_active))
    result = np.zeros_like(numerator)
    np.divide(numerator, denominator, out=result, where=denominator > 0)
    return result


def matthews_corrcoef_at(y_true: ArrayLike, scores: ArrayLike, *, threshold: float) -> float:
    """Return MCC for predictions with score >= threshold.

    A constant prediction has MCC zero. Infinite thresholds are allowed,
    giving constant predictions. A NaN threshold raises ValueError.
    """
    labels, values = _validate(y_true, scores)
    tp, predicted_positive = _threshold_counts(labels, values, threshold)
    return float(_mcc(tp, predicted_positive, int(labels.sum()), labels.size).item())


def _balanced_accuracy(
    tp: ArrayLike, predicted_positive: ArrayLike, n_active: int, size: int
) -> _Vector:
    active = np.asarray(tp, dtype=np.float64)
    fp = np.asarray(predicted_positive, dtype=np.float64) - active
    n_inactive = size - n_active
    # Use a common denominator so identical objective values produce exact ties.
    numerator = active * n_inactive + (n_inactive - fp) * n_active
    return np.asarray(numerator / (2 * n_active * n_inactive))


def balanced_accuracy_at(y_true: ArrayLike, scores: ArrayLike, *, threshold: float) -> float:
    """Return the mean of sensitivity and specificity at score >= threshold.

    Infinite thresholds give constant predictions. A NaN threshold raises
    ValueError.
    """
    labels, values = _validate(y_true, scores)
    tp, predicted_positive = _threshold_counts(labels, values, threshold)
    return float(_balanced_accuracy(tp, predicted_positive, int(labels.sum()), labels.size).item())


def best_threshold(y_true: ArrayLike, scores: ArrayLike, *, objective: str = "mcc") -> float:
    """Return the score cutoff that maximizes MCC or balanced accuracy.

    Use objective="mcc" or objective="balanced_accuracy". Candidate
    thresholds are the distinct scores and positive infinity (predict
    no actives). Take the highest candidate on an objective tie. Choose
    the cutoff on validation data before reporting held-out performance.
    """
    labels, values = _validate(y_true, scores)
    ranked, _, ends = _rank_groups(labels, values)
    tp = np.r_[0, ranked.cumsum()[ends - 1]]
    predicted_positive = np.r_[0, ends]
    n_active = int(labels.sum())
    if objective == "mcc":
        objectives = _mcc(tp, predicted_positive, n_active, labels.size)
    elif objective == "balanced_accuracy":
        objectives = _balanced_accuracy(tp, predicted_positive, n_active, labels.size)
    else:
        raise ValueError("objective must be 'mcc' or 'balanced_accuracy'.")
    thresholds = np.r_[np.inf, np.unique(values)[::-1]]
    return float(thresholds[np.argmax(objectives)])


def calibration_report(
    y_true: ArrayLike, probabilities: ArrayLike, *, bins: int = 10
) -> _CalibrationReport:
    """Return reliability bins, Brier score and expected calibration error.

    Calibration is irrelevant to a pure ranking task and matters when
    a probability is reported as confidence. Probabilities must be in
    [0, 1] and bins must be a positive integer. Equal-width bins are
    left-closed and right-open, with 1 included in the final bin. Empty
    bins have count zero and None for both means. ECE weights each bin's
    absolute calibration gap by its share of the samples.
    """
    labels, values = _validate(y_true, probabilities, require_both=False)
    if np.any((values < 0) | (values > 1)):
        raise ValueError("Probabilities must be in [0, 1].")
    if not isinstance(bins, (int, np.integer)) or bins < 1:
        raise ValueError("bins must be a positive integer.")
    edges = np.arange(bins + 1) / bins
    assignments = np.searchsorted(edges[1:-1], values, side="right")
    counts = np.bincount(assignments, minlength=bins)
    predicted = np.bincount(assignments, weights=values, minlength=bins)
    observed = np.bincount(assignments, weights=labels, minlength=bins)
    reliability: list[_CalibrationBin] = []
    for index, count in enumerate(counts):
        reliability.append(
            {
                "lower": float(edges[index]),
                "upper": float(edges[index + 1]),
                "count": int(count),
                "mean_probability": float(predicted[index] / count) if count else None,
                "fraction_positive": float(observed[index] / count) if count else None,
            }
        )
    return {
        "bins": reliability,
        "brier_score": float(np.mean((values - labels) ** 2)),
        "ece": float(np.abs(predicted - observed).sum() / labels.size),
    }


def minimum_clusters(alpha: float) -> int:
    """Fewest clusters for which a two-sided ``alpha`` percentile interval is defined.

    A cluster bootstrap over *k* clusters draws multisets of size *k* from *k*, of which
    there are exactly ``C(2k-1, k)`` distinct ones.  The finest tail probability such a
    draw distribution can express is ``1 / C(2k-1, k)``, so the requested ``alpha / 2``
    quantile is not identified at all unless ``C(2k-1, k) >= 2 / alpha``.  At the default
    alpha of 0.05 that needs 40 distinct resamples, and the counts run 1, 3, 10, 35, 126
    for k = 1 to 5 -- so **five clusters** is the floor, and four is not a near miss but a
    quantile that does not exist.

    This is a necessary condition and emphatically not a sufficient one.  Interval
    *coverage* under clustering needs far more than five clusters; the literature works
    in the tens.  Below this floor the interval is undefined, which is a different and
    much stronger statement than "unreliable", and is why it is enforced rather than
    warned about.  Above it, a narrow interval from few clusters is still weak evidence
    and ``n_clusters`` is reported so a reader can see how weak.

    The degenerate case the rule exists for: with one cluster every draw is the identical
    row set, so both bounds equal the point estimate and the interval has zero width.
    Printed as "[0.83, 0.83]" that reads as an extraordinarily precise result when it is
    the absence of one.
    """
    # A chained comparison is the whole guard: every NaN comparison is false and so is
    # each infinity's, which makes the ``math.isfinite`` call this used to carry alongside
    # it redundant.  The equivalence is pinned by a parametrised boundary test rather than
    # left to the reader.
    if not 0.0 < alpha < 1.0:
        raise ValueError("alpha must be in (0, 1).")
    needed = 2.0 / alpha
    k = 1
    while math.comb(2 * k - 1, k) < needed:
        k += 1
    return k


def _unidentified_interval(
    n_clusters: int | None,
    *,
    alpha: float,
    min_clusters: int | None,
    clustered: bool,
) -> str | None:
    """Why no interval can be reported, or None when one can.

    ``clustered`` is False when clusters were not actually resampled: where every cluster
    is a singleton the bootstrap falls back to row draws, and ``n_clusters`` then equals
    the row count, so the floor does not apply.  Row resampling has its own documented
    weakness and is not a degenerate cluster bootstrap.
    """
    if not clustered or n_clusters is None:
        return None
    floor = minimum_clusters(alpha) if min_clusters is None else min_clusters
    if n_clusters >= floor:
        return None
    return (
        f"{n_clusters} clusters cannot identify an alpha={alpha} interval; {floor} are "
        f"needed because a cluster bootstrap over {n_clusters} clusters has only "
        f"{math.comb(2 * n_clusters - 1, n_clusters)} distinct resamples. The point "
        "estimate stands; the interval does not exist and is not reported as a narrow one."
    )


def bootstrap_ci(
    y_true: ArrayLike,
    scores: ArrayLike,
    metric: _Metric,
    *,
    groups: ArrayLike | None = None,
    n: int = 1000,
    seed: int = 42,
    alpha: float = 0.05,
    min_clusters: int | None = None,
) -> _BootstrapResult:
    """Return a two-sided percentile interval from paired bootstrap draws.

    With ``groups``, supply one cluster label per sample (for example, assay ID).
    Each draw samples as many clusters as are present in the input, with
    replacement, and includes every row of each selected cluster. Draw sizes may
    vary. ``n_clusters`` reports the number of distinct labels, or None in row mode.

    With ``groups=None``, resample individual rows. Row-level resampling is valid
    only for independent observations and gives intervals that are too narrow for
    this project's assay-clustered data (measured ICC(1) = 0.466).

    Keep each label and score paired. Skip single-class draws and report n_usable. If no draws
    are usable, both bounds are None. The original-sample estimate and
    each usable draw must produce a finite metric. Alpha is the total
    tail probability in (0, 1).

    When clusters are actually resampled and there are fewer than
    :func:`minimum_clusters` of them, the requested quantile is not identified: both
    bounds are returned as None and ``interval_suppressed`` names the reason. The point
    estimate is unaffected and is still returned. Pass ``min_clusters`` to override the
    floor -- use 1 only to exercise resampling mechanics, never to publish a number.

    Obuchowski (Biometrics, 1997, doi:10.2307/2533958) extends AUC variance
    estimation to clustered data. This function uses a cluster bootstrap;
    it does not compute Obuchowski's analytic variance.
    """
    labels, values = _validate(y_true, scores)
    if not isinstance(n, (int, np.integer)) or n < 1:
        raise ValueError("n must be a positive integer.")
    # NaN is rejected explicitly. The chained `not 0 < alpha < 1` this replaces also
    # rejected it, but only as a side effect of NaN comparing false both ways -- and the
    # obvious unchaining, `alpha <= 0 or alpha >= 1`, silently LETS NaN THROUGH, because
    # both halves are false for NaN. That regression was caught by a test, not by
    # review. The finiteness check is therefore load-bearing, not decoration.
    # A chained comparison is the whole guard: every NaN comparison is false and so is
    # each infinity's, which makes the ``math.isfinite`` call this used to carry alongside
    # it redundant.  The equivalence is pinned by a parametrised boundary test rather than
    # left to the reader.
    if not 0.0 < alpha < 1.0:
        raise ValueError("alpha must be in (0, 1).")
    n_clusters: int | None = None
    cluster_rows: list[NDArray[np.intp]] = []
    if groups is not None:
        group_labels = np.asarray(groups)
        if group_labels.shape != labels.shape:
            raise ValueError("groups must be one-dimensional with one label per sample.")
        unique_groups, cluster_ids, cluster_sizes = np.unique(
            group_labels, return_inverse=True, return_counts=True
        )
        n_clusters = unique_groups.size
        # Singleton clusters follow the same seeded row draws, regardless of label order.
        if n_clusters < labels.size:
            cluster_rows = np.split(
                np.argsort(cluster_ids, kind="stable"), cluster_sizes.cumsum()[:-1]
            )
    estimate = float(metric(labels, values))
    rng = np.random.default_rng(seed)
    draws = []
    for _ in range(n):
        if cluster_rows:
            selected = rng.integers(len(cluster_rows), size=len(cluster_rows))
            indices = np.concatenate([cluster_rows[cluster] for cluster in selected])
        else:
            indices = rng.integers(labels.size, size=labels.size)
        resampled = labels[indices]
        if resampled.any() and not resampled.all():
            draws.append(float(metric(resampled, values[indices])))
    if not math.isfinite(estimate) or not np.all(np.isfinite(draws)):
        raise ValueError("metric must return finite statistics.")
    if not draws:
        return {
            "estimate": estimate,
            "lower": None,
            "upper": None,
            "n_usable": 0,
            "n_clusters": n_clusters,
            "interval_suppressed": "No bootstrap draw contained both classes.",
        }
    unidentified = _unidentified_interval(
        n_clusters, alpha=alpha, min_clusters=min_clusters, clustered=bool(cluster_rows)
    )
    if unidentified is not None:
        return {
            "estimate": estimate,
            "lower": None,
            "upper": None,
            "n_usable": len(draws),
            "n_clusters": n_clusters,
            "interval_suppressed": unidentified,
        }
    lower, upper = np.quantile(draws, [alpha / 2, 1 - alpha / 2])
    return {
        "estimate": estimate,
        "lower": float(lower),
        "upper": float(upper),
        "n_usable": len(draws),
        "n_clusters": n_clusters,
        "interval_suppressed": None,
    }


def _pair_credits(labels: _Vector, values: _Vector) -> tuple[_Vector, _Vector]:
    """Return per-sample credits with two per win and one per tie."""
    active = values[labels == 1]
    inactive = values[labels == 0]
    sorted_active = np.sort(active)
    sorted_inactive = np.sort(inactive)
    lower = np.searchsorted(sorted_inactive, active, side="left")
    upper = np.searchsorted(sorted_inactive, active, side="right")
    active_credits = np.asarray(lower + upper, dtype=np.float64)
    lower = np.searchsorted(sorted_active, inactive, side="left")
    upper = np.searchsorted(sorted_active, inactive, side="right")
    inactive_credits = np.asarray(2 * active.size - lower - upper, dtype=np.float64)
    return active_credits, inactive_credits


def delong_test(y_true: ArrayLike, scores_a: ArrayLike, scores_b: ArrayLike) -> _DeLongResult:
    """Compare two ROC AUCs using their paired DeLong covariance.

    Both models must be evaluated on the same test set, with the same
    compounds in the same order. The test is invalid across different
    test sets, even if they have equal lengths. Unequal lengths or fewer
    than two samples in either class raise ValueError.

    Returns
    -------
    dict
        AUC difference (A minus B), standard error, z statistic and
        two-sided p value. At zero standard error, equal AUCs give z=0
        and p=1, and unequal AUCs give signed infinite z and p=0.

    References
    ----------
    DeLong, DeLong and Clarke-Pearson (1988), doi:10.2307/2531595.
    """
    labels, first = _validate(y_true, scores_a)
    _, second = _validate(labels, scores_b)
    n_active = int(labels.sum())
    n_inactive = labels.size - n_active
    if min(n_active, n_inactive) < 2:
        raise ValueError("DeLong's test requires at least two samples in each class.")
    active_a, inactive_a = _pair_credits(labels, first)
    active_b, inactive_b = _pair_credits(labels, second)
    active_diff = active_a - active_b
    inactive_diff = inactive_a - inactive_b
    # Variance of the paired differences equals var(A) + var(B) - 2 cov(A, B).
    variance = active_diff.var(ddof=1) / ((2 * n_inactive) ** 2 * n_active)
    variance += inactive_diff.var(ddof=1) / ((2 * n_active) ** 2 * n_inactive)
    standard_error = math.sqrt(variance)
    difference = float(active_diff.sum() / (2 * n_active * n_inactive))
    if standard_error == 0:
        z = math.copysign(math.inf, difference) if difference else 0.0
    else:
        z = difference / standard_error
    return {
        "auc_difference": difference,
        "standard_error": standard_error,
        "z": z,
        "p_value": math.erfc(abs(z) / math.sqrt(2)),
    }


def evaluate_ranking(
    y_true: ArrayLike,
    scores: ArrayLike,
    *,
    thresholds: Iterable[float] = (0.5,),
    ef_fractions: Iterable[float] = (0.01, 0.05),
) -> _RankingReport:
    """Return ranking metrics and metrics at the supplied fixed thresholds.

    BEDROC and RIE use alpha = 20. Enrichment factors are keyed by their
    fractions. Threshold results are keyed by their cutoff and contain
    MCC and balanced accuracy. The default cutoff is 0.5.
    """
    labels, values = _validate(y_true, scores)
    return {
        "roc_auc": roc_auc(labels, values),
        "average_precision": average_precision(labels, values),
        "bedroc": bedroc(labels, values),
        "rie": rie(labels, values),
        "enrichment_factor": {
            fraction: enrichment_factor(labels, values, fraction=fraction)
            for fraction in ef_fractions
        },
        "thresholds": {
            threshold: {
                "mcc": matthews_corrcoef_at(labels, values, threshold=threshold),
                "balanced_accuracy": balanced_accuracy_at(labels, values, threshold=threshold),
            }
            for threshold in thresholds
        },
    }
