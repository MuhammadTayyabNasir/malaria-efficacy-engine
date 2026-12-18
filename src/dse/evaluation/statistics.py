"""Inferential statistics for model comparison.

The proposal trains six model families and keeps "the most accurate".  Taken literally
that is a methodological error: picking the largest of six noisy estimates is a
selection procedure with a positive expected bias, and on a 2000-molecule test fold the
standard error of ROC-AUC is around 0.01-0.02.  A 0.008 difference between two families
is not a result.

This module supplies what is needed to make the comparison defensible:

*   :func:`delong_roc_variance` and :func:`delong_roc_test` -- DeLong's method for the
    variance of an AUC and for the significance of the difference between two AUCs
    computed on the *same* test set.  This is the correct test here, because the
    predictions are paired: both models scored the same molecules.
*   :func:`bootstrap_metric_ci` -- percentile bootstrap confidence intervals for any
    metric, used where no closed form exists (PR-AUC, recall at a fixed threshold).
*   :func:`corrected_resampled_ttest` -- Nadeau and Bengio's correction for comparing
    models across repeated splits.  A plain paired t-test over k resamples badly
    understates the variance because the training sets overlap; the correction inflates
    it by the train/test ratio and is the standard fix.
*   :func:`holm_bonferroni` -- multiplicity control.  Six families means fifteen
    pairwise comparisons, and at alpha=0.05 the chance of at least one false positive
    among fifteen independent tests is about 54%.

References
----------
DeLong, DeLong & Clarke-Pearson (1988), *Biometrics* 44(3):837-845.
Sun & Xu (2014), *IEEE Signal Processing Letters* 21(11):1389-1393 -- the fast
    O(n log n) implementation of DeLong used here.
Nadeau & Bengio (2003), *Machine Learning* 52:239-281.
Holm (1979), *Scandinavian Journal of Statistics* 6(2):65-70.
"""

from __future__ import annotations

import logging
from collections.abc import Callable
from dataclasses import dataclass
from typing import Final

import numpy as np
import numpy.typing as npt
from scipy import stats

logger = logging.getLogger(__name__)

# Precise array aliases: mypy strict rejects a bare np.ndarray as an unparameterised
# generic, and the imprecision hides real shape/dtype mistakes.
FloatArray = npt.NDArray[np.float64]
IntArray = npt.NDArray[np.int64]
BoolArray = npt.NDArray[np.bool_]


DEFAULT_ALPHA: Final[float] = 0.05
DEFAULT_BOOTSTRAP_ROUNDS: Final[int] = 2000


@dataclass(frozen=True, slots=True)
class ComparisonResult:
    """One pairwise model comparison, with everything needed to report it."""

    name_a: str
    name_b: str
    estimate_a: float
    estimate_b: float
    difference: float
    std_error: float
    z_or_t: float
    p_value: float
    ci_low: float
    ci_high: float
    test: str
    n_samples: int

    @property
    def significant(self) -> bool:
        """Significant at the 5% level, judged by the interval excluding zero."""
        return not (self.ci_low <= 0.0 <= self.ci_high)

    def describe(self) -> str:
        verdict = "significant" if self.significant else "not significant"
        return (
            f"{self.name_a} ({self.estimate_a:.4f}) vs {self.name_b} "
            f"({self.estimate_b:.4f}): delta={self.difference:+.4f} "
            f"95% CI [{self.ci_low:+.4f}, {self.ci_high:+.4f}], "
            f"p={self.p_value:.4g} ({self.test}, {verdict})"
        )


# --------------------------------------------------------------------------------------
# DeLong
# --------------------------------------------------------------------------------------


def _midrank(x: FloatArray) -> FloatArray:
    """Rank with ties resolved to their midpoint.

    Ties are not a corner case here: fingerprint-based models produce many exactly
    equal scores, and ranking them arbitrarily biases the variance estimate.
    """
    order = np.argsort(x)
    sorted_x = x[order]
    n = len(x)
    ranks = np.empty(n, dtype=np.float64)
    i = 0
    while i < n:
        j = i
        while j < n - 1 and sorted_x[j + 1] == sorted_x[i]:
            j += 1
        ranks[i : j + 1] = 0.5 * (i + j) + 1
        i = j + 1
    out = np.empty(n, dtype=np.float64)
    out[order] = ranks
    return out


def _structural_components(
    predictions: FloatArray, n_pos: int
) -> tuple[FloatArray, FloatArray, FloatArray]:
    """Compute DeLong's V10/V01 structural components for a stack of predictors.

    ``predictions`` has shape ``(n_models, n_samples)`` with the positive-class samples
    placed first.  Returns ``(aucs, v10, v01)``.
    """
    n_neg = predictions.shape[1] - n_pos
    if n_pos < 1 or n_neg < 1:
        raise ValueError("DeLong requires at least one positive and one negative sample")

    pos = predictions[:, :n_pos]
    neg = predictions[:, n_pos:]
    k = predictions.shape[0]

    tx = np.vstack([_midrank(pos[r]) for r in range(k)])
    ty = np.vstack([_midrank(neg[r]) for r in range(k)])
    tz = np.vstack([_midrank(predictions[r]) for r in range(k)])

    aucs = (tz[:, :n_pos].sum(axis=1) - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg)
    v10 = (tz[:, :n_pos] - tx) / n_neg
    v01 = 1.0 - (tz[:, n_pos:] - ty) / n_pos
    return aucs, v10, v01


def _order_by_label(y_true: FloatArray, *scores: FloatArray) -> tuple[FloatArray, int]:
    """Stack scores with positives first, as DeLong's formulation requires."""
    y_true = np.asarray(y_true).ravel()
    unique = np.unique(y_true)
    observed_labels: set[int] = {int(v) for v in np.asarray(unique).ravel().tolist()}
    if not observed_labels <= {0, 1}:
        raise ValueError(f"y_true must be binary 0/1, found values {sorted(observed_labels)}")
    order = np.argsort(-y_true, kind="stable")
    n_pos = int((y_true == 1).sum())
    stacked = np.vstack([np.asarray(s).ravel()[order] for s in scores])
    return stacked, n_pos


def delong_roc_variance(y_true: FloatArray, y_score: FloatArray) -> tuple[float, float]:
    """Return ``(auc, variance)`` for a single ROC curve by DeLong's method.

    The variance is the proper one for a *single* sample: it accounts for the fact that
    AUC is a U-statistic, which a naive binomial standard error does not.
    """
    stacked, n_pos = _order_by_label(y_true, y_score)
    n_neg = stacked.shape[1] - n_pos
    aucs, v10, v01 = _structural_components(stacked, n_pos)
    variance = float(np.var(v10[0], ddof=1) / n_pos + np.var(v01[0], ddof=1) / n_neg)
    return float(aucs[0]), variance


def delong_roc_test(
    y_true: FloatArray,
    y_score_a: FloatArray,
    y_score_b: FloatArray,
    *,
    name_a: str = "A",
    name_b: str = "B",
    alpha: float = DEFAULT_ALPHA,
) -> ComparisonResult:
    """Test whether two AUCs on the same samples differ.

    Both models must have scored the identical test set in the identical order.  That
    is the whole point: the test exploits the pairing, and feeding it predictions from
    two different splits silently produces a meaningless p-value.
    """
    y_true = np.asarray(y_true).ravel()
    a = np.asarray(y_score_a).ravel()
    b = np.asarray(y_score_b).ravel()
    if not (len(y_true) == len(a) == len(b)):
        raise ValueError(
            f"length mismatch: y_true={len(y_true)}, a={len(a)}, b={len(b)}; "
            "DeLong requires paired predictions on the same test set"
        )

    stacked, n_pos = _order_by_label(y_true, a, b)
    n_neg = stacked.shape[1] - n_pos
    aucs, v10, v01 = _structural_components(stacked, n_pos)

    # 2x2 covariance of the two AUC estimates.
    cov = np.cov(v10, ddof=1) / n_pos + np.cov(v01, ddof=1) / n_neg
    cov = np.atleast_2d(cov)
    var_diff = float(cov[0, 0] + cov[1, 1] - 2 * cov[0, 1])
    se = float(np.sqrt(max(var_diff, 0.0)))

    diff = float(aucs[0] - aucs[1])
    if se == 0.0:
        # Identical predictors, or a degenerate test set.  z is undefined; report p=1
        # rather than inventing a result from a division by zero.
        z, p = 0.0, 1.0
        lo = hi = diff
    else:
        z = diff / se
        p = float(2 * stats.norm.sf(abs(z)))
        crit = float(stats.norm.ppf(1 - alpha / 2))
        lo, hi = diff - crit * se, diff + crit * se

    return ComparisonResult(
        name_a=name_a,
        name_b=name_b,
        estimate_a=float(aucs[0]),
        estimate_b=float(aucs[1]),
        difference=diff,
        std_error=se,
        z_or_t=float(z),
        p_value=p,
        ci_low=float(lo),
        ci_high=float(hi),
        test="DeLong",
        n_samples=len(y_true),
    )


# --------------------------------------------------------------------------------------
# Bootstrap
# --------------------------------------------------------------------------------------


def bootstrap_metric_ci(
    y_true: FloatArray,
    y_score: FloatArray,
    metric: Callable[[FloatArray, FloatArray], float],
    *,
    n_rounds: int = DEFAULT_BOOTSTRAP_ROUNDS,
    alpha: float = DEFAULT_ALPHA,
    seed: int = 42,
    stratified: bool = True,
) -> tuple[float, float, float]:
    """Percentile bootstrap CI for an arbitrary metric.

    ``stratified`` resamples positives and negatives separately, preserving the class
    balance of the original sample.  With a 5% positive rate an unstratified bootstrap
    draws resamples containing no positives at all, for which most metrics are
    undefined; those rounds would be silently dropped and the interval would be wrong.
    """
    y_true = np.asarray(y_true).ravel()
    y_score = np.asarray(y_score).ravel()
    if len(y_true) != len(y_score):
        raise ValueError("y_true and y_score must have the same length")
    if n_rounds < 1:
        raise ValueError("n_rounds must be positive")

    rng = np.random.default_rng(seed)
    point = float(metric(y_true, y_score))

    pos_idx = np.flatnonzero(y_true == 1)
    neg_idx = np.flatnonzero(y_true == 0)
    n = len(y_true)

    samples: list[float] = []
    for _ in range(n_rounds):
        if stratified and len(pos_idx) and len(neg_idx):
            idx = np.concatenate(
                [
                    rng.choice(pos_idx, size=len(pos_idx), replace=True),
                    rng.choice(neg_idx, size=len(neg_idx), replace=True),
                ]
            )
        else:
            idx = rng.integers(0, n, size=n)
        try:
            samples.append(float(metric(y_true[idx], y_score[idx])))
        except (ValueError, ZeroDivisionError):
            continue  # degenerate resample; excluded and counted below

    if not samples:
        raise ValueError("every bootstrap resample was degenerate; metric is unusable here")
    if len(samples) < 0.9 * n_rounds:
        logger.warning(
            "%d of %d bootstrap rounds were degenerate; interval may be unreliable",
            n_rounds - len(samples),
            n_rounds,
        )

    arr = np.asarray(samples)
    lo = float(np.percentile(arr, 100 * alpha / 2))
    hi = float(np.percentile(arr, 100 * (1 - alpha / 2)))
    return point, lo, hi


# --------------------------------------------------------------------------------------
# Repeated-split comparison
# --------------------------------------------------------------------------------------


def corrected_resampled_ttest(
    scores_a: FloatArray,
    scores_b: FloatArray,
    *,
    n_train: int,
    n_test: int,
    name_a: str = "A",
    name_b: str = "B",
    alpha: float = DEFAULT_ALPHA,
) -> ComparisonResult:
    """Nadeau-Bengio corrected paired t-test over repeated train/test splits.

    The naive paired t-test assumes the k differences are independent.  They are not:
    successive training sets overlap heavily, so the observed variance understates the
    true variance and the test rejects far too often.  The correction multiplies the
    variance by ``1/k + n_test/n_train``.

    Parameters
    ----------
    scores_a, scores_b:
        Metric values, one per split, in the SAME split order.
    n_train, n_test:
        Fold sizes, used for the correction term.
    """
    a = np.asarray(scores_a, dtype=float).ravel()
    b = np.asarray(scores_b, dtype=float).ravel()
    if len(a) != len(b):
        raise ValueError(f"paired scores must be the same length, got {len(a)} and {len(b)}")
    k = len(a)
    if k < 2:
        raise ValueError("at least two splits are required to estimate a variance")
    if n_train < 1 or n_test < 1:
        raise ValueError("n_train and n_test must be positive")

    diff = a - b
    mean_diff = float(diff.mean())
    var_diff = float(diff.var(ddof=1))

    correction = 1.0 / k + n_test / n_train
    se = float(np.sqrt(var_diff * correction))

    if se == 0.0:
        t, p, lo, hi = 0.0, 1.0, mean_diff, mean_diff
    else:
        t = mean_diff / se
        p = float(2 * stats.t.sf(abs(t), df=k - 1))
        crit = float(stats.t.ppf(1 - alpha / 2, df=k - 1))
        lo, hi = mean_diff - crit * se, mean_diff + crit * se

    return ComparisonResult(
        name_a=name_a,
        name_b=name_b,
        estimate_a=float(a.mean()),
        estimate_b=float(b.mean()),
        difference=mean_diff,
        std_error=se,
        z_or_t=float(t),
        p_value=p,
        ci_low=float(lo),
        ci_high=float(hi),
        test=f"corrected resampled t (k={k})",
        n_samples=n_test,
    )


def holm_bonferroni(
    p_values: list[float] | FloatArray, alpha: float = DEFAULT_ALPHA
) -> tuple[BoolArray, FloatArray]:
    """Holm step-down correction.

    Returns ``(reject, adjusted_p)``.  Holm is used rather than plain Bonferroni
    because it is uniformly more powerful at the same family-wise error rate, and
    uniformly less powerful tests are a waste of data.
    """
    p = np.asarray(p_values, dtype=float).ravel()
    if np.any((p < 0) | (p > 1)):
        raise ValueError("p-values must lie in [0, 1]")
    m = len(p)
    if m == 0:
        return np.array([], dtype=bool), np.array([], dtype=float)

    order = np.argsort(p)
    sorted_p = p[order]
    adjusted_sorted = np.maximum.accumulate(sorted_p * (m - np.arange(m)))
    adjusted_sorted = np.minimum(adjusted_sorted, 1.0)

    adjusted = np.empty(m, dtype=float)
    adjusted[order] = adjusted_sorted
    return adjusted <= alpha, adjusted


def required_sample_size(
    auc_null: float = 0.80,
    auc_alt: float = 0.83,
    *,
    positive_rate: float = 0.2,
    alpha: float = DEFAULT_ALPHA,
    power: float = 0.80,
) -> int:
    """Test-set size needed to detect an AUC difference, by Hanley-McNeil.

    Useful before the fact: it says whether the test fold is even capable of resolving
    the effect being claimed.  If the answer exceeds the data available, the honest
    move is to widen the confidence interval in the report, not to claim the difference.
    """
    if not 0.5 <= auc_null < auc_alt < 1.0:
        raise ValueError("require 0.5 <= auc_null < auc_alt < 1.0")
    if not 0.0 < positive_rate < 1.0:
        raise ValueError("positive_rate must lie strictly between 0 and 1")

    def variance(auc: float) -> float:
        # Hanley-McNeil exponential approximation for the variance of an AUC.
        q1 = auc / (2 - auc)
        q2 = 2 * auc**2 / (1 + auc)
        return auc * (1 - auc) + (q1 - auc**2) + (q2 - auc**2)

    z_alpha = float(stats.norm.ppf(1 - alpha / 2))
    z_beta = float(stats.norm.ppf(power))
    v = (variance(auc_null) + variance(auc_alt)) / 2
    n_pos = (z_alpha + z_beta) ** 2 * v / (auc_alt - auc_null) ** 2
    return int(np.ceil(n_pos / positive_rate))


__all__ = [
    "DEFAULT_ALPHA",
    "DEFAULT_BOOTSTRAP_ROUNDS",
    "ComparisonResult",
    "bootstrap_metric_ci",
    "corrected_resampled_ttest",
    "delong_roc_test",
    "delong_roc_variance",
    "holm_bonferroni",
    "required_sample_size",
]
