"""Reproducible checks for the resampling and split protocols used in evaluation."""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
import pytest
from numpy.typing import NDArray
from scipy.stats import chisquare

from dse.evaluation.statistics import bootstrap_metric_ci
from dse.splits.scaffold import scaffold_split

pytestmark = pytest.mark.markov


def estimate_transition_matrix(states: Sequence[int], n_states: int) -> NDArray[np.float64]:
    """Estimate only observable rows and reject trajectories that leave a row unidentified."""
    if n_states < 1 or any(state < 0 or state >= n_states for state in states):
        raise ValueError("states must be in the declared state space")
    counts = np.zeros((n_states, n_states), dtype=np.int64)
    np.add.at(counts, (np.asarray(states[:-1], dtype=int), np.asarray(states[1:], dtype=int)), 1)
    totals = counts.sum(axis=1, keepdims=True)
    if np.any(totals == 0):
        raise ValueError("each state needs an observed outgoing transition")
    return np.asarray(counts / totals, dtype=np.float64)


@pytest.mark.parametrize("seed", [0, 19, 2025, 65535])
def test_seed_determinism(seed: int) -> None:
    """Bootstrap indices and weighted summaries must be stable within a seeded run."""
    population = np.linspace(0.0, 1.0, 128)
    labels = (population > 0.5).astype(np.float64)

    def bootstrap(run_seed: int) -> bytes:
        draws = []

        def weighted_mean(target: NDArray[np.float64], scores: NDArray[np.float64]) -> float:
            draws.append(scores.tobytes())
            return float(np.average(scores, weights=np.where(target == 1, 2.0, 1.0)))

        interval = bootstrap_metric_ci(
            labels, population, weighted_mean, n_rounds=64, seed=run_seed, stratified=False
        )
        assert len(draws) == 65
        return b"".join(draws) + np.asarray(interval, dtype=np.float64).tobytes()

    assert bootstrap(seed) == bootstrap(seed)
    # Independent uniform draws would collide on the first 64 indices with probability 128**-64.
    assert bootstrap(seed) != bootstrap(seed + 1)

    scaffolds = [f"group-{index // 4}" for index in range(len(population))]

    def split_signature(run_seed: int) -> tuple[bytes, ...]:
        split = scaffold_split(scaffolds, strategy="balanced_scaffold", seed=run_seed)
        assert split.scaffold_overlap == 0
        return tuple(fold.tobytes() for fold in (split.train_idx, split.valid_idx, split.test_idx))

    assert split_signature(seed) == split_signature(seed)
    # Collision probability for the test fold alone is 1 / choose(32, 4) under uniform ordering.
    assert split_signature(seed) != split_signature(seed + 1)


def test_random_scaffold_split_stationarity(rng: np.random.Generator) -> None:
    """Repeated equal-sized, whole-scaffold holdouts estimate the population label rate."""
    labels = np.repeat(np.arange(32) % 2, 4)
    scaffolds = [f"group-{index // 4}" for index in range(len(labels))]
    blocks, splits_per_block = 64, 128
    rates = np.empty(blocks * splits_per_block)
    for index, seed in enumerate(rng.integers(0, np.iinfo(np.int64).max, size=len(rates))):
        split = scaffold_split(
            scaffolds, strategy="balanced_scaffold", seed=int(seed), fractions=(0.5, 0.25, 0.25)
        )
        assert split.test_idx.size == len(labels) // 4
        assert split.scaffold_overlap == 0
        rates[index] = labels[split.test_idx].mean()
    block_means = rates.reshape(blocks, splits_per_block).mean(axis=1)

    # Hoeffding gives a false rejection probability <= 2 exp(-2 * 8192 * .035**2) < 4e-9.
    assert abs(float(rates.mean() - labels.mean())) <= 0.035
    # Hypergeometric split variance is .25 / 8 * 24 / 31. Hoeffding bounds the chance
    # the per-split variance falls below half of that by < 1e-12 (using mean error .035
    # separately). Markov bounds the chance block variance exceeds that half by 2/128.
    assert float(block_means.var()) < float(rates.var())


def test_estimated_stationary_distribution(rng: np.random.Generator) -> None:
    """A persistent two-state process detects reversed edges and biased row normalisation."""
    trajectory = [0]
    leave = (0.2, 0.4)
    for uniform in rng.random(100_000):
        state = trajectory[-1]
        trajectory.append(1 - state if uniform < leave[state] else state)
    estimated = estimate_transition_matrix(trajectory, n_states=2)
    np.testing.assert_allclose(estimated.sum(axis=1), [1.0, 1.0], rtol=0, atol=1e-12)

    stationary, *_ = np.linalg.lstsq(
        np.vstack([estimated.T - np.eye(2), np.ones(2)]), [0.0, 0.0, 1.0], rcond=None
    )
    total_variation = np.abs(stationary - np.array([2 / 3, 1 / 3])).sum() / 2
    visits = np.bincount(trajectory[:-1], minlength=2)
    # Conditional Hoeffding bounds a shortfall for either state by
    # 2 exp(-2*99999*(.2-.151)**2). For each iid departure stream, the maximal
    # Hoeffding bound (Ville's inequality) controls deviations >= .017 at any
    # count >= 15,000. The two-state, two-sided bound 4 exp(-2*15000*.017**2) < .001.
    assert np.all(visits >= 15_000)
    # Departure errors <= .017 imply TV <= .017 / (.6 - 2*.017) < .031.
    assert total_variation < 0.031


def test_transition_estimator_known_counts() -> None:
    """Exact small counts catch direction and denominator errors independently of sampling."""
    matrix = estimate_transition_matrix([0, 0, 1, 1, 1, 0, 1], n_states=2)
    np.testing.assert_allclose(matrix, [[1 / 3, 2 / 3], [1 / 3, 2 / 3]])
    with pytest.raises(ValueError, match="outgoing transition"):
        estimate_transition_matrix([0, 1], n_states=2)


@pytest.mark.parametrize("stratum", [0, 1])
def test_stratified_sampler_goodness_of_fit(stratum: int) -> None:
    """Detect a sampler that silently pools strata with different label distributions."""
    per_class, rounds = 32, 128
    classes = np.repeat([0.0, 1.0], per_class)
    row_ids = np.arange(classes.size, dtype=np.float64)
    # The stratifying labels have fixed quotas. A second label with different rates
    # in the two strata reveals biased resampling within either quota.
    secondary = np.tile(np.array([0, 0, 0, 1], dtype=np.int64), classes.size // 4)
    secondary[per_class:] = 1 - secondary[per_class:]
    sampled: list[NDArray[np.int64]] = []

    def observe(target: NDArray[np.float64], scores: NDArray[np.float64]) -> float:
        rows = scores.astype(np.int64)
        np.testing.assert_array_equal(target, classes[rows])
        selected = rows[target == stratum]
        assert selected.size == per_class
        sampled.append(secondary[selected])
        return float(scores.mean())

    bootstrap_metric_ci(classes, row_ids, observe, n_rounds=rounds, seed=2025)
    assert len(sampled) == rounds + 1
    observed = np.bincount(np.concatenate(sampled[1:]), minlength=2)
    expected = np.bincount(secondary[classes == stratum], minlength=2) * rounds
    # Independent within-stratum draws give a nominal false rejection probability
    # of 1% per stratum (at most 2% jointly) under the chi-squared approximation.
    assert float(chisquare(observed, f_exp=expected).pvalue) >= 0.01
