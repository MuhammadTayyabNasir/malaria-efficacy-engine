"""Scaffold-based splitting: the honest evaluation the proposal commits to.

A random split of a cheminformatics dataset measures almost nothing.  Public assay data
is full of congeneric series -- twenty analogues of the same core, differing by a methyl
here and a chlorine there.  Split those at random and near-identical molecules land on
both sides, so the model is scored on its ability to interpolate inside a series it has
already seen.  Reported ROC-AUC rises by roughly 0.05-0.15 and means nothing about a
new chemotype.

A Bemis-Murcko scaffold split puts every molecule sharing a core on the same side of the
boundary.  The test set then contains scaffolds the model has never seen, which is the
situation the tool will actually face.  This is why the proposal's 0.80 target is set
below several published numbers: those are mostly random-split numbers and are not
comparable.

Three strategies are provided, in increasing order of difficulty:

``scaffold``
    Deterministic, largest-group-first assignment.  The standard MoleculeNet protocol.
    Reproducible with no seed at all, which makes it the right default for a headline
    number.
``balanced_scaffold``
    Groups are shuffled under a seed before greedy assignment, so the split can be
    repeated across seeds and a variance reported.  Required for the paired statistical
    test between model families.
``stratified_scaffold``
    As above, but groups are assigned so as to minimise class-balance drift between
    folds.  Needed when the active rate is low enough that a naive split can hand the
    test fold almost no positives.
"""

from __future__ import annotations

import logging
from collections import defaultdict
from dataclasses import dataclass
from typing import Final, Literal

import numpy as np
import numpy.typing as npt
import pandas as pd

logger = logging.getLogger(__name__)

# Precise array aliases: mypy strict rejects a bare np.ndarray as an unparameterised
# generic, and the imprecision hides real shape/dtype mistakes.
FloatArray = npt.NDArray[np.float64]
IntArray = npt.NDArray[np.int64]
BoolArray = npt.NDArray[np.bool_]


SplitStrategy = Literal[
    "scaffold",
    "balanced_scaffold",
    "stratified_scaffold",
    "random",
    # Phase 2, implemented in dse.splits.grouped.  A scaffold split does not control
    # for assay provenance, and phase 2 measured an assay ICC of 0.466, so these exist
    # to separate chemistry generalisation from laboratory generalisation.
    "assay_group",
    "scaffold_assay_group",
]

DEFAULT_FRACTIONS: Final[tuple[float, float, float]] = (0.8, 0.1, 0.1)
FRACTION_TOLERANCE: Final[float] = 1e-6

#: Molecules with no ring system have an empty Murcko scaffold.  Pooling them into one
#: giant group would hand 5-10% of the data to a single fold; giving each its own group
#: lets them spread.  They are chemically unrelated to each other anyway.
ACYCLIC_SENTINEL: Final[str] = ""


@dataclass(frozen=True, slots=True)
class SplitResult:
    """Index arrays for one train/validation/test partition, plus its diagnostics."""

    train_idx: IntArray
    valid_idx: IntArray
    test_idx: IntArray
    strategy: SplitStrategy
    seed: int | None
    n_scaffolds: int
    scaffold_overlap: int

    # --- grouped-split diagnostics (phase 2) ------------------------------------
    # Defaulted so every existing caller is unaffected.  A scaffold split leaves
    # these at zero; a grouped split fills them in, and they are the numbers that
    # say whether the grouping was feasible at all.
    n_groups: int = 0
    """Number of atomic, unsplittable groups the partition was built from."""

    group_overlap: int = 0
    """Groups straddling two folds.  Zero by construction; computed, not assumed."""

    largest_group_fraction: float = 0.0
    """Share of the dataset in the single largest group.

    The binding constraint on a grouped split.  If one connected component holds, say,
    60% of the data, then no 80/10/10 partition respecting it exists and the split is
    infeasible -- which is a finding about the data, not a bug.
    """

    @property
    def grouping_is_degenerate(self) -> bool:
        """True when one group is so large that the held-out folds are only leftovers.

        A split can respect its grouping perfectly and still be uninformative.  If a
        single group holds more than half the data it must land in the training fold,
        and the test fold is then built entirely from the small groups -- which differ
        systematically from the large ones, so the score does not estimate performance
        on the dataset as a whole.

        Reported rather than raised: it is a true property of the data, and the right
        response is to say so beside the number rather than suppress either.
        """
        return self.largest_group_fraction > 0.5

    def __post_init__(self) -> None:
        sizes = [len(self.train_idx), len(self.valid_idx), len(self.test_idx)]
        if any(s < 0 for s in sizes):
            raise ValueError("fold sizes must be non-negative")
        combined = np.concatenate([self.train_idx, self.valid_idx, self.test_idx])
        if len(np.unique(combined)) != len(combined):
            raise ValueError("folds overlap: an index appears in more than one fold")

    @property
    def sizes(self) -> tuple[int, int, int]:
        return len(self.train_idx), len(self.valid_idx), len(self.test_idx)

    def class_balance(self, labels: FloatArray) -> dict[str, float]:
        """Positive rate in each fold.  A large gap means the split is unusable."""
        labels = np.asarray(labels)
        return {
            "train": float(labels[self.train_idx].mean()) if len(self.train_idx) else 0.0,
            "valid": float(labels[self.valid_idx].mean()) if len(self.valid_idx) else 0.0,
            "test": float(labels[self.test_idx].mean()) if len(self.test_idx) else 0.0,
        }


def _validate_fractions(fractions: tuple[float, float, float]) -> None:
    if len(fractions) != 3:
        raise ValueError("fractions must be a 3-tuple (train, valid, test)")
    if any(f < 0 for f in fractions):
        raise ValueError(f"fractions must be non-negative, got {fractions}")
    total = sum(fractions)
    if abs(total - 1.0) > FRACTION_TOLERANCE:
        raise ValueError(f"fractions must sum to 1.0, got {total}")


def group_by_scaffold(scaffolds: pd.Series | list[str]) -> dict[str, list[int]]:
    """Map each scaffold to the positional indices of its members.

    Acyclic molecules (empty scaffold) each become their own singleton group, keyed by
    a unique sentinel, for the reason given in the module docstring.
    """
    groups: dict[str, list[int]] = defaultdict(list)
    for i, scaffold in enumerate(scaffolds):
        key = scaffold if scaffold else f"{ACYCLIC_SENTINEL}__acyclic_{i}"
        groups[key].append(i)
    return dict(groups)


def _greedy_assign(
    ordered_groups: list[list[int]],
    fractions: tuple[float, float, float],
    n_total: int,
) -> tuple[list[int], list[int], list[int]]:
    """Assign whole groups to folds, filling train, then validation, then test.

    Greedy largest-first is the MoleculeNet convention.  It is not optimal -- bin
    packing is NP-hard -- but it is deterministic and its worst case is bounded by the
    size of the largest group, which we report.
    """
    train_cut = fractions[0] * n_total
    valid_cut = (fractions[0] + fractions[1]) * n_total

    train: list[int] = []
    valid: list[int] = []
    test: list[int] = []
    for group in ordered_groups:
        if len(train) + len(group) <= train_cut:
            train.extend(group)
        elif len(train) + len(valid) + len(group) <= valid_cut:
            valid.extend(group)
        else:
            test.extend(group)
    return train, valid, test


def scaffold_split(
    scaffolds: pd.Series | list[str],
    *,
    fractions: tuple[float, float, float] = DEFAULT_FRACTIONS,
    strategy: SplitStrategy = "scaffold",
    labels: FloatArray | pd.Series | None = None,
    seed: int | None = None,
) -> SplitResult:
    """Partition molecules into train/validation/test by scaffold.

    Raises
    ------
    ValueError
        When fractions are malformed, when the input is empty, or when
        ``stratified_scaffold`` is requested without labels.
    """
    _validate_fractions(fractions)
    scaffolds = list(scaffolds)
    n_total = len(scaffolds)
    if n_total == 0:
        raise ValueError("cannot split an empty dataset")

    if strategy == "random":
        rng = np.random.default_rng(seed)
        order = rng.permutation(n_total)
        a = int(fractions[0] * n_total)
        b = a + int(fractions[1] * n_total)
        result = SplitResult(
            train_idx=np.sort(order[:a]),
            valid_idx=np.sort(order[a:b]),
            test_idx=np.sort(order[b:]),
            strategy=strategy,
            seed=seed,
            n_scaffolds=len(set(scaffolds)),
            scaffold_overlap=-1,  # meaningless for a random split; flagged, not faked
        )
        _log_split(result, labels)
        return result

    groups = group_by_scaffold(scaffolds)
    members = list(groups.values())

    if strategy == "scaffold":
        # Deterministic: largest group first, ties broken by smallest first index.
        members.sort(key=lambda g: (-len(g), g[0]))
    elif strategy == "balanced_scaffold":
        rng = np.random.default_rng(seed)
        members.sort(key=lambda g: (-len(g), g[0]))
        # Shuffle only within equal-size bands, so the split stays scaffold-honest
        # while still varying between seeds.
        members = _shuffle_within_size_bands(members, rng)
    elif strategy == "stratified_scaffold":
        if labels is None:
            raise ValueError("stratified_scaffold requires labels")
        members = _order_for_stratification(members, np.asarray(labels), seed)
    else:
        raise ValueError(f"unknown split strategy: {strategy!r}")

    train, valid, test = _greedy_assign(members, fractions, n_total)

    result = SplitResult(
        train_idx=np.sort(np.array(train, dtype=int)),
        valid_idx=np.sort(np.array(valid, dtype=int)),
        test_idx=np.sort(np.array(test, dtype=int)),
        strategy=strategy,
        seed=seed,
        n_scaffolds=len(groups),
        scaffold_overlap=_scaffold_overlap(scaffolds, train, valid, test),
    )
    _log_split(result, labels)
    return result


def _shuffle_within_size_bands(
    members: list[list[int]], rng: np.random.Generator
) -> list[list[int]]:
    """Permute groups of equal size, preserving the largest-first ordering overall."""
    out: list[list[int]] = []
    band: list[list[int]] = []
    current_size: int | None = None
    for group in members:
        if current_size is None or len(group) == current_size:
            band.append(group)
            current_size = len(group)
            continue
        rng.shuffle(band)
        out.extend(band)
        band = [group]
        current_size = len(group)
    rng.shuffle(band)
    out.extend(band)
    return out


def _order_for_stratification(
    members: list[list[int]], labels: FloatArray, seed: int | None
) -> list[list[int]]:
    """Interleave positive-rich and positive-poor groups.

    Sorting purely by size tends to put the big, usually-inactive screening series at
    the front, starving the test fold of actives.  Alternating between the two ends of
    the positive-rate ordering spreads them.
    """
    rng = np.random.default_rng(seed)
    rates = [(float(labels[g].mean()), len(g), g) for g in members]
    rng.shuffle(rates)
    rates.sort(key=lambda t: (-t[0], -t[1]))
    ordered: list[list[int]] = []
    left, right = 0, len(rates) - 1
    while left <= right:
        ordered.append(rates[left][2])
        if left != right:
            ordered.append(rates[right][2])
        left += 1
        right -= 1
    return ordered


def _scaffold_overlap(
    scaffolds: list[str], train: list[int], valid: list[int], test: list[int]
) -> int:
    """Count scaffolds appearing in more than one fold.  Must be zero by construction.

    Computed rather than assumed, because this is the single property the whole
    evaluation rests on.  A non-zero value means the split is leaking and every number
    downstream is inflated.
    """

    def keys(idx: list[int]) -> set[str]:
        return {scaffolds[i] for i in idx if scaffolds[i]}

    train_k, valid_k, test_k = keys(train), keys(valid), keys(test)
    return len((train_k & valid_k) | (train_k & test_k) | (valid_k & test_k))


def _log_split(result: SplitResult, labels: FloatArray | pd.Series | None) -> None:
    n_train, n_valid, n_test = result.sizes
    total = max(n_train + n_valid + n_test, 1)
    logger.info(
        "%s split (seed=%s): train=%d (%.1f%%) valid=%d (%.1f%%) test=%d (%.1f%%); "
        "%d scaffolds, overlap=%d",
        result.strategy,
        result.seed,
        n_train,
        100 * n_train / total,
        n_valid,
        100 * n_valid / total,
        n_test,
        100 * n_test / total,
        result.n_scaffolds,
        result.scaffold_overlap,
    )
    if labels is not None:
        balance = result.class_balance(np.asarray(labels))
        logger.info(
            "  positive rate: train=%.3f valid=%.3f test=%.3f",
            balance["train"],
            balance["valid"],
            balance["test"],
        )
    if result.scaffold_overlap > 0:
        logger.error(
            "Scaffold leakage detected: %d scaffolds span folds. Results are invalid.",
            result.scaffold_overlap,
        )


def repeated_scaffold_splits(
    scaffolds: pd.Series | list[str],
    *,
    n_repeats: int = 5,
    base_seed: int = 42,
    fractions: tuple[float, float, float] = DEFAULT_FRACTIONS,
    labels: FloatArray | pd.Series | None = None,
) -> list[SplitResult]:
    """Generate independent scaffold splits for a variance estimate.

    One split gives one number and no error bar.  The proposal compares six model
    families; without repeats, a 0.01 ROC-AUC difference between two of them is noise
    being read as a result.
    """
    if n_repeats < 1:
        raise ValueError("n_repeats must be at least 1")
    return [
        scaffold_split(
            scaffolds,
            fractions=fractions,
            strategy="balanced_scaffold",
            labels=labels,
            seed=base_seed + i,
        )
        for i in range(n_repeats)
    ]


__all__ = [
    "ACYCLIC_SENTINEL",
    "DEFAULT_FRACTIONS",
    "SplitResult",
    "SplitStrategy",
    "group_by_scaffold",
    "repeated_scaffold_splits",
    "scaffold_split",
]
