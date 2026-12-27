"""Group-aware splitting: controlling for laboratory provenance, not just chemistry.

Why this module exists
----------------------
Phase 2 measured an **intraclass correlation of 0.466** for potency within assay
(``artifacts/phase2/remeasured.json``): 47% of the variance in pChEMBL is explained by
*which assay a record came from* rather than by the compound.  For reference, an ICC
above roughly 0.3 is normally treated as a serious confounder.  The ICC itself is
computed from the raw ``assay_id`` column, so it is not affected by the modal-column
defect in ``docs/AUDIT_FINDINGS.md``.

A Bemis-Murcko scaffold split does nothing about this.  It guarantees that no scaffold
appears on both sides of the boundary, which controls for chemical similarity -- and
then happily puts the same assay on both sides, so a model can score well by learning
the offset of a particular laboratory protocol and recognising which protocol a test
compound belongs to.  That is leakage of exactly the same kind as scaffold leakage,
measured in the same units, and it is invisible to a scaffold split.

The unit that cannot be split
-----------------------------
It is tempting to "group by assay".  That is not well defined: a compound is usually
screened in several assays, and an assay contains many compounds, so assays-as-groups
overlap and cannot each be assigned to one fold.

The atomic unit is the **connected component of the compound-assay bipartite graph**.
If compound *A* appears in assays 1 and 2, and compound *B* appears in assay 2, then
*A* and *B* are reachable from one another and must land in the same fold; otherwise
assay 2 straddles the boundary.  Components are computed with a union-find and are the
indivisible blocks the partition is built from.

The cost, which must be reported
--------------------------------
Connectivity is transitive, and transitive closure over a large public dataset tends to
produce one giant component.  If the largest component will not fit inside the *largest*
requested fold -- the training fold, at the default fractions -- no respecting partition
exists.  That is a property of the data, not a
failure of the code, so :class:`InfeasibleGroupingError` names the number rather than
silently falling back to a split that leaks.  :func:`grouped_split` always reports
``largest_group_fraction`` so the constraint is visible even when it is satisfied.
"""

from __future__ import annotations

import logging
from collections.abc import Iterable, Sequence
from typing import Final

import numpy as np
import numpy.typing as npt
import pandas as pd

from dse.contracts.assays import decode_assay_set
from dse.splits.scaffold import (
    DEFAULT_FRACTIONS,
    SplitResult,
    SplitStrategy,
    _validate_fractions,
)

logger = logging.getLogger(__name__)

IntArray = npt.NDArray[np.int64]

#: Multiplier on the largest requested fold, above which one group makes the split
#: infeasible.  A group that does not fit in the largest fold cannot be placed at all;
#: at 1.0 a group is refused exactly when it exceeds that fold.  Note that a group may
#: fit and still be useless: between roughly half the data and that bound the split is
#: feasible but ``grouping_is_degenerate``, which is logged as unquotable.
FEASIBILITY_MARGIN: Final[float] = 1.0


class InfeasibleGroupingError(ValueError):
    """Raised when one group is too large for any fold to hold it.

    Deliberately an error rather than a warning.  The alternative -- quietly splitting
    the group -- produces a number that looks like a grouped-split result and is not
    one, which is worse than no number at all.
    """


class _UnionFind:
    """Union-find over ``n`` items, with union by size and path halving.

    Written out rather than pulled from ``scipy.sparse.csgraph`` because the input is
    a list of key sets rather than a sparse matrix, and building the matrix would cost
    more code than this does.
    """

    __slots__ = ("_parent", "_size")

    def __init__(self, n: int) -> None:
        self._parent: list[int] = list(range(n))
        self._size: list[int] = [1] * n

    def find(self, x: int) -> int:
        parent = self._parent
        while parent[x] != x:
            parent[x] = parent[parent[x]]  # path halving
            x = parent[x]
        return x

    def union(self, a: int, b: int) -> None:
        root_a, root_b = self.find(a), self.find(b)
        if root_a == root_b:
            return
        if self._size[root_a] < self._size[root_b]:
            root_a, root_b = root_b, root_a
        self._parent[root_b] = root_a
        self._size[root_a] += self._size[root_b]


def shared_key_components(keys_per_item: Sequence[Iterable[str]]) -> IntArray:
    """Label items by connected component, joining any two that share a key.

    Parameters
    ----------
    keys_per_item:
        One iterable of keys per item, in positional order.  For an assay split the
        keys are that compound's assay identifiers; for a combined split they are its
        assay identifiers *and* its scaffold, which enforces both constraints at once.

    Returns
    -------
    An array of component labels, numbered from 0 in order of first appearance so the
    labelling is deterministic and independent of dictionary iteration order.

    Notes
    -----
    An item with no keys is its own component.  That is the right default: a compound
    with no recorded assay shares provenance with nothing, so it constrains nothing.
    """
    n = len(keys_per_item)
    union_find = _UnionFind(n)
    first_holder: dict[str, int] = {}
    for position, keys in enumerate(keys_per_item):
        for key in keys:
            if key is None or key == "":
                continue
            held_by = first_holder.get(key)
            if held_by is None:
                first_holder[key] = position
            else:
                union_find.union(held_by, position)

    labels = np.empty(n, dtype=np.int64)
    canonical: dict[int, int] = {}
    for position in range(n):
        root = union_find.find(position)
        if root not in canonical:
            canonical[root] = len(canonical)
        labels[position] = canonical[root]
    return labels


def assay_components(
    assay_ids: pd.Series | Sequence[object],
    *,
    extra_keys: pd.Series | Sequence[str | None] | None = None,
) -> IntArray:
    """Component labels from the **full assay footprint** of each compound.

    Each item is every assay that compound was seen in: the clean table's
    ``assay_ids`` column (sorted and ``|``-joined; see :mod:`dse.contracts.assays`),
    or any collection of identifiers.  A bare identifier is accepted and treated as a
    footprint of one, so callers holding a single-assay column still work -- but see
    below for why that is not the same split.

    Passing one assay per compound is not a weaker version of this; it is a different
    and wrong grouping.  If compounds *A*, *B* and *C* were each seen in assay *X*
    plus one assay of their own, their footprints make them one component, while their
    modal identifiers make them three -- so *X* straddles the fold boundary and the
    leak this module exists to prevent happens anyway.  Worse, it happens invisibly:
    :func:`group_overlap` compares component labels and whole components are placed
    atomically, so it returns zero either way and cannot detect it.  The reproduction
    is in ``docs/AUDIT_FINDINGS.md``.

    ``extra_keys`` adds a second relation to the same graph -- pass scaffolds to get a
    split that controls for chemistry *and* provenance simultaneously.  The keys are
    namespaced before being unioned, so an assay called ``"c1ccccc1"`` cannot collide
    with a scaffold of the same string.
    """
    assays = list(assay_ids)
    extras = list(extra_keys) if extra_keys is not None else [None] * len(assays)
    if len(extras) != len(assays):
        raise ValueError(
            f"extra_keys has length {len(extras)} but assay_ids has length {len(assays)}"
        )

    keys_per_item: list[list[str]] = []
    for footprint, extra in zip(assays, extras, strict=True):
        keys: list[str] = [f"assay:{assay}" for assay in decode_assay_set(footprint)]
        if extra is not None and not pd.isna(extra) and str(extra) != "":
            keys.append(f"group:{extra}")
        keys_per_item.append(keys)
    return shared_key_components(keys_per_item)


def group_overlap(groups: Sequence[int], folds: Sequence[Sequence[int]]) -> int:
    """Count groups appearing in more than one fold.

    Zero by construction, and therefore exactly the thing to verify rather than trust.
    The scaffold module checks its own invariant the same way and for the same reason.
    """
    seen: list[set[int]] = [{groups[i] for i in fold} for fold in folds]
    overlapping: set[int] = set()
    for i, left in enumerate(seen):
        for right in seen[i + 1 :]:
            overlapping |= left & right
    return len(overlapping)


def grouped_split(
    groups: pd.Series | Sequence[int] | IntArray,
    *,
    fractions: tuple[float, float, float] = DEFAULT_FRACTIONS,
    seed: int | None = 42,
    strategy: SplitStrategy = "assay_group",
    labels: pd.Series | Sequence[float] | None = None,
) -> SplitResult:
    """Partition items by whole group, never splitting one.

    Groups are placed largest-first into whichever fold is furthest below its quota.
    That is a better fit here than the scaffold module's fill-train-then-spill, because
    assay components have a much heavier size tail than scaffolds: a single component
    can be larger than the test quota, and a fill-first rule would push every large
    component into train and leave the test fold made entirely of singletons.

    ``seed`` shuffles only *within* equal-size runs, so the result is deterministic for
    a given seed and the strategy can still be repeated across seeds for a paired test.
    """
    _validate_fractions(fractions)
    group_array = np.asarray(list(groups), dtype=np.int64)
    n_total = len(group_array)
    if n_total == 0:
        empty = np.array([], dtype=np.int64)
        return SplitResult(
            train_idx=empty,
            valid_idx=empty,
            test_idx=empty,
            strategy=strategy,
            seed=seed,
            n_scaffolds=0,
            scaffold_overlap=0,
            n_groups=0,
            group_overlap=0,
            largest_group_fraction=0.0,
        )

    members: dict[int, list[int]] = {}
    for position, label in enumerate(group_array):
        members.setdefault(int(label), []).append(position)

    sizes = {label: len(idx) for label, idx in members.items()}
    largest = max(sizes.values())
    largest_fraction = largest / n_total

    # A group bigger than the largest requested fold cannot be placed at all.
    biggest_fold = max(fractions) * n_total
    if largest > biggest_fold * FEASIBILITY_MARGIN:
        raise InfeasibleGroupingError(
            f"the largest group holds {largest} of {n_total} items "
            f"({largest_fraction:.1%}), which exceeds the largest requested fold "
            f"({biggest_fold:.0f} items at fractions {fractions}). No partition "
            "respecting this grouping exists. This is a property of the data: the "
            "compound-assay graph is too connected to split. Report it rather than "
            "working around it."
        )

    ordered = _order_groups(members, seed=seed)

    quotas = [f * n_total for f in fractions]
    folds: list[list[int]] = [[], [], []]
    for label in ordered:
        group = members[label]
        # Place where the shortfall against quota is greatest; ties break toward the
        # earlier fold, which keeps the result deterministic.
        deficits = [quotas[k] - len(folds[k]) for k in range(3)]
        target = max(range(3), key=lambda k: (deficits[k], -k))
        folds[target].extend(group)

    overlap = group_overlap(group_array.tolist(), folds)
    if overlap:  # pragma: no cover - defensive; whole groups are placed atomically
        raise AssertionError(f"grouped split leaked {overlap} groups across folds")

    result = SplitResult(
        train_idx=np.asarray(sorted(folds[0]), dtype=np.int64),
        valid_idx=np.asarray(sorted(folds[1]), dtype=np.int64),
        test_idx=np.asarray(sorted(folds[2]), dtype=np.int64),
        strategy=strategy,
        seed=seed,
        n_scaffolds=len(members),
        scaffold_overlap=0,
        n_groups=len(members),
        group_overlap=overlap,
        largest_group_fraction=largest_fraction,
    )
    _log_grouped(result, labels)
    return result


def _order_groups(members: dict[int, list[int]], *, seed: int | None) -> list[int]:
    """Groups largest-first, shuffled within equal-size runs when a seed is given."""
    labels = sorted(members, key=lambda label: (-len(members[label]), label))
    if seed is None:
        return labels

    rng = np.random.default_rng(seed)
    ordered: list[int] = []
    run: list[int] = []
    run_size: int | None = None
    for label in labels:
        size = len(members[label])
        if size != run_size:
            if run:
                rng.shuffle(run)
                ordered.extend(run)
            run, run_size = [label], size
        else:
            run.append(label)
    if run:
        rng.shuffle(run)
        ordered.extend(run)
    return ordered


def _log_grouped(result: SplitResult, labels: pd.Series | Sequence[float] | None) -> None:
    n_train, n_valid, n_test = result.sizes
    total = max(n_train + n_valid + n_test, 1)
    logger.info(
        "%s split: %d/%d/%d (%.0f/%.0f/%.0f%%) over %d groups; "
        "largest group %.1f%% of data; group overlap %d",
        result.strategy,
        n_train,
        n_valid,
        n_test,
        100 * n_train / total,
        100 * n_valid / total,
        100 * n_test / total,
        result.n_groups,
        100 * result.largest_group_fraction,
        result.group_overlap,
    )
    if result.grouping_is_degenerate:
        logger.warning(
            "  %s is DEGENERATE: one group holds %.1f%% of the data, so it occupies the "
            "training fold and the held-out folds contain only small groups. The score "
            "does not estimate performance on the whole dataset and must not be quoted "
            "as a headline.",
            result.strategy,
            100 * result.largest_group_fraction,
        )
    if labels is not None:
        balance = result.class_balance(np.asarray(labels, dtype=float))
        logger.info("  positive rate train/valid/test: %s", balance)


def assay_overlap(
    footprints: pd.Series | Sequence[object], folds: Sequence[Sequence[int]]
) -> set[str]:
    """Assay identifiers that appear in more than one fold, read from the footprints.

    The check :func:`group_overlap` cannot perform.  That one compares component labels,
    and whole components are placed atomically by the partitioner, so it is zero for any
    labelling whatsoever -- including a labelling built from the wrong column.  This
    decodes the raw identifiers instead and asks the question the evaluation actually
    rests on.  ``folds`` holds positional indices into ``footprints``.
    """
    values = list(footprints)
    per_fold = [{a for i in fold for a in decode_assay_set(values[i])} for fold in folds]
    leaked: set[str] = set()
    for i, left in enumerate(per_fold):
        for right in per_fold[i + 1 :]:
            leaked |= left & right
    return leaked


def _verify_assay_disjoint(footprints: pd.Series | Sequence[object], result: SplitResult) -> None:
    """Re-verify the assay invariant from the raw identifiers, independently.

    The scaffold variant has always re-checked scaffolds from their raw strings because
    "this is the property the evaluation rests on, so it is measured".  The assay
    invariant had no such check, and that is the one that failed; this closes the gap.
    """
    folds = [result.train_idx.tolist(), result.valid_idx.tolist(), result.test_idx.tolist()]
    leaked = assay_overlap(footprints, folds)
    if leaked:  # pragma: no cover - defensive
        raise AssertionError(
            f"{result.strategy} leaked {len(leaked)} assays across folds: "
            f"{sorted(leaked)[:5]}. The partition is not assay-disjoint and its score "
            "must not be reported as one."
        )


def assay_split(
    footprints: pd.Series | Sequence[object],
    *,
    fractions: tuple[float, float, float] = DEFAULT_FRACTIONS,
    seed: int | None = 42,
    labels: pd.Series | Sequence[float] | None = None,
    **kwargs: object,
) -> SplitResult:
    """Split by assay provenance, then verify the result against the raw identifiers.

    The supported entry point for an assay-grouped split.  Composing
    :func:`assay_components` with :func:`grouped_split` by hand gives the same partition
    but skips the verification, which is how a grouping built from the wrong column went
    unnoticed through a full phase of results.
    """
    components = assay_components(footprints)
    result = grouped_split(
        components,
        fractions=fractions,
        seed=seed,
        strategy="assay_group",
        labels=labels,
        **kwargs,
    )
    _verify_assay_disjoint(footprints, result)
    return result


def scaffold_assay_split(
    scaffolds: pd.Series | Sequence[str],
    assay_ids: pd.Series | Sequence[object],
    *,
    fractions: tuple[float, float, float] = DEFAULT_FRACTIONS,
    seed: int | None = 42,
    labels: pd.Series | Sequence[float] | None = None,
) -> SplitResult:
    """Split controlling for scaffold **and** assay at once.

    The strictest evaluation available here, and the one whose number is comparable to
    deployment: a test compound shares neither a chemical core nor a laboratory
    protocol with anything the model trained on.

    Expect this to be infeasible on strongly connected data, and expect that to be
    informative.  :class:`InfeasibleGroupingError` carries the component size that made
    it so.
    """
    components = assay_components(assay_ids, extra_keys=scaffolds)
    result = grouped_split(
        components,
        fractions=fractions,
        seed=seed,
        strategy="scaffold_assay_group",
        labels=labels,
    )
    # Re-verify the scaffold invariant independently: the component construction should
    # imply it, but this is the property the evaluation rests on, so it is measured.
    scaffold_list = [str(s) for s in scaffolds]
    folds = [result.train_idx.tolist(), result.valid_idx.tolist(), result.test_idx.tolist()]
    scaffold_sets = [{scaffold_list[i] for i in fold if scaffold_list[i]} for fold in folds]
    leaked: set[str] = set()
    for i, left in enumerate(scaffold_sets):
        for right in scaffold_sets[i + 1 :]:
            leaked |= left & right
    if leaked:  # pragma: no cover - defensive
        raise AssertionError(f"scaffold_assay_split leaked {len(leaked)} scaffolds across folds")
    # The assay invariant gets the same independent re-check, for the same reason.
    _verify_assay_disjoint(assay_ids, result)
    return result


__all__ = [
    "FEASIBILITY_MARGIN",
    "InfeasibleGroupingError",
    "assay_components",
    "assay_overlap",
    "assay_split",
    "group_overlap",
    "grouped_split",
    "scaffold_assay_split",
    "shared_key_components",
]
