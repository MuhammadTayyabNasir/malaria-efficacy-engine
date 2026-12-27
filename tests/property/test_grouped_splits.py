"""Tests for group-aware splitting.

The invariant under test is a safety property: no group may appear in two folds.  It is
asserted directly, generated against with Hypothesis, and checked on the specific graph
shapes that break naive implementations -- chains, stars, and a compound screened in
two otherwise unrelated assays.
"""

from __future__ import annotations

import numpy as np
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from dse.splits.grouped import (
    InfeasibleGroupingError,
    assay_components,
    group_overlap,
    grouped_split,
    scaffold_assay_split,
    shared_key_components,
)

pytestmark = pytest.mark.property


# --------------------------------------------------------------------------------------
# Component construction
# --------------------------------------------------------------------------------------


def test_items_sharing_a_key_join_one_component() -> None:
    labels = shared_key_components([["a"], ["a"], ["b"]])
    assert labels[0] == labels[1]
    assert labels[2] != labels[0]


def test_connectivity_is_transitive_through_a_bridge() -> None:
    """A compound in two assays merges both assays. This is the subtle case.

    Item 1 is screened in assays a and b.  Item 0 is in a only, item 2 in b only.
    Nothing links 0 and 2 directly, yet splitting them would put assay a or b on both
    sides of the boundary, so all three must share a component.
    """
    labels = shared_key_components([["a"], ["a", "b"], ["b"]])
    assert len(set(labels.tolist())) == 1


def test_a_long_chain_collapses_to_one_component() -> None:
    """Transitive closure over a path graph: the pathological case for leakage."""
    keys = [[f"k{i}", f"k{i + 1}"] for i in range(50)]
    labels = shared_key_components(keys)
    assert len(set(labels.tolist())) == 1


def test_keyless_items_are_their_own_components() -> None:
    """A compound with no recorded assay constrains nothing and must not pool."""
    labels = shared_key_components([[], [], ["a"], ["a"]])
    assert labels[0] != labels[1]
    assert labels[2] == labels[3]


def test_empty_and_none_keys_are_ignored() -> None:
    labels = shared_key_components([["", None], ["", None]])  # type: ignore[list-item]
    assert labels[0] != labels[1]


def test_component_labels_are_contiguous_from_zero() -> None:
    """Determinism: labels must not depend on dict iteration order."""
    labels = shared_key_components([["a"], ["b"], ["c"], ["a"]])
    assert sorted(set(labels.tolist())) == [0, 1, 2]


def test_assay_and_scaffold_keys_cannot_collide() -> None:
    """An assay id equal to a scaffold string must not merge the two relations."""
    labels = assay_components(["c1ccccc1", None], extra_keys=[None, "c1ccccc1"])
    assert labels[0] != labels[1]


def test_extra_keys_length_is_checked() -> None:
    with pytest.raises(ValueError, match="length"):
        assay_components(["a", "b"], extra_keys=["x"])


@given(
    assignments=st.lists(
        st.lists(st.sampled_from(["a", "b", "c", "d"]), min_size=0, max_size=3),
        min_size=1,
        max_size=40,
    )
)
def test_components_are_an_equivalence_relation(assignments: list[list[str]]) -> None:
    """Two items sharing any key must always end up with the same label."""
    labels = shared_key_components(assignments)
    for i, left in enumerate(assignments):
        for j, right in enumerate(assignments):
            if set(left) & set(right) - {""}:
                assert labels[i] == labels[j], f"items {i} and {j} share a key but differ"


# --------------------------------------------------------------------------------------
# The split invariant
# --------------------------------------------------------------------------------------


def test_no_group_straddles_a_fold() -> None:
    groups = [0, 0, 0, 1, 1, 2, 3, 4, 5, 6]
    result = grouped_split(groups, seed=1)
    folds = [result.train_idx.tolist(), result.valid_idx.tolist(), result.test_idx.tolist()]
    assert group_overlap(groups, folds) == 0
    assert result.group_overlap == 0


def test_every_item_is_placed_exactly_once() -> None:
    # 20 singletons plus three items re-joining existing groups 0, 1 and 2.
    groups = [*range(20), 0, 1, 2]
    result = grouped_split(groups, seed=7)
    combined = np.concatenate([result.train_idx, result.valid_idx, result.test_idx])
    assert sorted(combined.tolist()) == list(range(len(groups)))


@settings(max_examples=50, deadline=None)
@given(
    group_ids=st.lists(st.integers(min_value=0, max_value=9), min_size=12, max_size=80),
    seed=st.integers(min_value=0, max_value=2**16),
)
def test_grouped_split_never_leaks(group_ids: list[int], seed: int) -> None:
    """The load-bearing property, generated against rather than argued for."""
    n = len(group_ids)
    sizes = {g: group_ids.count(g) for g in set(group_ids)}
    if max(sizes.values()) > 0.8 * n:
        pytest.skip("infeasible by construction; covered by its own test")
    result = grouped_split(group_ids, seed=seed)
    folds = [result.train_idx.tolist(), result.valid_idx.tolist(), result.test_idx.tolist()]
    assert group_overlap(group_ids, folds) == 0
    combined = sorted(
        np.concatenate([result.train_idx, result.valid_idx, result.test_idx]).tolist()
    )
    assert combined == list(range(n))


def test_split_is_deterministic_for_a_seed() -> None:
    groups = [i // 3 for i in range(60)]
    first = grouped_split(groups, seed=11)
    second = grouped_split(groups, seed=11)
    assert first.train_idx.tolist() == second.train_idx.tolist()
    assert first.test_idx.tolist() == second.test_idx.tolist()


def test_different_seeds_can_differ() -> None:
    """Needed for repeated splits and the paired statistical test."""
    groups = [i // 2 for i in range(80)]
    variants = {tuple(grouped_split(groups, seed=s).test_idx.tolist()) for s in range(8)}
    assert len(variants) > 1


def test_largest_group_fraction_is_reported() -> None:
    groups = [0] * 10 + list(range(1, 11))
    result = grouped_split(groups, seed=3)
    assert result.largest_group_fraction == pytest.approx(0.5)


def test_empty_input_returns_empty_folds() -> None:
    result = grouped_split([], seed=1)
    assert result.sizes == (0, 0, 0)
    assert result.n_groups == 0


# --------------------------------------------------------------------------------------
# Infeasibility is a finding, not a crash to be papered over
# --------------------------------------------------------------------------------------


def test_an_oversized_group_raises_rather_than_leaking() -> None:
    """One component holding most of the data makes a respecting split impossible."""
    groups = [0] * 90 + list(range(1, 11))
    with pytest.raises(InfeasibleGroupingError, match="largest group holds"):
        grouped_split(groups, fractions=(0.8, 0.1, 0.1), seed=1)


def test_infeasibility_message_names_the_numbers() -> None:
    """A reader must be able to act on the error without reading the source."""
    groups = [0] * 95 + list(range(1, 6))
    with pytest.raises(InfeasibleGroupingError) as excinfo:
        grouped_split(groups, seed=1)
    message = str(excinfo.value)
    assert "95" in message
    assert "100" in message
    assert "property of the data" in message


def test_a_group_exactly_at_the_largest_quota_is_allowed() -> None:
    """Boundary: 80 items in one group with an 80% train fold is feasible."""
    groups = [0] * 80 + list(range(1, 21))
    result = grouped_split(groups, fractions=(0.8, 0.1, 0.1), seed=1)
    assert result.largest_group_fraction == pytest.approx(0.8)


# --------------------------------------------------------------------------------------
# Combined scaffold + assay control
# --------------------------------------------------------------------------------------


def test_combined_split_controls_both_relations() -> None:
    scaffolds = [f"S{i // 2}" for i in range(40)]
    assays = [f"A{i // 4}" for i in range(40)]
    result = scaffold_assay_split(scaffolds, assays, seed=5)

    folds = [result.train_idx.tolist(), result.valid_idx.tolist(), result.test_idx.tolist()]
    for name, keys in (("scaffold", scaffolds), ("assay", assays)):
        sets = [{keys[i] for i in fold} for fold in folds]
        for i, left in enumerate(sets):
            for right in sets[i + 1 :]:
                assert not (left & right), f"{name} leaked across folds"


def test_combined_split_is_stricter_than_either_alone() -> None:
    """Interleaving scaffolds and assays merges groups that each relation would keep apart.

    Four compounds, scaffolds S0,S0,S1,S1 and assays A0,A1,A1,A2.  Neither relation
    alone connects all four: scaffolds give {0,1} and {2,3}, assays give {0}, {1,2}
    and {3}.  Together they chain 0-1 (scaffold), 1-2 (assay) and 2-3 (scaffold) into
    a single component, so the combined constraint is strictly stronger than the
    stronger of the two -- it is not merely their maximum.
    """
    scaffolds = ["S0", "S0", "S1", "S1"]
    assays = ["A0", "A1", "A1", "A2"]

    combined = assay_components(assays, extra_keys=scaffolds)
    assert len(set(combined.tolist())) == 1

    assay_only = assay_components(assays)
    assert len(set(assay_only.tolist())) == 3  # only 1 and 2 share an assay

    scaffold_only = assay_components([None] * 4, extra_keys=scaffolds)
    assert len(set(scaffold_only.tolist())) == 2  # S0 and S1 stay apart

    # The combined grouping is coarser than either, which is what "stricter" means
    # for a split: fewer, larger atomic blocks and so less room to leak.
    assert len(set(combined.tolist())) < min(
        len(set(assay_only.tolist())), len(set(scaffold_only.tolist()))
    )


def test_strategy_label_is_carried_through() -> None:
    result = scaffold_assay_split(["S0", "S1"], ["A0", "A1"], seed=1)
    assert result.strategy == "scaffold_assay_group"
