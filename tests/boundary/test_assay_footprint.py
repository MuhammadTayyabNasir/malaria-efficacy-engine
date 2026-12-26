"""The assay footprint: the column the grouped split is actually defined on.

These are regression tests for the defect recorded in ``docs/AUDIT_FINDINGS.md``.
The clean table used to keep only a modal ``primary_assay_id`` and a count, and the
assay-grouped splitter grouped on the mode -- so an assay shared by compounds whose
modes differ appeared on both sides of the fold boundary while every diagnostic
reported a clean split.  The decisive test is
:func:`test_a_shared_assay_joins_compounds_whose_modal_assays_differ`: it fails on the
old grouping and is the property the evaluation rests on.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from dse.contracts.assays import (
    ASSAY_SEPARATOR,
    AssaySeparatorError,
    decode_assay_set,
    encode_assay_set,
)
from dse.pipeline.registry import default_registry
from dse.splits.grouped import assay_components, group_overlap, grouped_split

# --- the encoding -------------------------------------------------------------


def test_the_encoding_is_canonical_and_de_duplicated() -> None:
    """Two compounds seen in the same assays must encode identically."""
    assert encode_assay_set(["A2", "A1", "A2"]) == f"A1{ASSAY_SEPARATOR}A2"
    assert encode_assay_set(["A1", "A2"]) == encode_assay_set(["A2", "A1"])


@pytest.mark.parametrize("empty", [[], [None], [""], ["  "], [np.nan], [float("nan")]])
def test_nothing_usable_encodes_as_null_rather_than_an_empty_group(
    empty: list[object],
) -> None:
    """A compound with no recorded assay is a singleton, not a member of a shared group."""
    assert encode_assay_set(empty) is None


@pytest.mark.parametrize(
    ("stored", "expected"),
    [
        (None, []),
        (float("nan"), []),
        ("", []),
        ("A1", ["A1"]),
        (f"A1{ASSAY_SEPARATOR}A2", ["A1", "A2"]),
        (["A1", "A2"], ["A1", "A2"]),
    ],
)
def test_decoding_accepts_every_shape_the_column_can_hold(
    stored: object, expected: list[str]
) -> None:
    assert decode_assay_set(stored) == expected


def test_a_separator_inside_an_identifier_is_refused_not_mangled() -> None:
    """Splitting a mangled identifier would silently reintroduce the leak."""
    with pytest.raises(AssaySeparatorError, match="reserved separator"):
        encode_assay_set([f"A1{ASSAY_SEPARATOR}A2"])


# --- the grouping ---------------------------------------------------------------


def test_a_shared_assay_joins_compounds_whose_modal_assays_differ() -> None:
    """The defect, stated as a property.

    Compounds A, B and C were each seen in assay X plus one assay of their own.  Their
    modes are P, Q and R, so a split grouped on the mode makes three groups and puts X
    on both sides of the boundary.  Their footprints make one group, which is correct.
    """
    footprints = ["P|X", "Q|X", "R|X"]
    modal = ["P", "Q", "R"]

    assert assay_components(footprints).tolist() == [0, 0, 0]
    assert sorted(set(assay_components(modal).tolist())) == [0, 1, 2]


def test_group_overlap_cannot_see_the_defect_so_the_footprint_must_be_checked() -> None:
    """Why the bug survived every diagnostic in the repository.

    ``group_overlap`` compares *component labels*, and whole components are placed
    atomically by construction, so it returns zero whatever the labels mean.  Checked
    here so nobody reaches for it as evidence that a split is assay-disjoint.
    """
    modal = ["P", "Q", "R"]
    folds = [[0], [1], [2]]
    assert group_overlap(assay_components(modal).tolist(), folds) == 0

    # The real question, asked directly: is any assay present in more than one fold?
    footprints = ["P|X", "Q|X", "R|X"]
    per_fold = [{a for i in fold for a in decode_assay_set(footprints[i])} for fold in folds]
    leaked = {
        a for i, left in enumerate(per_fold) for right in per_fold[i + 1 :] for a in left & right
    }
    assert leaked == {"X"}


def test_an_assay_grouped_split_holds_every_assay_out_of_the_other_folds() -> None:
    """The invariant the reported assay-grouped score claims, verified on assays."""
    footprints = [f"A{i // 2}" for i in range(20)]
    footprints[7] = "A0|A3"  # one compound bridges two assays
    components = assay_components(footprints)
    result = grouped_split(components, fractions=(0.5, 0.25, 0.25), seed=42)

    folds = [result.train_idx.tolist(), result.valid_idx.tolist(), result.test_idx.tolist()]
    per_fold = [{a for i in fold for a in decode_assay_set(footprints[i])} for fold in folds]
    for i, left in enumerate(per_fold):
        for right in per_fold[i + 1 :]:
            assert not (left & right), "an assay appears in two folds"
    assert sum(result.sizes) == len(footprints)


def test_bridged_compounds_share_a_fold() -> None:
    """A0 and A3 are joined through one compound, so all of them move together."""
    footprints = ["A0", "A0|A3", "A3", "A9"]
    components = assay_components(footprints)
    assert components[0] == components[1] == components[2]
    assert components[3] != components[0]


# --- the wiring -----------------------------------------------------------------


def test_the_assay_splitters_refuse_a_table_without_the_footprint() -> None:
    """Falling back to the modal column is what produced an invalid number quietly."""
    pytest.importorskip("rdkit", reason="the scaffold variant needs RDKit")
    frame = pd.DataFrame(
        {
            "canonical_smiles": ["c1ccccc1", "CCO", "CCN", "CCC"],
            "activity_label": [0, 1, 0, 1],
            "primary_assay_id": ["a", "a", "b", "b"],
        }
    )
    for name in ("assay_group", "scaffold_assay_group"):
        splitter = default_registry.get("splitter", name)
        with pytest.raises(KeyError, match="assay_ids"):
            splitter(frame, (0.5, 0.25, 0.25), 42, {})


def test_the_assay_splitters_group_on_the_footprint() -> None:
    """End to end through the registry: the bridge decides the partition."""
    footprints = [f"A{i // 2}" for i in range(24)]
    footprints[1] = "A0|A5"  # row 1 bridges A0 and A5
    frame = pd.DataFrame(
        {
            "canonical_smiles": ["CCO"] * len(footprints),
            "activity_label": [i % 2 for i in range(len(footprints))],
            "assay_ids": footprints,
        }
    )
    result = default_registry.get("splitter", "assay_group")(frame, (0.5, 0.25, 0.25), 42, {})

    placement: dict[int, str] = {}
    for fold_name, idx in (
        ("train", result.train_idx),
        ("valid", result.valid_idx),
        ("test", result.test_idx),
    ):
        for i in idx.tolist():
            placement[i] = fold_name
    # Rows 0, 1 (A0) and 10, 11 (A5) are one component and must share a fold.
    assert placement[0] == placement[1] == placement[10] == placement[11]


# --- the cluster bootstrap --------------------------------------------------------


def test_the_cluster_bootstrap_clusters_on_components_not_on_the_string() -> None:
    """Intervals must treat a bridged pair as one cluster, not two.

    Factorising the footprint column would make ``"P|X"`` and ``"Q|X"`` distinct
    clusters and resample them independently, which is the assumption the assay ICC of
    0.466 rules out.  The published phase-3 intervals used ``primary_assay_id`` and so
    inherit this; ``docs/AUDIT_FINDINGS.md`` records that.
    """
    from dse.pipeline.runner import _bootstrap_clusters

    frame = pd.DataFrame({"assay_ids": ["P|X", "Q|X", "R"], "other": ["u", "v", "v"]})

    clusters = _bootstrap_clusters(frame, "assay_ids")
    assert clusters[0] == clusters[1]
    assert clusters[2] != clusters[0]

    # Any other column is a plain label and is still factorised.
    plain = _bootstrap_clusters(frame, "other")
    assert plain[1] == plain[2]
    assert plain[0] != plain[1]


def test_rows_with_no_cluster_label_stay_distinct_singletons() -> None:
    """A missing identifier must not merge unrelated rows into one giant cluster."""
    from dse.pipeline.runner import _bootstrap_clusters

    frame = pd.DataFrame({"assay_ids": [None, None, "A"], "other": [None, None, "A"]})
    for column in ("assay_ids", "other"):
        clusters = _bootstrap_clusters(frame, column)
        assert len(set(clusters.tolist())) == 3, column


# --- hardening found by independent review ----------------------------------------


@pytest.mark.parametrize("dtype", ["object", "string"])
def test_a_nullable_dtype_does_not_fabricate_one_giant_component(dtype: str) -> None:
    """``pd.NA`` must not stringify into a shared assay called "<NA>".

    ``pd.isna`` is the only reliable test: pandas has several missing markers and two of
    them are neither None, float nor str, so a bare ``str()`` fallback turns every
    provenance-less compound into one component. One ``astype("string")`` upstream, or a
    CSV round-trip, is enough to produce them.
    """
    footprints = pd.Series(["A", "B", None, None], dtype=dtype)
    components = assay_components(footprints)
    assert len(set(components.tolist())) == 4, "rows with no provenance were merged"


def test_an_assay_genuinely_named_nan_survives() -> None:
    """Recognising missing markers properly means the string "nan" is a real name."""
    assert encode_assay_set(["nan"]) == "nan"
    assert decode_assay_set("nan") == ["nan"]
    assert assay_components(["nan", "nan", "other"]).tolist() == [0, 0, 1]


def test_assay_overlap_reports_the_leak_group_overlap_cannot_see() -> None:
    """The check that reads raw identifiers instead of the labels it just produced."""
    from dse.splits.grouped import assay_overlap

    footprints = ["P|X", "Q|X", "R"]
    assert assay_overlap(footprints, [[0], [1], [2]]) == {"X"}
    assert assay_overlap(footprints, [[0, 1], [2], []]) == set()


def test_assay_split_verifies_its_own_result() -> None:
    """The supported entry point partitions and then re-checks the raw assays."""
    from dse.splits.grouped import assay_split

    footprints = [f"A{i // 2}" for i in range(20)]
    footprints[7] = "A0|A3"
    result = assay_split(footprints, fractions=(0.5, 0.25, 0.25), seed=42)
    folds = [result.train_idx.tolist(), result.valid_idx.tolist(), result.test_idx.tolist()]
    from dse.splits.grouped import assay_overlap

    assert assay_overlap(footprints, folds) == set()
    assert result.strategy == "assay_group"


def test_a_collapsed_footprint_column_is_refused_even_though_its_shape_is_legal() -> None:
    """n_assays contradicting the footprint proves the set was collapsed upstream.

    Shape alone cannot distinguish a genuine one-assay-per-compound dataset from a modal
    column, but the count can, and it does so without false positives.
    """
    frame = pd.DataFrame(
        {
            "canonical_smiles": ["CCO"] * 4,
            "activity_label": [0, 1, 0, 1],
            "assay_ids": ["a", "a", "b", "b"],
            "n_assays": [2, 1, 3, 1],
        }
    )
    with pytest.raises(ValueError, match="collapsed upstream"):
        default_registry.get("splitter", "assay_group")(frame, (0.5, 0.25, 0.25), 42, {})


def test_genuinely_single_assay_data_is_not_refused() -> None:
    """The same guard must stay silent when every compound really has one assay."""
    footprints = [f"A{i // 2}" for i in range(20)]
    frame = pd.DataFrame(
        {
            "canonical_smiles": ["CCO"] * 20,
            "activity_label": [i % 2 for i in range(20)],
            "assay_ids": footprints,
            "n_assays": [1] * 20,
        }
    )
    result = default_registry.get("splitter", "assay_group")(frame, (0.5, 0.25, 0.25), 42, {})
    assert sum(result.sizes) == 20
