"""Boundary cases for provenance, overlap and pairwise comparisons."""

from __future__ import annotations

import pandas as pd
import pytest

from dse.ingest.regimes import (
    Regime,
    compare_regimes,
    label_regimes,
    overlap_molecules,
    regime_summary,
    split_regimes,
)

SCREEN_ASSAY = "CHEMBL1794345"
CURATED_ASSAY = "CHEMBL999"


@pytest.mark.parametrize("column", ["document_id", "document_chembl_id"])
def test_document_identifies_new_screen_assay(column: str) -> None:
    """A fifth assay would leak into curated data if the assay list took precedence."""
    frame = pd.DataFrame(
        {
            column: ["CHEMBL1201862", "CHEMBL42", None],
            "assay_id": ["CHEMBL999999", SCREEN_ASSAY, SCREEN_ASSAY],
        },
        index=[9, 9, 2],
    )

    labels = label_regimes(frame)
    assert labels.tolist() == [Regime.SCREEN, Regime.CURATED, Regime.SCREEN]
    assert labels.index.equals(frame.index)
    assert split_regimes(frame)[Regime.CURATED][column].tolist() == ["CHEMBL42"]


@pytest.mark.parametrize("source", ["ChEMBL", "CHEMBL", " chembl "])
def test_chembl_source_accepts_case_and_whitespace(source: str) -> None:
    frame = pd.DataFrame({"assay_id": [SCREEN_ASSAY, CURATED_ASSAY], "source": source})
    assert label_regimes(frame).tolist() == [Regime.SCREEN, Regime.CURATED]


def test_unknown_has_its_own_subset_and_counts() -> None:
    """Missing, malformed or foreign provenance would contaminate the curated subset."""
    frame = pd.DataFrame(
        {
            "assay_id": [CURATED_ASSAY, None, "unidentified", SCREEN_ASSAY, " "],
            "source": ["chembl", "chembl", "chembl", "pubchem-direct", None],
            "molecule_id": ["C", "U", "U", "P", None],
        }
    )

    subsets = split_regimes(frame)
    assert subsets[Regime.CURATED].index.tolist() == [0]
    assert subsets[Regime.UNKNOWN].index.tolist() == [1, 2, 3, 4]
    assert subsets[Regime.SCREEN].empty
    assert regime_summary(frame)[Regime.UNKNOWN] == {"records": 4, "assays": 2, "molecules": 2}


def test_campaign_overrides_can_replace_either_identifier_set() -> None:
    """Replacement sets would be unusable if defaults were merged in or replaced each other."""
    frame = pd.DataFrame(
        {
            "document_id": ["CHEMBL99", "CHEMBL1201862", None, None],
            "assay_id": [None, None, "SCR-NEW", SCREEN_ASSAY],
        }
    )

    labels = label_regimes(frame, document_ids={"CHEMBL99"}, assay_ids={"SCR-NEW"})
    assert labels.tolist() == [Regime.SCREEN, Regime.CURATED, Regime.SCREEN, Regime.CURATED]
    assert label_regimes(frame, document_ids=set(), assay_ids=set()).tolist() == [
        Regime.CURATED,
        Regime.CURATED,
        Regime.UNKNOWN,
        Regime.CURATED,
    ]


def test_overlap_requires_identity_in_both_known_regimes() -> None:
    """Duplicates, unknown provenance and missing IDs would inflate a union or row count."""
    frame = pd.DataFrame(
        {
            "assay_id": [
                CURATED_ASSAY,
                SCREEN_ASSAY,
                SCREEN_ASSAY,
                CURATED_ASSAY,
                SCREEN_ASSAY,
                None,
                CURATED_ASSAY,
                SCREEN_ASSAY,
            ],
            "molecule_id": ["both", "both", "both", "curated", "screen", "curated", None, None],
        }
    )

    assert overlap_molecules(frame).tolist() == ["both"]
    assert overlap_molecules(frame.loc[frame["molecule_id"].ne("both")]).empty


@pytest.mark.parametrize(
    ("frame", "expected"),
    [
        (pd.DataFrame(), []),
        (pd.DataFrame(index=[8]), [Regime.UNKNOWN]),
        (pd.DataFrame({"assay_id": [SCREEN_ASSAY]}), [Regime.SCREEN]),
        (pd.DataFrame({"document_id": ["CHEMBL1201862"]}), [Regime.SCREEN]),
        (
            pd.DataFrame({"assay_id": [CURATED_ASSAY, SCREEN_ASSAY], "molecule_id": ["M", "M"]}),
            [Regime.CURATED, Regime.SCREEN],
        ),
        (
            pd.DataFrame(
                {
                    "assay_id": [CURATED_ASSAY, SCREEN_ASSAY],
                    "molecule_id": ["M", "M"],
                    "pchembl_value": [6.0, 5.0],
                }
            ),
            [Regime.CURATED, Regime.SCREEN],
        ),
    ],
)
def test_projections_keep_rows_without_inventing_comparisons(
    frame: pd.DataFrame, expected: list[Regime]
) -> None:
    """Empty and projected frames still account for rows without fabricating exact pairs."""
    assert label_regimes(frame).tolist() == expected
    assert list(split_regimes(frame)) == list(Regime)
    assert sum(counts["records"] for counts in regime_summary(frame).values()) == len(frame.index)
    assert overlap_molecules(frame).tolist() == (["M"] if len(expected) == 2 else [])
    assert compare_regimes(frame) == {
        "n_paired": 0,
        "mean_bias": None,
        "median_bias": None,
        "sd_difference": None,
        "fraction_over_0_3": None,
        "fraction_over_1_0": None,
        "pearson_r": None,
        "kendall_tau": None,
        "binary_agreement": None,
        "both_active": 0,
        "both_inactive": 0,
        "curated_active_screen_inactive": 0,
        "curated_inactive_screen_active": 0,
    }


def test_one_pair_has_defined_bias_but_no_sample_sd_or_correlations() -> None:
    """One molecule produces a difference, and false zero correlations would misstate it."""
    frame = pd.DataFrame(
        {
            "assay_id": [CURATED_ASSAY, SCREEN_ASSAY],
            "molecule_id": ["M", "M"],
            "standard_relation": ["=", None],
            "pchembl_value": [6.4, 6.1],
        }
    )

    result = compare_regimes(frame)
    assert result["n_paired"] == 1
    assert result["mean_bias"] == pytest.approx(0.3)
    assert result["fraction_over_0_3"] == 0.0
    assert result["sd_difference"] is None
    assert result["pearson_r"] is None
    assert result["kendall_tau"] is None
