"""Exercise the regime split and comparison on assay-level contract rows."""

from __future__ import annotations

from datetime import UTC, datetime
from math import sqrt

import pandas as pd
import pytest

from dse.contracts.schemas import RawBioactivitySchema
from dse.ingest.regimes import (
    Regime,
    compare_regimes,
    overlap_molecules,
    regime_summary,
    split_regimes,
)

pytestmark = pytest.mark.integration


def test_raw_contract_split_and_hand_calculated_agreement() -> None:
    """Pooling, mean replicates or skipped potency recovery would change the paired results."""
    curated, screen = "CHEMBL999", "CHEMBL1794580"
    rows = [
        ("A", curated, "=", 4.0, None),
        ("A", screen, "=", 4.0, None),
        ("B", curated, "=", 5.5, None),
        ("B", curated, "=", 6.0, None),
        ("B", curated, "=", 10.0, None),
        ("B", curated, ">", 10.0, None),
        ("B", screen, None, 5.5, None),
        ("C", curated, "=", 7.0, None),
        ("C", screen, "=", 4.5, None),
        ("D", curated, "=", 8.0, None),
        ("D", screen, "=", None, 10**-0.5),  # 9 - log10(nM) = 9.5
        ("E", curated, "=", 8.0, None),
        ("E", screen, "<", 5.0, None),  # overlapping, but no exact screen point
        ("F", screen, "=", 4.0, None),
        ("G", curated, "~", 8.0, None),
        ("G", screen, "=", 4.0, None),
        ("G", None, "=", 8.0, None),
    ]
    raw = pd.DataFrame(
        rows,
        columns=["molecule_id", "assay_id", "standard_relation", "pchembl_value", "standard_value"],
    ).assign(
        source="chembl",
        source_record_id=[f"R{i}" for i in range(len(rows))],
        smiles=None,
        target_organism="Plasmodium falciparum",
        standard_type="Potency",
        standard_units="nM",
        retrieved_at=datetime(2026, 1, 1, tzinfo=UTC),
    )
    frame = RawBioactivitySchema.validate(raw)

    subsets = split_regimes(frame)
    partition = pd.concat(subsets.values()).sort_index()
    pd.testing.assert_frame_equal(partition, frame)
    assert regime_summary(frame) == {
        Regime.CURATED: {"records": 9, "assays": 1, "molecules": 6},
        Regime.SCREEN: {"records": 7, "assays": 1, "molecules": 7},
        Regime.UNKNOWN: {"records": 1, "assays": 0, "molecules": 1},
    }
    assert set(overlap_molecules(frame)) == {"A", "B", "C", "D", "E", "G"}

    # A-D medians are [4, 6, 7, 8] and [4, 5.5, 4.5, 9.5].
    # Differences [0, .5, 2.5, -1.5] sum to 1.5 and have squared sum 8.75.
    # The sample variance is (8.75 - 4 * .375**2) / 3 = 131 / 48.
    # Doubling screen values gives integer Pearson sums: n=4, sum(x)=25,
    # sum(2y)=47, sum(x*2y)=313, sum(x*x)=165, sum((2y)**2)=627.
    # Kendall has five concordant pairs and one discordant pair, with no ties.
    result = compare_regimes(frame)
    assert result["n_paired"] == 4
    assert result["mean_bias"] == 0.375
    assert result["median_bias"] == 0.25
    assert result["sd_difference"] == pytest.approx(sqrt(131 / 48))
    assert result["fraction_over_0_3"] == 3 / 4
    assert result["fraction_over_1_0"] == 2 / 4
    assert result["pearson_r"] == pytest.approx(77 / sqrt(35 * 299))
    assert result["kendall_tau"] == pytest.approx(2 / 3)
    assert result["binary_agreement"] == 2 / 4
    assert result["both_active"] == 1
    assert result["both_inactive"] == 1
    assert result["curated_active_screen_inactive"] == 2
    assert result["curated_inactive_screen_active"] == 0
    assert compare_regimes(frame, threshold=7.0)["binary_agreement"] == 3 / 4
