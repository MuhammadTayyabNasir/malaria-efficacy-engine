"""Boundary tests for censored mass concentrations and their cleaning audit trail."""

from __future__ import annotations

import math

import pandas as pd
import pytest

from dse.contracts.schemas import PCHEMBL_MAX, PCHEMBL_MIN
from dse.ingest.censoring import (
    CensoredOutcome,
    bound_to_pchembl,
    classify_censored,
    derive_censored_labels,
    summarise_outcomes,
)
from dse.ingest.clean import clean_bioactivity

MASS_UNIT = "ug.mL-1"
THRESHOLD = 6.0


def test_three_micrograms_per_millilitre_at_mw_300() -> None:
    """A unit factor or molecular-weight inversion would change this 10 micromolar bound."""
    assert bound_to_pchembl(3.0, MASS_UNIT, molecular_weight=300.0) == 5.0
    verdict = classify_censored(">", 3.0, MASS_UNIT, threshold=THRESHOLD, molecular_weight=300.0)
    assert verdict.outcome is CensoredOutcome.INACTIVE
    assert verdict.pchembl_bound == 5.0


@pytest.mark.boundary
@pytest.mark.parametrize(
    ("relation", "value", "expected_bound", "expected_label"),
    [(">", 300_000.0, PCHEMBL_MIN, 0), ("<", 3e-9, PCHEMBL_MAX, 1)],
)
def test_mass_bounds_at_physical_edges_are_inclusive(
    relation: str, value: float, expected_bound: float, expected_label: int
) -> None:
    """Exclusive endpoints would discard decisive bounds in the permitted potency range."""
    verdict = classify_censored(
        relation, value, MASS_UNIT, threshold=THRESHOLD, molecular_weight=300.0
    )
    assert verdict.pchembl_bound == expected_bound
    assert verdict.label == expected_label


@pytest.mark.boundary
@pytest.mark.parametrize("weight", [None, 0.0, -300.0, math.nan, math.inf])
def test_invalid_molecular_weights_leave_mass_bounds_unconvertible(weight: float | None) -> None:
    """Missing or invalid weights could silently invent a potency or crash the conversion."""
    verdict = classify_censored(">", 3.0, MASS_UNIT, threshold=THRESHOLD, molecular_weight=weight)
    assert verdict.outcome is CensoredOutcome.UNCONVERTIBLE_UNITS
    assert verdict.pchembl_bound is None
    assert verdict.label is None


@pytest.mark.boundary
@pytest.mark.parametrize("weight", [0.0003, 3e12, 5e-324, 1e308])
def test_extreme_molecular_weights_cannot_yield_labels(weight: float) -> None:
    """A positive weight can still imply impossible potency or overflow the molar ratio."""
    verdict = classify_censored(">", 3.0, MASS_UNIT, threshold=THRESHOLD, molecular_weight=weight)
    assert verdict.outcome is CensoredOutcome.BOUND_OUT_OF_RANGE
    assert verdict.label is None


@pytest.mark.parametrize("units", ["ug well-1", "uM well-1"])
def test_per_well_values_require_assay_volume(units: str) -> None:
    """Treating an amount per well as a concentration would fabricate an assay dilution."""
    verdict = classify_censored(">", 3.0, units, threshold=THRESHOLD, molecular_weight=300.0)
    assert verdict.outcome is CensoredOutcome.UNCONVERTIBLE_UNITS
    assert verdict.pchembl_bound is None


def test_cleaning_recovers_parent_weight_bounds_and_balances_the_report() -> None:
    """Salt weights could flip labels, and recovered replicate rows could escape the audit."""
    # CI runs the suite once with the optional chemistry stack absent, to prove the
    # core still imports. These two tests call clean_bioactivity, which needs RDKit
    # to standardise and so to obtain the parent weight at all.
    pytest.importorskip("rdkit", reason="cleaning needs the chemistry stack")
    raw = pd.DataFrame(
        {
            "molecule_id": ["salt", "salt", "salt", "salt", "salt", "invalid"],
            "smiles": ["O=C([O-])c1ccccc1.[Na+]"] * 5 + ["%%%"],
            "pchembl_value": [math.nan] * 6,
            "standard_relation": [">", ">", ">", ">", "=", ">"],
            "standard_value": [0.13, 0.14, 3.0, 3.0, 0.13, 0.13],
            "standard_units": [
                MASS_UNIT,
                MASS_UNIT,
                "ug well-1",
                "uM well-1",
                MASS_UNIT,
                MASS_UNIT,
            ],
            "molecule_weight": [144.105] * 6,
        }
    )
    baseline = summarise_outcomes(derive_censored_labels(raw, threshold=THRESHOLD))
    clean, report = clean_bioactivity(raw, disease_key="malaria")

    assert report.censored_mass_bounds_recovered == 2
    assert report.censored_unconvertible_units == 3
    assert (
        baseline[str(CensoredOutcome.UNCONVERTIBLE_UNITS)] - report.censored_unconvertible_units
        == report.censored_mass_bounds_recovered
    )
    assert report.pchembl_derived_from_value == 0
    assert report.dropped_missing_potency == 1
    assert report.rows_collapsed_by_dedup == 1
    assert report.rows_unaccounted == 0
    assert len(clean) == 1
    row = clean.iloc[0]
    assert row["canonical_smiles"] == "O=C(O)c1ccccc1"
    assert row["activity_label"] == 0
    assert row["n_measurements"] == 2
    assert row["pchembl_bound"] == pytest.approx(-math.log10(0.14e-3 / 122.123), abs=1e-5)


def test_recovered_bounds_with_conflicting_labels_are_accounted_for() -> None:
    """Two opposing mass bounds can now reach deduplication and must both count as discarded."""
    # CI runs the suite once with the optional chemistry stack absent, to prove the
    # core still imports. These two tests call clean_bioactivity, which needs RDKit
    # to standardise and so to obtain the parent weight at all.
    pytest.importorskip("rdkit", reason="cleaning needs the chemistry stack")
    raw = pd.DataFrame(
        {
            "molecule_id": ["acid", "acid"],
            "smiles": ["O=C(O)c1ccccc1"] * 2,
            "pchembl_value": [math.nan, math.nan],
            "standard_relation": [">", "<"],
            "standard_value": [1.0, 0.01],
            "standard_units": [MASS_UNIT, MASS_UNIT],
        }
    )
    clean, report = clean_bioactivity(raw, disease_key="malaria")
    assert clean.empty
    assert report.censored_mass_bounds_recovered == 2
    assert report.censored_conflicting_bounds == 1
    assert report.rows_in_discarded_conflicting_groups == 2
    assert report.rows_unaccounted == 0
