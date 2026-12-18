"""Tests for recovering exact potencies that ChEMBL left un-converted.

This is the largest single data recovery in the project: 306,889 of 410,250 records on
the full *P. falciparum* pull carry an exact nanomolar ``standard_value`` with no
``pchembl_value``, because ChEMBL does not populate that field for most
high-throughput ``Potency`` readouts.  Phase 1 filtered on the field being present and
so discarded 75% of the data -- the 10.9%-active part of it.

The safety property is that the derivation must never disagree with ChEMBL where
ChEMBL has an opinion, and must never invent a value where none is computable.
"""

from __future__ import annotations

import math

import numpy as np
import pandas as pd
import pytest
from hypothesis import given
from hypothesis import strategies as st

from dse.contracts.schemas import PCHEMBL_MAX, PCHEMBL_MIN
from dse.ingest.censoring import derive_exact_pchembl


def _frame(rows: list[dict[str, object]]) -> pd.DataFrame:
    defaults: dict[str, object] = {
        "pchembl_value": None,
        "standard_relation": "=",
        "standard_value": None,
        "standard_units": "nM",
    }
    return pd.DataFrame([{**defaults, **row} for row in rows])


# --------------------------------------------------------------------------------------
# Agreement with ChEMBL's own arithmetic
# --------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("value", "units", "expected"),
    [
        (1.0, "nM", 9.0),
        (10.0, "nM", 8.0),
        (100.0, "nM", 7.0),
        (1_000.0, "nM", 6.0),
        (10_000.0, "nM", 5.0),
        (1.0, "uM", 6.0),
        (1.0, "mM", 3.0),
    ],
)
def test_derivation_is_minus_log10_molar(value: float, units: str, expected: float) -> None:
    derived = derive_exact_pchembl(_frame([{"standard_value": value, "standard_units": units}]))
    assert derived.iloc[0] == pytest.approx(expected, abs=1e-12)


@pytest.mark.property
@given(
    pchembl=st.floats(min_value=1.0, max_value=13.0, allow_nan=False),
)
def test_derivation_round_trips_a_chembl_style_value(pchembl: float) -> None:
    """Start from a pChEMBL, express it as nM, and recover it.

    This is the same identity validated empirically against the real ChEMBL column,
    where the maximum absolute disagreement over 81,387 records was 0.0055 -- purely
    ChEMBL's two-decimal rounding.
    """
    nanomolar = 10.0 ** (9.0 - pchembl)
    derived = derive_exact_pchembl(_frame([{"standard_value": nanomolar}]))
    assert derived.iloc[0] == pytest.approx(pchembl, abs=1e-9)


def test_chembl_value_always_wins() -> None:
    """Where ChEMBL supplied a value we must not second-guess it, even if we disagree.

    The row below is deliberately inconsistent: 1 nM implies pChEMBL 9, but ChEMBL says
    5.0.  The derivation must stay out of it, because overriding the source would make
    our numbers unreproducible against ChEMBL.
    """
    derived = derive_exact_pchembl(
        _frame([{"pchembl_value": 5.0, "standard_value": 1.0, "standard_units": "nM"}])
    )
    assert math.isnan(derived.iloc[0])


# --------------------------------------------------------------------------------------
# Only exact relations, only convertible units
# --------------------------------------------------------------------------------------


def test_null_relation_counts_as_exact() -> None:
    """ChEMBL leaves the relation null on the bulk of its HTS Potency records.

    Treating null as "unknown and therefore skip" would have discarded 306,889 rows --
    the whole point of this function.  In ChEMBL's schema a null relation is exact.
    """
    derived = derive_exact_pchembl(_frame([{"standard_relation": None, "standard_value": 1_000.0}]))
    assert derived.iloc[0] == pytest.approx(6.0)


@pytest.mark.parametrize("relation", [">", "<", ">=", "<=", "~", ">>", "<<"])
def test_bounded_and_approximate_relations_are_refused(relation: str) -> None:
    """A bound is not a point value; it belongs to the censoring path, not this one."""
    derived = derive_exact_pchembl(
        _frame([{"standard_relation": relation, "standard_value": 1_000.0}])
    )
    assert math.isnan(derived.iloc[0])


@pytest.mark.parametrize("units", ["ug.mL-1", "ug well-1", "uM well-1", "%", None, ""])
def test_non_molar_units_yield_nothing(units: str | None) -> None:
    """Converting mass or per-well units needs information we do not have here."""
    derived = derive_exact_pchembl(_frame([{"standard_value": 10.0, "standard_units": units}]))
    assert math.isnan(derived.iloc[0])


@pytest.mark.parametrize("value", [0.0, -5.0, None, float("nan"), float("inf")])
def test_unloggable_values_yield_nothing(value: float | None) -> None:
    derived = derive_exact_pchembl(_frame([{"standard_value": value}]))
    assert math.isnan(derived.iloc[0])


# --------------------------------------------------------------------------------------
# Physical window
# --------------------------------------------------------------------------------------


@pytest.mark.boundary
@pytest.mark.parametrize(
    ("value", "units", "kept"),
    [
        (1.0, "M", True),  # pChEMBL 0.0, the minimum
        (10.0, "M", False),  # pChEMBL -1.0, below it
        (0.01, "pM", True),  # pChEMBL 14.0, the maximum
        (0.001, "pM", False),  # pChEMBL 15.0, above it
    ],
)
def test_bounds_of_the_physical_window(value: float, units: str, kept: bool) -> None:
    derived = derive_exact_pchembl(_frame([{"standard_value": value, "standard_units": units}]))
    assert (not math.isnan(derived.iloc[0])) is kept


@pytest.mark.property
@given(
    exponent=st.floats(min_value=-12.0, max_value=6.0, allow_nan=False),
    unit=st.sampled_from(["M", "mM", "uM", "nM", "pM"]),
)
def test_every_derived_value_is_inside_the_window(exponent: float, unit: str) -> None:
    """Nothing physically impossible may reach the clean table."""
    derived = derive_exact_pchembl(
        _frame([{"standard_value": 10.0**exponent, "standard_units": unit}])
    )
    result = derived.iloc[0]
    if not math.isnan(result):
        assert PCHEMBL_MIN <= result <= PCHEMBL_MAX


# --------------------------------------------------------------------------------------
# Frame-level behaviour
# --------------------------------------------------------------------------------------


def test_index_is_preserved_for_joining_back() -> None:
    frame = _frame(
        [
            {"standard_value": 1_000.0},
            {"pchembl_value": 7.0, "standard_value": 1.0},
            {"standard_relation": ">", "standard_value": 1_000.0},
        ]
    )
    frame.index = pd.Index([10, 20, 30])
    derived = derive_exact_pchembl(frame)
    assert list(derived.index) == [10, 20, 30]
    assert derived.loc[10] == pytest.approx(6.0)
    assert math.isnan(derived.loc[20])
    assert math.isnan(derived.loc[30])


def test_empty_frame_returns_empty_series() -> None:
    derived = derive_exact_pchembl(_frame([]))
    assert derived.empty
    assert derived.dtype == np.dtype("float64")


def test_missing_columns_are_tolerated() -> None:
    """A projection of the raw table must not crash the stage."""
    derived = derive_exact_pchembl(pd.DataFrame({"molecule_id": ["A", "B"]}))
    assert len(derived) == 2
    assert derived.isna().all()


# --------------------------------------------------------------------------------------
# End-to-end through cleaning
# --------------------------------------------------------------------------------------


@pytest.mark.integration
def test_recovery_switch_changes_what_survives_cleaning() -> None:
    """The switch must be the only difference between the curated and full views."""
    pytest.importorskip("rdkit", reason="cleaning needs the chemistry stack")
    from datetime import UTC, datetime

    from dse.ingest.clean import CleaningConfig, clean_bioactivity

    raw = pd.DataFrame(
        {
            "source": "chembl",
            "source_record_id": ["1", "2"],
            "molecule_id": ["M1", "M2"],
            "smiles": ["CC(=O)Nc1ccc(O)cc1", "CN1C=NC2=C1C(=O)N(C)C(=O)N2C"],
            "target_organism": "Plasmodium falciparum",
            "assay_id": ["A1", "A2"],
            "standard_type": ["IC50", "Potency"],
            "standard_relation": ["=", None],
            "standard_value": [100.0, 50_000.0],
            "standard_units": "nM",
            # Only the first row carries ChEMBL's own pChEMBL.
            "pchembl_value": [7.0, None],
            "retrieved_at": datetime.now(UTC),
        }
    )

    full, full_report = clean_bioactivity(raw, disease_key="malaria_pf")
    curated, curated_report = clean_bioactivity(
        raw, disease_key="malaria_pf", config=CleaningConfig(recover_exact_pchembl=False)
    )

    assert len(curated) == 1, "without recovery only the ChEMBL-converted row survives"
    assert curated_report.pchembl_derived_from_value == 0

    assert len(full) == 2, "with recovery the HTS Potency row is usable too"
    assert full_report.pchembl_derived_from_value == 1

    recovered_row = full[full["potency_derived"]].iloc[0]
    assert recovered_row["pchembl_value"] == pytest.approx(4.3010, abs=1e-3)
    assert recovered_row["activity_label"] == 0, "50 uM is inactive at a 6.0 cut"
    assert recovered_row["standard_type"] == "Potency"

    supplied_row = full[~full["potency_derived"]].iloc[0]
    assert supplied_row["pchembl_value"] == pytest.approx(7.0)
    assert supplied_row["standard_type"] == "IC50"

    # Recovery must only ever add rows, never change the ones already there.
    assert full_report.rows_unaccounted == 0
    assert curated_report.rows_unaccounted == 0
