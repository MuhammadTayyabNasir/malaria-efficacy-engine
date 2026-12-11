"""End-to-end behaviour of censored-record recovery through the cleaning stage.

Phase 1's headline data defect was that the dataset came back 65% active, because the
ingestion filter had deleted every "tested, did not work" record.  These tests pin the
correction at the level that matters: the class balance that comes out of cleaning, and
the fact that switching the policy back reproduces the old bias.  A unit test of the
arithmetic lives in ``tests/boundary/test_censoring.py``; this file is about whether the
pipeline as a whole now keeps the inactives.
"""

from __future__ import annotations

from datetime import UTC, datetime

import pandas as pd
import pytest

from dse.contracts.schemas import LabelSource
from dse.ingest.clean import (
    CensoredHandling,
    CleaningConfig,
    clean_bioactivity,
    measured_only,
)

pytestmark = pytest.mark.integration

rdkit = pytest.importorskip("rdkit", reason="cleaning needs the chemistry stack")

# Small, unambiguous, drug-like structures.  Identity does not matter here; what
# matters is that RDKit parses them and they sit inside the molecular-weight window.
PARACETAMOL = "CC(=O)Nc1ccc(O)cc1"
CAFFEINE = "CN1C=NC2=C1C(=O)N(C)C(=O)N2C"
IBUPROFEN = "CC(C)Cc1ccc(C(C)C(=O)O)cc1"
BENZANILIDE = "c1ccccc1C(=O)Nc1ccccc1"
NAPROXEN = "COc1ccc2cc(ccc2c1)C(C)C(=O)O"


def _raw(rows: list[dict[str, object]]) -> pd.DataFrame:
    """Build a raw-contract frame from partial row dicts."""
    retrieved = datetime.now(UTC)
    defaults: dict[str, object] = {
        "source": "chembl",
        "target_organism": "Plasmodium falciparum",
        "assay_id": "CHEMBL_A1",
        "standard_type": "IC50",
        "standard_relation": "=",
        "standard_value": None,
        "standard_units": "nM",
        "pchembl_value": None,
        "retrieved_at": retrieved,
    }
    return pd.DataFrame([{**defaults, **row} for row in rows])


def _clean(rows: list[dict[str, object]], **kwargs: object) -> tuple[pd.DataFrame, object]:
    config = CleaningConfig(**kwargs)  # type: ignore[arg-type]
    return clean_bioactivity(_raw(rows), disease_key="malaria_pf", config=config)


# --------------------------------------------------------------------------------------
# The correction itself
# --------------------------------------------------------------------------------------


def test_a_weak_bound_becomes_a_labelled_inactive() -> None:
    """ "IC50 > 10 uM" is the record phase 1 was throwing away. It must survive."""
    clean, report = _clean(
        [
            {
                "source_record_id": "1",
                "molecule_id": "CHEMBL1",
                "smiles": PARACETAMOL,
                "standard_relation": ">",
                "standard_value": 10_000.0,
                "standard_units": "nM",
            }
        ]
    )
    assert len(clean) == 1
    row = clean.iloc[0]
    assert row["activity_label"] == 0
    assert row["is_censored"]
    assert row["label_source"] == str(LabelSource.CENSORED_BOUND)
    assert pd.isna(row["pchembl_value"])
    assert row["pchembl_bound"] == pytest.approx(5.0)
    assert report.censored_labelled_inactive == 1
    assert report.molecules_from_censored_only == 1


def test_recovery_inverts_the_class_balance() -> None:
    """The phase-1 finding, reproduced and then fixed in one comparison.

    Two actives with point values, three inactives known only through bounds.  Under
    the old policy the dataset is 100% active; under the new one it is 40%.
    """
    rows: list[dict[str, object]] = [
        {"source_record_id": "1", "molecule_id": "M1", "smiles": PARACETAMOL, "pchembl_value": 7.5},
        {"source_record_id": "2", "molecule_id": "M2", "smiles": CAFFEINE, "pchembl_value": 8.1},
        {
            "source_record_id": "3",
            "molecule_id": "M3",
            "smiles": IBUPROFEN,
            "standard_relation": ">",
            "standard_value": 50_000.0,
        },
        {
            "source_record_id": "4",
            "molecule_id": "M4",
            "smiles": BENZANILIDE,
            "standard_relation": ">",
            "standard_value": 100_000.0,
        },
        {
            "source_record_id": "5",
            "molecule_id": "M5",
            "smiles": NAPROXEN,
            "standard_relation": ">=",
            "standard_value": 30_000.0,
        },
    ]

    recovered, recovered_report = _clean(rows)
    dropped, dropped_report = _clean(rows, censored_handling=CensoredHandling.DROP)

    assert len(dropped) == 2
    assert float(dropped["activity_label"].mean()) == 1.0
    assert dropped_report.dropped_censored_relation == 3

    assert len(recovered) == 5
    assert float(recovered["activity_label"].mean()) == pytest.approx(0.4)
    assert recovered_report.censored_labelled_inactive == 3
    assert recovered_report.molecules_from_censored_only == 3


def test_indeterminate_bounds_are_dropped_not_assumed_inactive() -> None:
    """ "IC50 > 1 nM" says almost nothing; calling it inactive would invent data."""
    clean, report = _clean(
        [
            {
                "source_record_id": "1",
                "molecule_id": "M1",
                "smiles": PARACETAMOL,
                "standard_relation": ">",
                "standard_value": 1.0,
                "standard_units": "nM",
            }
        ]
    )
    assert clean.empty
    assert report.censored_indeterminate == 1
    assert report.censored_labelled_inactive == 0
    assert report.dropped_censored_relation == 1


def test_mass_concentration_units_are_counted_not_converted() -> None:
    """ug.mL-1 needs a molecular weight; assuming one would fabricate a potency."""
    clean, report = _clean(
        [
            {
                "source_record_id": "1",
                "molecule_id": "M1",
                "smiles": PARACETAMOL,
                "standard_relation": ">",
                "standard_value": 10.0,
                "standard_units": "ug.mL-1",
            }
        ]
    )
    assert clean.empty
    assert report.censored_unconvertible_units == 1


# --------------------------------------------------------------------------------------
# Precedence and contradiction
# --------------------------------------------------------------------------------------


def test_a_measurement_outranks_a_bound_for_the_same_molecule() -> None:
    """A point value is strictly more informative, and the row must say so."""
    clean, report = _clean(
        [
            {
                "source_record_id": "1",
                "molecule_id": "M1",
                "smiles": PARACETAMOL,
                "pchembl_value": 7.2,
            },
            {
                "source_record_id": "2",
                "molecule_id": "M1",
                "smiles": PARACETAMOL,
                "standard_relation": ">",
                "standard_value": 10_000.0,
            },
        ]
    )
    assert len(clean) == 1
    row = clean.iloc[0]
    assert row["label_source"] == str(LabelSource.MEASURED)
    assert row["pchembl_value"] == pytest.approx(7.2)
    assert not row["is_censored"]
    # The bound said inactive and the measurement says active: a real contradiction,
    # counted rather than hidden.
    assert report.censored_conflicting_with_measured == 1
    assert report.molecules_from_censored_only == 0


def test_bounds_pointing_both_ways_are_discarded_entirely() -> None:
    """Self-contradictory evidence is not resolved by majority vote."""
    clean, report = _clean(
        [
            {
                "source_record_id": "1",
                "molecule_id": "M1",
                "smiles": PARACETAMOL,
                "standard_relation": ">",
                "standard_value": 10_000.0,
            },
            {
                "source_record_id": "2",
                "molecule_id": "M1",
                "smiles": PARACETAMOL,
                "standard_relation": "<",
                "standard_value": 1.0,
            },
        ]
    )
    assert clean.empty
    assert report.censored_conflicting_bounds == 1


def test_agreeing_bounds_keep_the_binding_one() -> None:
    """Three "greater than" bounds imply the tightest of them: the smallest."""
    clean, _ = _clean(
        [
            {
                "source_record_id": str(i),
                "molecule_id": "M1",
                "smiles": PARACETAMOL,
                "standard_relation": ">",
                "standard_value": value,
            }
            for i, value in enumerate([10_000.0, 50_000.0, 100_000.0], start=1)
        ]
    )
    assert len(clean) == 1
    # min bound over {5.0, 4.3, 4.0} = 4.0, from the 100 uM measurement.
    assert clean.iloc[0]["pchembl_bound"] == pytest.approx(4.0)
    assert clean.iloc[0]["n_measurements"] == 3


# --------------------------------------------------------------------------------------
# Contract consequences
# --------------------------------------------------------------------------------------


def test_measured_only_filters_out_bounds() -> None:
    """Regression and replicate-noise analysis must not see bounds as values."""
    clean, _ = _clean(
        [
            {
                "source_record_id": "1",
                "molecule_id": "M1",
                "smiles": PARACETAMOL,
                "pchembl_value": 7.5,
            },
            {
                "source_record_id": "2",
                "molecule_id": "M2",
                "smiles": CAFFEINE,
                "standard_relation": ">",
                "standard_value": 10_000.0,
            },
        ]
    )
    assert len(clean) == 2
    subset = measured_only(clean)
    assert len(subset) == 1
    assert subset["pchembl_value"].notna().all()


def test_every_row_has_exactly_one_potency_representation() -> None:
    """The schema invariant, checked on real output rather than a synthetic frame."""
    clean, _ = _clean(
        [
            {
                "source_record_id": "1",
                "molecule_id": "M1",
                "smiles": PARACETAMOL,
                "pchembl_value": 7.5,
            },
            {
                "source_record_id": "2",
                "molecule_id": "M2",
                "smiles": CAFFEINE,
                "standard_relation": ">",
                "standard_value": 10_000.0,
            },
        ]
    )
    has_value = clean["pchembl_value"].notna()
    has_bound = clean["pchembl_bound"].notna()
    assert (has_value ^ has_bound).all(), "a row must carry a value or a bound, never both"
    assert (clean["is_censored"] == has_bound).all()


def test_assay_footprint_is_recorded_for_the_grouped_split() -> None:
    """The ICC-0.57 finding needs per-molecule assay membership downstream."""
    clean, _ = _clean(
        [
            {
                "source_record_id": "1",
                "molecule_id": "M1",
                "smiles": PARACETAMOL,
                "pchembl_value": 7.5,
                "assay_id": "A1",
            },
            {
                "source_record_id": "2",
                "molecule_id": "M1",
                "smiles": PARACETAMOL,
                "pchembl_value": 7.6,
                "assay_id": "A2",
            },
            {
                "source_record_id": "3",
                "molecule_id": "M1",
                "smiles": PARACETAMOL,
                "pchembl_value": 7.4,
                "assay_id": "A2",
            },
        ]
    )
    assert len(clean) == 1
    assert clean.iloc[0]["n_assays"] == 2
    assert clean.iloc[0]["primary_assay_id"] == "A2"  # modal assay


def test_report_accounts_for_every_input_row() -> None:
    """No row may vanish without a counter naming why."""
    rows: list[dict[str, object]] = [
        {"source_record_id": "1", "molecule_id": "M1", "smiles": PARACETAMOL, "pchembl_value": 7.5},
        {
            "source_record_id": "2",
            "molecule_id": "M2",
            "smiles": CAFFEINE,
            "standard_relation": ">",
            "standard_value": 10_000.0,
        },
        {
            "source_record_id": "3",
            "molecule_id": "M3",
            "smiles": IBUPROFEN,
            "standard_relation": ">",
            "standard_value": 1.0,
        },
        {
            "source_record_id": "4",
            "molecule_id": "M4",
            "smiles": "not-a-molecule",
            "pchembl_value": 6.5,
        },
        {"source_record_id": "5", "molecule_id": "M5", "smiles": BENZANILIDE},
    ]
    clean, report = _clean(rows)
    accounted = (
        report.rows_out
        + report.dropped_unparseable_smiles
        + report.dropped_missing_potency
        + report.dropped_out_of_range
        + report.dropped_outside_mw_window
        + report.dropped_censored_relation
        + report.discarded_conflicting_duplicates
    )
    assert (
        accounted == report.rows_in
    ), f"{report.rows_in} rows in but {accounted} accounted for: {report.model_dump()}"
    assert len(clean) == 2
