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

from dse.contracts.assays import decode_assay_set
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


def test_mass_concentration_bounds_are_converted_using_the_real_weight() -> None:
    """ug.mL-1 is convertible once a genuine molecular weight is available.

    This test previously asserted the opposite, and was right to at the time: the
    docstring read "assuming one would fabricate a potency", because no weight reached
    the censoring stage and inventing one would have manufactured data.  The weight now
    comes from the standardised, salt-stripped structure that cleaning already computes,
    so the conversion is arithmetic on a measured quantity rather than an assumption.

    The distinction being pinned is therefore *which* weight. ChEMBL's payload also
    carries a molecular weight, and it is the wrong one: it describes the salt form,
    while cleaning strips salts, so the two disagree for exactly the charged species
    that dominate this population. A silent switch to the payload value would still
    pass a test that only checked "a number came out", which is why the expected
    pChEMBL below is asserted against paracetamol's own standardised mass.
    """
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
    assert report.censored_unconvertible_units == 0
    assert report.censored_mass_bounds_recovered == 1

    # Paracetamol is 151.16 g/mol, so 10 ug/mL = 1e-2 / 151.16 = 6.616e-5 M,
    # giving pChEMBL 4.18 -- comfortably inactive at the 6.0 cut, so the bound is
    # decisive and the molecule is kept with a label rather than discarded.
    assert len(clean) == 1
    assert clean.iloc[0]["activity_label"] == 0
    assert clean.iloc[0]["pchembl_bound"] == pytest.approx(4.18, abs=0.01)
    assert report.rows_unaccounted == 0


def test_per_well_units_remain_unconvertible() -> None:
    """A per-well dose needs the assay volume, which no amount of chemistry supplies.

    Kept as a separate test so that extending unit coverage never quietly turns these
    into converted values. 13 of the 14 records that stayed unconvertible on the full
    pull are this case, and they are genuinely unrecoverable, not merely unimplemented.
    """
    clean, report = _clean(
        [
            {
                "source_record_id": "1",
                "molecule_id": "M1",
                "smiles": PARACETAMOL,
                "standard_relation": ">",
                "standard_value": 10.0,
                "standard_units": "ug well-1",
            }
        ]
    )
    assert clean.empty
    assert report.censored_unconvertible_units == 1
    assert report.censored_mass_bounds_recovered == 0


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
    assert clean.iloc[0]["primary_assay_id"] == "A2"  # modal assay, for reporting only
    # The set, not just its size: a split grouped on the mode alone puts compounds
    # that share A1 in different folds. See docs/AUDIT_FINDINGS.md.
    assert decode_assay_set(clean.iloc[0]["assay_ids"]) == ["A1", "A2"]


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
    assert report.rows_unaccounted == 0, (
        f"{report.rows_unaccounted} of {report.rows_in} rows left the pipeline with no "
        f"rule naming their fate: {report.model_dump()}"
    )
    assert len(clean) == 2


def test_accounting_holds_when_rows_are_deduplicated() -> None:
    """The identity must survive deduplication, which is where it used to break.

    ``merged_duplicates`` and ``discarded_conflicting_duplicates`` count **groups**,
    not rows, so summing them against ``rows_in`` leaves an unexplained remainder as
    soon as any group holds more than one row.  The earlier version of the test above
    passed only because its fixture happened to contain no duplicates at all -- it
    asserted a true thing about a case that could not exercise the bug.

    This fixture deliberately contains a merged group of three, a conflicting group of
    two, a sub-window molecule and an unreadable structure, so every row-level counter
    is non-zero at once.
    """
    rows: list[dict[str, object]] = [
        # Three agreeing replicates: one survives, two are collapsed.
        *[
            {
                "source_record_id": f"m{i}",
                "molecule_id": "M1",
                "smiles": PARACETAMOL,
                "pchembl_value": value,
            }
            for i, value in enumerate([7.4, 7.5, 7.6], start=1)
        ],
        # Two replicates disagreeing by far more than max_duplicate_spread: the whole
        # group is discarded, so both rows must be accounted for, not just the group.
        {"source_record_id": "c1", "molecule_id": "M2", "smiles": CAFFEINE, "pchembl_value": 4.0},
        {"source_record_id": "c2", "molecule_id": "M2", "smiles": CAFFEINE, "pchembl_value": 9.0},
        # Below MW_MIN, so rule C5 drops it.
        {"source_record_id": "w1", "molecule_id": "M3", "smiles": "CCO", "pchembl_value": 7.0},
        # Unreadable structure.
        {"source_record_id": "u1", "molecule_id": "M4", "smiles": "%%%", "pchembl_value": 7.0},
        # A decisive bound, to keep the censored path live in the same run.
        {
            "source_record_id": "b1",
            "molecule_id": "M5",
            "smiles": IBUPROFEN,
            "standard_relation": ">",
            "standard_value": 50_000.0,
        },
    ]
    clean, report = _clean(rows)

    assert report.rows_in == len(rows)
    assert report.merged_duplicates == 1, "one group of replicates was averaged"
    assert report.rows_collapsed_by_dedup == 2, "two of its three rows were absorbed"
    assert report.discarded_conflicting_duplicates == 1
    assert report.rows_in_discarded_conflicting_groups == 2
    assert report.dropped_outside_mw_window == 1
    assert report.dropped_unparseable_smiles == 1

    assert report.rows_unaccounted == 0, (
        f"{report.rows_unaccounted} of {report.rows_in} rows unaccounted for: "
        f"{report.model_dump()}"
    )
    # Paracetamol (merged) and ibuprofen (from its bound) survive.
    assert len(clean) == 2
