"""``accept_approximate`` must change the dataset, not just the stage hash.

Regression test for the second defect in ``docs/AUDIT_FINDINGS.md``.  ChEMBL's ``~``
relation means "approximately": an imprecise point estimate, not a bound.  Because it
is nevertheless *censored*, every approximate row was dropped by the "censored but no
usable bound" rule before ``config.accept_approximate`` was ever read -- so the flag
selected between two identical datasets while sitting in the stage hash, meaning a
sensitivity analysis over it recomputed the whole pipeline to produce the same answer
and reported, falsely, that approximate measurements make no difference.
"""

from __future__ import annotations

from datetime import UTC, datetime

import pandas as pd
import pytest

from dse.ingest.clean import CleaningConfig, clean_bioactivity

pytestmark = pytest.mark.boundary

pytest.importorskip("rdkit", reason="cleaning needs the chemistry stack")

PARACETAMOL = "CC(=O)Nc1ccc(O)cc1"
CAFFEINE = "CN1C=NC2=C1C(=O)N(C)C(=O)N2C"


def _clean(*, accept_approximate: bool) -> pd.DataFrame:
    """One exact row and one approximate row carrying a point potency."""
    rows = [
        {
            "source_record_id": "1",
            "molecule_id": "CHEMBL1",
            "smiles": PARACETAMOL,
            "standard_relation": "=",
            "pchembl_value": 7.5,
        },
        {
            "source_record_id": "2",
            "molecule_id": "CHEMBL2",
            "smiles": CAFFEINE,
            "standard_relation": "~",
            "pchembl_value": 7.2,
        },
    ]
    defaults: dict[str, object] = {
        "source": "chembl",
        "target_organism": "Plasmodium falciparum",
        "assay_id": "CHEMBL_A1",
        "standard_type": "IC50",
        "standard_value": None,
        "standard_units": "nM",
        "retrieved_at": datetime.now(UTC),
    }
    raw = pd.DataFrame([{**defaults, **row} for row in rows])
    clean, _ = clean_bioactivity(
        raw,
        disease_key="malaria_pf",
        config=CleaningConfig(accept_approximate=accept_approximate),
    )
    return clean


def test_the_flag_admits_the_approximate_measurement_when_it_is_on() -> None:
    clean = _clean(accept_approximate=True)
    assert set(clean["molecule_id"]) == {"CHEMBL1", "CHEMBL2"}


def test_the_flag_still_refuses_it_when_it_is_off() -> None:
    """The default is unchanged: ``~`` claims precision the depositor declined to."""
    clean = _clean(accept_approximate=False)
    assert set(clean["molecule_id"]) == {"CHEMBL1"}


def test_the_two_settings_do_not_produce_the_same_table() -> None:
    """The property the flag's whole existence rests on, asserted directly."""
    assert len(_clean(accept_approximate=True)) != len(_clean(accept_approximate=False))


def test_an_approximate_row_with_no_point_potency_is_still_dropped() -> None:
    """``~`` bounds nothing, so without a value there is nothing to admit."""
    raw = pd.DataFrame(
        [
            {
                "source": "chembl",
                "source_record_id": "1",
                "molecule_id": "CHEMBL1",
                "smiles": PARACETAMOL,
                "target_organism": "Plasmodium falciparum",
                "assay_id": "CHEMBL_A1",
                "standard_type": "IC50",
                "standard_relation": "~",
                "standard_value": None,
                "standard_units": "nM",
                "pchembl_value": None,
                "retrieved_at": datetime.now(UTC),
            }
        ]
    )
    clean, report = clean_bioactivity(
        raw, disease_key="malaria_pf", config=CleaningConfig(accept_approximate=True)
    )
    assert clean.empty
    assert report.rows_in == 1
