"""End-to-end integration: the smoke cycle, run under pytest.

The smoke script exists to be run by a human or by CI before a Kaggle push.  Running
it here as well is not duplication: it makes the ingest, featurisation, splitting and
provenance modules part of the measured coverage, and it means a regression in any of
them fails the normal test run rather than waiting for someone to remember to smoke.

Everything here is offline.  Live-API checks live in ``test_live_sources.py`` behind the
``network`` marker.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest

pytest.importorskip("rdkit", reason="the chemistry stages require RDKit")

SMOKE_PATH = Path(__file__).resolve().parents[2] / "scripts" / "smoke.py"


def _load_smoke():  # type: ignore[no-untyped-def]
    """Import scripts/smoke.py by path; it is a script, not an installed module."""
    spec = importlib.util.spec_from_file_location("_smoke_under_test", SMOKE_PATH)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def smoke():  # type: ignore[no-untyped-def]
    assert SMOKE_PATH.is_file(), f"smoke script missing at {SMOKE_PATH}"
    module = _load_smoke()
    module.PASSED.clear()
    module.FAILED.clear()
    return module


@pytest.mark.integration
def test_full_offline_cycle_completes(smoke, capsys: pytest.CaptureFixture[str]) -> None:  # type: ignore[no-untyped-def]
    """A full offline cycle must complete with every stage green.

    This is the gate the Kaggle push depends on, so it must mean something here too:
    a non-zero exit from the smoke script is a release blocker.
    """
    sys.argv = ["smoke.py"]
    exit_code = smoke.main()
    output = capsys.readouterr().out

    assert exit_code == 0, f"smoke cycle failed:\n{smoke.FAILED}\n{output}"
    assert not smoke.FAILED
    assert len(smoke.PASSED) >= 8, f"expected every stage to run, got {smoke.PASSED}"
    assert "SMOKE PASSED" in output


@pytest.mark.integration
def test_cleaning_drops_the_unparseable_structure(smoke) -> None:  # type: ignore[no-untyped-def]
    """The deliberately malformed SMILES in the fixture must be rejected, not coerced.

    Guards the failure path specifically: a cleaner that silently accepted junk would
    still pass the happy path, and would then poison the training set.
    """
    from dse.ingest.clean import clean_bioactivity
    from tests.integration.conftest import make_raw_frame

    raw = make_raw_frame(smoke.SAMPLE_SMILES)
    cleaned, report = clean_bioactivity(raw, disease_key="malaria_pf")

    assert report.dropped_unparseable_smiles >= 1
    assert report.rows_out < report.rows_in
    assert 0.0 < report.retention_rate < 1.0
    assert cleaned["inchikey"].is_unique
    assert cleaned["canonical_smiles"].str.len().gt(0).all()


@pytest.mark.integration
def test_salt_forms_collapse_onto_the_parent(smoke) -> None:  # type: ignore[no-untyped-def]
    """Chloroquine and chloroquine phosphate are one drug and must become one row.

    If salt stripping regressed, the same molecule would appear twice with identical
    descriptors and a different label weight, and a scaffold split would place both
    halves on the same side while inflating the apparent dataset size.
    """
    from dse.ingest.clean import standardise_molecule

    free_base = standardise_molecule("CCN(CC)CCCC(C)Nc1ccnc2cc(Cl)ccc12")
    phosphate = standardise_molecule("CCN(CC)CCCC(C)Nc1ccnc2cc(Cl)ccc12.OP(=O)(O)O")

    assert free_base is not None and phosphate is not None
    assert free_base[1] == phosphate[1], "salt and parent must share an InChIKey"
    assert free_base[0] == phosphate[0], "salt and parent must share a canonical SMILES"


@pytest.mark.integration
def test_scaffold_split_never_leaks(smoke) -> None:  # type: ignore[no-untyped-def]
    """Zero scaffold overlap is the property the whole evaluation rests on.

    Checked over several seeds rather than one, because a splitter can be correct for
    one ordering and wrong for another.
    """
    import numpy as np

    from dse.features.molecular import murcko_scaffold
    from dse.ingest.clean import clean_bioactivity
    from dse.splits.scaffold import repeated_scaffold_splits
    from tests.integration.conftest import make_raw_frame

    cleaned, _ = clean_bioactivity(make_raw_frame(smoke.SAMPLE_SMILES), disease_key="malaria_pf")
    scaffolds = [murcko_scaffold(s) or "" for s in cleaned["canonical_smiles"]]
    labels = cleaned["activity_label"].to_numpy()

    results = repeated_scaffold_splits(scaffolds, n_repeats=5, labels=labels)
    assert len(results) == 5
    for result in results:
        assert result.scaffold_overlap == 0, f"leakage at seed {result.seed}"
        assert sum(result.sizes) == len(cleaned)
        combined = np.concatenate([result.train_idx, result.valid_idx, result.test_idx])
        assert len(np.unique(combined)) == len(cleaned), "a row was lost or duplicated"
