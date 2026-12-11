"""Fixtures shared by the integration tests."""

from __future__ import annotations

from datetime import datetime, timezone

import numpy as np
import pandas as pd


def make_raw_frame(smiles: list[str], *, seed: int = 0) -> pd.DataFrame:
    """Build a raw-contract frame around a list of SMILES.

    Potency values are drawn from a fixed seed so the derived labels, and therefore
    every downstream class balance, are identical on every run and every machine.
    """
    rng = np.random.default_rng(seed)
    return pd.DataFrame(
        {
            "source": "chembl",
            "source_record_id": [f"R{i}" for i in range(len(smiles))],
            "molecule_id": [f"CHEMBL{1000 + i}" for i in range(len(smiles))],
            "smiles": smiles,
            "target_organism": "Plasmodium falciparum",
            "assay_id": "CHEMBL999",
            "standard_type": "IC50",
            "standard_relation": "=",
            "standard_value": rng.uniform(10, 10000, len(smiles)),
            "standard_units": "nM",
            "pchembl_value": rng.uniform(4.0, 9.0, len(smiles)),
            "retrieved_at": datetime.now(timezone.utc),
        }
    )
