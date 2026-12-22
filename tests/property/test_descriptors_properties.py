"""Exercise alignment, block layout, and SMILES invariance across generated inputs."""

from __future__ import annotations

import numpy as np
import pytest
from hypothesis import example, given, settings
from hypothesis import strategies as st

pytest.importorskip("rdkit", reason="the count and descriptor features require RDKit")

from rdkit import Chem

from dse.features.descriptors import ecfp_counts, featurise, rdkit_descriptors

pytestmark = pytest.mark.property

VALID = ("CCO", "C1CCCCC1", "c1ccncc1", "CC(=O)O", "C[NH3+].[Cl-]")
INVALID = ("", "C1", "invalid SMILES")


@given(smiles=st.lists(st.sampled_from(VALID + INVALID), max_size=10))
@example(smiles=[])
@example(smiles=list(INVALID))
@settings(max_examples=30)
def test_retained_rows_equal_input_less_failures(smiles: list[str]) -> None:
    """Dropping failed structures must preserve the row count and positional schema."""
    features = featurise(iter(smiles), bits=64)
    expected_failures = tuple(i for i, value in enumerate(smiles) if value in INVALID)
    assert features.failed_indices == expected_failures
    assert features.matrix.shape == (
        len(smiles) - len(expected_failures),
        len(features.column_names),
    )


@given(
    smiles=st.lists(st.sampled_from(VALID), max_size=6),
    bits=st.integers(min_value=1, max_value=128),
    radius=st.integers(min_value=0, max_value=3),
)
@settings(max_examples=25)
def test_concatenation_preserves_block_order(smiles: list[str], bits: int, radius: int) -> None:
    """Mixing blocks or changing column order would silently invalidate saved models."""
    counts = ecfp_counts(smiles, bits=bits, radius=radius)
    descriptors, names = rdkit_descriptors(smiles)
    features = featurise(smiles, bits=bits, radius=radius)
    counts_only = featurise(smiles, include_descriptors=False, bits=bits, radius=radius)
    assert features.column_names[:bits] == tuple(f"fp_{i}" for i in range(bits))
    assert features.column_names[bits:] == tuple(f"desc_{name}" for name in names)
    assert counts_only.column_names == features.column_names[:bits]
    assert features.matrix.dtype == np.float32
    assert counts_only.matrix.dtype == counts.dtype
    np.testing.assert_array_equal(counts_only.matrix, counts)
    np.testing.assert_array_equal(features.matrix[:, :bits], counts)
    np.testing.assert_array_equal(features.matrix[:, bits:], descriptors)


@given(smiles=st.sampled_from(("CC(C)CO", "CC(=O)Nc1ccc(O)cc1", "OC1CCCCC1")), data=st.data())
@settings(max_examples=30)
def test_equivalent_smiles_preserve_counts(smiles: str, data: st.DataObject) -> None:
    """Atom ordering and noncanonical SMILES spelling must have no effect on counts."""
    mol = Chem.MolFromSmiles(smiles)
    order = data.draw(st.permutations(range(mol.GetNumAtoms())))
    permuted = Chem.MolToSmiles(Chem.RenumberAtoms(mol, list(order)), canonical=False)
    canonical = Chem.MolToSmiles(mol)
    original, reordered, normalised = ecfp_counts([smiles, permuted, canonical])
    np.testing.assert_array_equal(original, reordered)
    np.testing.assert_array_equal(original, normalised)


@given(chain_length=st.integers(min_value=1, max_value=8))
def test_parent_and_salt_preserve_counts(chain_length: int) -> None:
    """Bypassing repository standardisation would fingerprint the charged salt separately."""
    alkyl = "C" * chain_length
    parent, salt = ecfp_counts([f"{alkyl}N", f"[Cl-].{alkyl}[NH3+]"])
    np.testing.assert_array_equal(parent, salt)
