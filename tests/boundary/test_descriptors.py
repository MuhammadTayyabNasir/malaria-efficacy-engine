"""Pin the numerical and alignment contracts of the ECFP4 count baseline."""

from __future__ import annotations

import json

import numpy as np
import pytest

pytest.importorskip("rdkit", reason="the count and descriptor features require RDKit")

from rdkit import Chem, rdBase
from rdkit.Chem import Descriptors, rdFingerprintGenerator

from dse.features.descriptors import (
    ECFP_BITS,
    ECFP_RADIUS,
    describe_feature_block,
    ecfp_counts,
    featurise,
    rdkit_descriptors,
)

pytestmark = pytest.mark.boundary

BENZENE = "c1ccccc1"
PARACETAMOL = "CC(=O)Nc1ccc(O)cc1"
CAFFEINE = "Cn1cnc2c1c(=O)n(C)c(=O)n2C"


def test_known_descriptor_values() -> None:
    """Known masses and H-bond donors catch descriptor-to-name misalignment."""
    matrix, names = rdkit_descriptors([BENZENE, PARACETAMOL, CAFFEINE])
    assert matrix.dtype == np.float32
    assert matrix.shape == (3, len(names))
    # Formula weights for C6H6, C8H9NO2 and C8H10N4O2, respectively.
    np.testing.assert_allclose(matrix[:, names.index("MolWt")], [78.11, 151.16, 194.19], atol=0.01)
    np.testing.assert_array_equal(matrix[:, names.index("NumHDonors")], [0, 2, 0])


def test_repeated_environments_are_counts() -> None:
    """A binary fingerprint silently loses benzene's repeated atom environments."""
    counts = ecfp_counts([BENZENE])
    assert counts.shape == (1, ECFP_BITS)
    assert counts.dtype == np.uint16
    assert counts.max() >= 6


def test_wide_counts_promote_before_assignment(monkeypatch: pytest.MonkeyPatch) -> None:
    """A crowded bin would wrap in uint16 and lose precision in float32."""
    large_count = 2**24 + 1

    class Generator:
        def GetCountFingerprintAsNumPy(self, mol: Chem.Mol) -> np.ndarray:  # noqa: N802
            return np.array([large_count], dtype=np.uint32)

    monkeypatch.setattr(rdFingerprintGenerator, "GetMorganGenerator", lambda **kwargs: Generator())
    counts = ecfp_counts([BENZENE], bits=1)
    combined = featurise([BENZENE], bits=1).matrix
    assert counts.dtype == np.uint32
    assert combined.dtype == np.float64
    assert int(counts[0, 0]) == int(combined[0, 0]) == large_count


def test_columns_ignore_registry_order(monkeypatch: pytest.MonkeyPatch) -> None:
    """Reordering RDKit's registry must leave the model's column meanings intact."""
    before, names = rdkit_descriptors([BENZENE])
    monkeypatch.setattr(Descriptors, "_descList", list(reversed(Descriptors._descList)))
    after, reordered_names = rdkit_descriptors([BENZENE])
    assert names == reordered_names == sorted(name for name, _ in Descriptors._descList)
    np.testing.assert_array_equal(before, after)


def test_ipc_overflow_is_replaced_and_recorded() -> None:
    """A valid large molecule must stay aligned when its Ipc exceeds float32 range."""
    long_alkane = "C" * 320
    mol = Chem.MolFromSmiles(long_alkane)
    with np.errstate(over="ignore"):
        assert not np.isfinite(np.float32(Descriptors.Ipc(mol)))

    features = featurise([long_alkane, BENZENE])
    ipc = features.column_names.index("desc_Ipc")
    assert features.failed_indices == ()
    assert features.descriptor_replacements["Ipc"] == 1
    assert features.total_descriptor_replacements == sum(features.descriptor_replacements.values())
    assert np.isnan(features.matrix[0, ipc])
    assert features.matrix[1, ipc] > 0.0


def test_genuine_zero_is_preserved_without_a_replacement() -> None:
    """Benzene has zero radical electrons, which is a valid measurement."""
    features = featurise([BENZENE])
    radical_electrons = features.column_names.index("desc_NumRadicalElectrons")
    assert features.matrix[0, radical_electrons] == 0.0
    assert "NumRadicalElectrons" not in features.descriptor_replacements


@pytest.mark.parametrize("bad_value", [float("inf"), float("-inf"), float("nan")])
def test_nonfinite_registry_output_is_replaced(
    monkeypatch: pytest.MonkeyPatch, bad_value: float
) -> None:
    """Native NaN and infinities must be handled even if RDKit changes Ipc."""
    monkeypatch.setattr(Descriptors, "_descList", [("BadDescriptor", lambda mol: bad_value)])
    matrix, names = rdkit_descriptors([BENZENE])
    assert names == ["BadDescriptor"]
    assert np.isnan(matrix[0, 0])
    features = featurise([BENZENE])
    assert features.descriptor_replacements == {"BadDescriptor": 1}
    assert features.total_descriptor_replacements == 1


def test_explicit_zero_fill_still_records_replacements(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(Descriptors, "_descList", [("BadDescriptor", lambda mol: float("inf"))])
    matrix, _ = rdkit_descriptors([BENZENE], descriptor_fill_value=0.0)
    features = featurise([BENZENE], descriptor_fill_value=0.0)
    assert matrix[0, 0] == features.matrix[0, -1] == 0.0
    assert features.descriptor_replacements == {"BadDescriptor": 1}
    assert features.total_descriptor_replacements == 1


def test_failed_positions_align_with_labels() -> None:
    """Keeping an invalid row or shifting retained rows corrupts training labels."""
    labels = ["bad-first", "benzene", "empty", "paracetamol", "bad-last"]
    features = featurise(["not a SMILES", BENZENE, "", PARACETAMOL, "C1"])
    assert features.failed_indices == (0, 2, 4)
    retained = [label for i, label in enumerate(labels) if i not in features.failed_indices]
    assert retained == ["benzene", "paracetamol"]
    np.testing.assert_array_equal(features.matrix, featurise([BENZENE, PARACETAMOL]).matrix)


@pytest.mark.parametrize("extract", [ecfp_counts, rdkit_descriptors])
def test_standalone_extractors_reject_failed_rows(extract) -> None:
    """An API without alignment metadata must fail rather than silently shorten a batch."""
    with pytest.raises(ValueError, match=r"positions \(1,\)"):
        extract([BENZENE, "C1"])


def test_featurisation_is_bitwise_deterministic() -> None:
    """Identical training and inference inputs must produce byte-identical features."""
    smiles = [BENZENE, PARACETAMOL, CAFFEINE]
    first = featurise(smiles)
    second = featurise(smiles)
    assert first.column_names == second.column_names
    assert first.failed_indices == second.failed_indices
    assert first.descriptor_replacements == second.descriptor_replacements
    assert first.matrix.dtype == second.matrix.dtype
    np.testing.assert_array_equal(first.matrix, second.matrix)
    assert first.matrix.tobytes() == second.matrix.tobytes()


@pytest.mark.parametrize("include_descriptors", [True, False])
def test_provenance_matches_output(include_descriptors: bool) -> None:
    """A stored schema with stale parameters or names misidentifies a trained model."""
    settings = {"include_descriptors": include_descriptors, "bits": 31, "radius": ECFP_RADIUS}
    features = featurise([BENZENE], **settings)
    provenance = describe_feature_block(**settings)
    assert provenance["column_names"] == list(features.column_names)
    assert provenance["n_features"] == features.matrix.shape[1]
    assert provenance["n_count_features"] == 31
    assert provenance["n_descriptor_features"] == features.matrix.shape[1] - 31
    assert provenance["fingerprint"] == "morgan_counts"
    assert provenance["descriptor_sentinel"] == ("NaN" if include_descriptors else None)
    json.dumps(provenance, allow_nan=False)
    assert provenance["radius"] == 2
    assert provenance["rdkit_version"] == rdBase.rdkitVersion
    assert provenance["numpy_version"] == np.__version__
