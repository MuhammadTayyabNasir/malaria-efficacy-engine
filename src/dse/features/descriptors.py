"""Count-based ECFP4 and RDKit 2D descriptors for standardised molecules.

Descriptor columns are sorted lexicographically by name because RDKit's registration
order can change between releases. An order mismatch can silently invalidate inference.
Record the complete ordered schema and RDKit version with each trained model: sorting
keeps the order predictable, but RDKit can add, remove, or change descriptors.

Descriptor exceptions and values that are non-finite after conversion to float32 are
replaced with NaN by default. XGBoost and LightGBM trees learn a default branch for
missing values, so NaN preserves the distinction between an unavailable descriptor
and a measured zero. The combined API records per-descriptor and total replacements.
The count block precedes the descriptors in the combined matrix.

At 250,000 rows and 2,048 bins the dense uint16 count matrix uses 1.024 GB (decimal).
With 217 descriptors the float32 combined matrix uses 2.265 GB. These figures cover
matrix storage alone. An unusually large bin can promote the matrix to a wider dtype.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass
from typing import TYPE_CHECKING, Final, cast

import numpy as np
import numpy.typing as npt

from dse.contracts.layers import Layer, require_layer
from dse.features.molecular import compute_descriptors, descriptor_names
from dse.ingest.clean import standardise_molecule

if TYPE_CHECKING:  # pragma: no cover
    from rdkit.Chem import Mol

ECFP_BITS: Final[int] = 2048
ECFP_RADIUS: Final[int] = 2

CountArray = npt.NDArray[np.uint16] | npt.NDArray[np.uint32]
DescriptorArray = npt.NDArray[np.float32]
Matrix = CountArray | DescriptorArray | npt.NDArray[np.float64]

_UINT16_MAX: Final[int] = int(np.iinfo(np.uint16).max)
_FLOAT32_EXACT_INT_MAX: Final[int] = 1 << 24
_DESCRIPTOR_SENTINEL: Final[float] = float("nan")


@dataclass(frozen=True, slots=True)
class FeatureMatrix:
    """Feature rows in input order, with zero-based positions of omitted rows.

    ``descriptor_replacements`` maps affected descriptor names to the number of
    replaced values among retained rows. ``column_names`` follows matrix order.
    """

    matrix: Matrix
    column_names: tuple[str, ...]
    failed_indices: tuple[int, ...]
    descriptor_replacements: dict[str, int]

    def __post_init__(self) -> None:
        """Refuse a matrix carrying another layer's columns.

        This is checked here, at construction, rather than where the matrix is used,
        because the mistake it guards against is appending epidemiological columns to
        chemistry features and not thinking about it again.  A check further downstream
        would be a reminder; this is a wall.  See :mod:`dse.contracts.layers` for what it
        does and does not guarantee.
        """
        require_layer(self.column_names, Layer.CHEMISTRY, where="feature matrix")

    @property
    def total_descriptor_replacements(self) -> int:
        """Return the number of replaced descriptor values across all columns."""
        return sum(self.descriptor_replacements.values())


def _columns(bits: int, names: list[str]) -> tuple[str, ...]:
    return (*(f"fp_{index}" for index in range(bits)), *(f"desc_{name}" for name in names))


def _validate_morgan(bits: int, radius: int) -> None:
    if bits <= 0:
        raise ValueError("bits must be positive")
    if radius < 0:
        raise ValueError("radius must not be negative")


def _standardised_mol(smiles: str) -> Mol | None:
    from rdkit import Chem

    standardised = standardise_molecule(smiles) if isinstance(smiles, str) else None
    if standardised is None:
        return None
    # Reparse the canonical SMILES to rebuild ring and valence information after cleanup.
    mol: Mol | None = Chem.MolFromSmiles(standardised[0])
    return mol


def _build(
    smiles: Iterable[str],
    *,
    bits: int,
    radius: int,
    names: list[str],
    descriptor_fill_value: float = _DESCRIPTOR_SENTINEL,
) -> FeatureMatrix:
    from rdkit.Chem import rdFingerprintGenerator

    generator = (
        rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=bits) if bits else None
    )
    values = list(smiles)
    shape = (len(values), bits + len(names))
    matrix: Matrix
    if names:
        matrix = np.empty(shape, dtype=np.dtype(np.float32))
    else:
        matrix = np.empty(shape, dtype=np.dtype(np.uint16))
    failed: list[int] = []
    replacements = np.zeros(len(names), dtype=np.int64)
    row = 0

    for index, value in enumerate(values):
        mol = _standardised_mol(value)
        if mol is None:
            failed.append(index)
            continue
        if generator is not None:
            counts = generator.GetCountFingerprintAsNumPy(mol)
            largest = int(counts.max())
            # uint16 halves the uint32 storage cost. Folded bins can accumulate more
            # than 65,535 hits on large inputs, so check RDKit's uint32 output before casting.
            if matrix.dtype == np.uint16 and largest > _UINT16_MAX:
                wider_counts = np.empty(matrix.shape, dtype=np.uint32)
                wider_counts[:row] = matrix[:row]
                matrix = wider_counts
            elif matrix.dtype == np.float32 and largest > _FLOAT32_EXACT_INT_MAX:
                wider_features = np.empty(matrix.shape, dtype=np.float64)
                wider_features[:row] = matrix[:row]
                matrix = wider_features
            matrix[row, :bits] = counts
        if names:
            with np.errstate(over="ignore"):
                descriptors = compute_descriptors(mol, names).astype(np.float32)
            invalid = ~np.isfinite(descriptors)
            replacements += invalid
            descriptors[invalid] = descriptor_fill_value
            matrix[row, bits:] = descriptors
        row += 1

    matrix.resize((row, matrix.shape[1]), refcheck=False)
    affected = {name: int(count) for name, count in zip(names, replacements, strict=True) if count}
    return FeatureMatrix(matrix, _columns(bits, names), tuple(failed), affected)


def _check_failed(features: FeatureMatrix) -> None:
    if features.failed_indices:
        raise ValueError(
            f"SMILES failed at input positions {features.failed_indices}; use featurise"
        )


def ecfp_counts(
    smiles: Iterable[str], *, bits: int = ECFP_BITS, radius: int = ECFP_RADIUS
) -> CountArray:
    """Return a dense Morgan count matrix with one row per input SMILES.

    Returns
    -------
    CountArray
        Matrix of shape ``(n, bits)``. Uses uint16 or promotes to uint32 if required.

    Raises
    ------
    ValueError
        If the Morgan parameters are invalid or a molecule fails standardisation.
        Use ``featurise`` to keep successful rows alongside the failed positions.
    """
    _validate_morgan(bits, radius)
    features = _build(smiles, bits=bits, radius=radius, names=[])
    _check_failed(features)
    return cast("CountArray", features.matrix)


def rdkit_descriptors(
    smiles: Iterable[str], *, descriptor_fill_value: float = _DESCRIPTOR_SENTINEL
) -> tuple[DescriptorArray, list[str]]:
    """Return RDKit 2D descriptors in lexicographic order by name.

    ``descriptor_fill_value`` defaults to NaN. If the downstream model or scaler
    requires finite inputs, impute missing values deliberately. Passing 0.0 is
    lossy because it conflates unavailable descriptors with genuine zeros.

    Returns
    -------
    DescriptorArray
        Float32 matrix of shape ``(n, d)`` with invalid values replaced by the fill value.
    list[str]
        The unprefixed names of the descriptor columns in matrix order.

    Raises
    ------
    ValueError
        If a molecule fails standardisation. Use ``featurise`` for failed row positions
        and counts of replaced descriptor values.
    """
    names = descriptor_names(frozenset())
    features = _build(
        smiles, bits=0, radius=0, names=names, descriptor_fill_value=descriptor_fill_value
    )
    _check_failed(features)
    return cast("DescriptorArray", features.matrix), names


def featurise(
    smiles: Iterable[str],
    *,
    include_descriptors: bool = True,
    bits: int = ECFP_BITS,
    radius: int = ECFP_RADIUS,
    descriptor_fill_value: float = _DESCRIPTOR_SENTINEL,
) -> FeatureMatrix:
    """Compute features and preserve the input positions of failed molecules.

    ``descriptor_fill_value`` defaults to NaN. If the downstream model or scaler
    requires finite inputs, impute missing values deliberately. Passing 0.0 is
    lossy because it conflates unavailable descriptors with genuine zeros.

    Returns
    -------
    FeatureMatrix
        Successful rows in input order, the ordered column names, zero-based failed
        positions, and per-descriptor and total replacement counts. With descriptors, the matrix
        is float32 or promotes to float64 to preserve exceptionally large counts.
        Without descriptors, it uses the same dtype as ``ecfp_counts``.
    """
    _validate_morgan(bits, radius)
    names = descriptor_names(frozenset()) if include_descriptors else []
    return _build(
        smiles, bits=bits, radius=radius, names=names, descriptor_fill_value=descriptor_fill_value
    )


def describe_feature_block(
    *, include_descriptors: bool = True, bits: int = ECFP_BITS, radius: int = ECFP_RADIUS
) -> dict[str, object]:
    """Return JSON-serialisable schema, default sentinel, parameters, and versions.

    The default missing descriptor sentinel is encoded as the JSON string ``"NaN"``.
    """
    from rdkit import rdBase

    _validate_morgan(bits, radius)
    names = descriptor_names(frozenset()) if include_descriptors else []
    return {
        "n_features": bits + len(names),
        "n_count_features": bits,
        "n_descriptor_features": len(names),
        "column_names": list(_columns(bits, names)),
        "descriptor_names": names,
        "descriptor_sentinel": "NaN" if include_descriptors else None,
        "fingerprint": "morgan_counts",
        "radius": radius,
        "rdkit_version": str(rdBase.rdkitVersion),
        "numpy_version": np.__version__,
    }


__all__ = [
    "ECFP_BITS",
    "ECFP_RADIUS",
    "FeatureMatrix",
    "describe_feature_block",
    "ecfp_counts",
    "featurise",
    "rdkit_descriptors",
]
