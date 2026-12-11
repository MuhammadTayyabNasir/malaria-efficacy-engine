"""Molecular featurisation: the chemistry half of the feature vector.

Three representations are produced, because they fail differently and the model
comparison needs to see which one the data prefers:

``descriptors``
    ~200 interpretable RDKit physicochemical descriptors (MW, LogP, TPSA, HBD/HBA,
    rotatable bonds, ring counts, fraction sp3, and the rest of ``Descriptors._descList``).
    Dense, low-dimensional, SHAP-friendly, and the only representation a domain expert
    can read directly.  This is what makes objective O3 achievable.

``morgan``
    Circular fingerprints (ECFP-like), radius 2, 2048 bits, the standard baseline in
    every QSAR paper including the antimalarial random-forest result the proposal
    targets.  Sparse and high-dimensional; excellent for trees and Tanimoto kernels.

``maccs``
    166 structural keys.  Small, fast, and surprisingly strong on phenotypic screens.
    Included mainly because it costs nothing and gives the comparison a third axis.

All three are computed from the *standardised* molecule, so salt forms and charge
states cannot leak in as apparent structural diversity.

Determinism
-----------
RDKit's Morgan generator is deterministic given a molecule and parameters, and the
descriptor list is sorted by name before use.  Column order is therefore stable across
runs and machines, which matters because a model trained with one column order and
scored with another silently produces garbage.
"""

from __future__ import annotations

import logging
from collections.abc import Iterable
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Final, Literal, cast

import numpy as np
import numpy.typing as npt
import pandas as pd

if TYPE_CHECKING:  # pragma: no cover
    from rdkit.Chem import Mol

logger = logging.getLogger(__name__)

# Precise array aliases: mypy strict rejects a bare np.ndarray as an unparameterised
# generic, and the imprecision hides real shape/dtype mistakes.
FloatArray = npt.NDArray[np.float64]
IntArray = npt.NDArray[np.int64]
BoolArray = npt.NDArray[np.bool_]


FeatureKind = Literal["descriptors", "morgan", "maccs"]

DEFAULT_MORGAN_RADIUS: Final[int] = 2
DEFAULT_MORGAN_BITS: Final[int] = 2048
MACCS_BITS: Final[int] = 167  # bit 0 is unused padding in RDKit's implementation

#: Descriptors that are unstable, redundant or frequently NaN.  Excluded by name so the
#: exclusion is reviewable rather than hidden behind a variance filter.
EXCLUDED_DESCRIPTORS: Final[frozenset[str]] = frozenset(
    {
        "Ipc",  # overflows to inf on large molecules
        "MaxPartialCharge",
        "MinPartialCharge",
        "MaxAbsPartialCharge",
        "MinAbsPartialCharge",  # NaN whenever Gasteiger charges fail to converge
        "BCUT2D_MWHI",
        "BCUT2D_MWLOW",
        "BCUT2D_CHGHI",
        "BCUT2D_CHGLO",
        "BCUT2D_LOGPHI",
        "BCUT2D_LOGPLOW",
        "BCUT2D_MRHI",
        "BCUT2D_MRLOW",  # require charges; same failure mode
    }
)


@dataclass(frozen=True, slots=True)
class FeaturiserConfig:
    """Configuration of the chemistry featuriser."""

    kinds: tuple[FeatureKind, ...] = ("descriptors", "morgan")
    morgan_radius: int = DEFAULT_MORGAN_RADIUS
    morgan_bits: int = DEFAULT_MORGAN_BITS
    morgan_use_counts: bool = False
    excluded_descriptors: frozenset[str] = field(default=EXCLUDED_DESCRIPTORS)

    def __post_init__(self) -> None:
        if not self.kinds:
            raise ValueError("at least one feature kind must be requested")
        unknown = set(self.kinds) - {"descriptors", "morgan", "maccs"}
        if unknown:
            raise ValueError(f"unknown feature kinds: {sorted(unknown)}")
        if self.morgan_radius < 0:
            raise ValueError("morgan_radius must not be negative")
        if not 0 < self.morgan_bits <= 1 << 16:
            raise ValueError("morgan_bits must be in (0, 65536]")


def _require_rdkit() -> None:
    try:
        import rdkit  # noqa: F401
    except ImportError as exc:  # pragma: no cover
        raise ImportError("RDKit is required for molecular featurisation.") from exc


def descriptor_names(excluded: frozenset[str] = EXCLUDED_DESCRIPTORS) -> list[str]:
    """Sorted, filtered list of RDKit descriptor names.

    Sorted so the column order is reproducible regardless of RDKit's internal
    registration order, which has changed between releases.
    """
    _require_rdkit()
    from rdkit.Chem import Descriptors

    return sorted(name for name, _ in Descriptors._descList if name not in excluded)


def compute_descriptors(mol: Mol, names: list[str]) -> FloatArray:
    """Compute named descriptors for one molecule.

    A descriptor that raises or returns a non-finite value yields NaN rather than
    aborting the row: one bad descriptor must not cost the whole molecule.  The
    imputer downstream then handles the hole, and the count of holes is reported.
    """
    from rdkit.Chem import Descriptors

    registry = dict(Descriptors._descList)
    out = np.empty(len(names), dtype=np.float64)
    for i, name in enumerate(names):
        func = registry.get(name)
        if func is None:
            out[i] = np.nan
            continue
        try:
            value = float(func(mol))
        except Exception:
            out[i] = np.nan
            continue
        out[i] = value if np.isfinite(value) else np.nan
    return out


def _morgan_generator(config: FeaturiserConfig):  # type: ignore[no-untyped-def]
    """Build the Morgan generator once and reuse it.

    Constructing a generator per molecule dominates runtime on an 80k-row pull.
    """
    from rdkit.Chem import rdFingerprintGenerator

    return rdFingerprintGenerator.GetMorganGenerator(
        radius=config.morgan_radius, fpSize=config.morgan_bits
    )


def featurise_smiles(
    smiles: list[str] | pd.Series,
    config: FeaturiserConfig | None = None,
    *,
    progress: bool = False,
) -> tuple[pd.DataFrame, BoolArray]:
    """Featurise a list of SMILES.

    Returns
    -------
    features:
        Dataframe of shape ``(n_valid, n_features)`` with stable, prefixed column names
        (``desc_``, ``fp_``, ``maccs_``) so the SHAP layer can split a contribution back
        into its representation.
    valid_mask:
        Boolean array of length ``len(smiles)`` marking which inputs were parsed.  The
        caller aligns its labels with this rather than assuming a one-to-one mapping,
        which is the usual source of silent label shifting in cheminformatics code.
    """
    _require_rdkit()
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")

    config = config or FeaturiserConfig()
    values = list(smiles)
    mols: list[Mol | None] = [Chem.MolFromSmiles(s) if isinstance(s, str) else None for s in values]
    valid_mask = np.array([m is not None for m in mols], dtype=bool)
    valid_mols = [m for m in mols if m is not None]

    n_invalid = int((~valid_mask).sum())
    if n_invalid:
        logger.warning("featurise_smiles: %d of %d SMILES failed to parse", n_invalid, len(values))
    if not valid_mols:
        return pd.DataFrame(), valid_mask

    blocks: list[pd.DataFrame] = []

    if "descriptors" in config.kinds:
        names = descriptor_names(config.excluded_descriptors)
        iterator = _maybe_progress(valid_mols, progress, "descriptors")
        matrix = np.vstack([compute_descriptors(m, names) for m in iterator])
        blocks.append(pd.DataFrame(matrix, columns=[f"desc_{n}" for n in names]))
        nan_rate = float(np.isnan(matrix).mean())
        logger.info("Descriptors: %d columns, %.3f%% NaN", matrix.shape[1], 100 * nan_rate)

    if "morgan" in config.kinds:
        from rdkit import DataStructs

        generator = _morgan_generator(config)
        matrix = np.zeros((len(valid_mols), config.morgan_bits), dtype=np.uint8)
        iterator = _maybe_progress(valid_mols, progress, "morgan")
        for i, mol in enumerate(iterator):
            fp = generator.GetFingerprint(mol)
            DataStructs.ConvertToNumpyArray(fp, matrix[i])
        blocks.append(pd.DataFrame(matrix, columns=[f"fp_{i}" for i in range(config.morgan_bits)]))
        density = float(matrix.mean())
        logger.info("Morgan: %d bits, mean density %.4f", config.morgan_bits, density)

    if "maccs" in config.kinds:
        from rdkit import DataStructs
        from rdkit.Chem import MACCSkeys

        matrix = np.zeros((len(valid_mols), MACCS_BITS), dtype=np.uint8)
        iterator = _maybe_progress(valid_mols, progress, "maccs")
        for i, mol in enumerate(iterator):
            DataStructs.ConvertToNumpyArray(MACCSkeys.GenMACCSKeys(mol), matrix[i])
        blocks.append(pd.DataFrame(matrix, columns=[f"maccs_{i}" for i in range(MACCS_BITS)]))

    features = pd.concat(blocks, axis=1)
    features.index = pd.RangeIndex(len(features))
    return features, valid_mask


def _maybe_progress(items: list[Mol], enabled: bool, label: str) -> Iterable[Mol]:
    """Wrap an iterable in a tqdm bar when asked, and degrade silently when it is absent.

    tqdm is untyped, so the wrapper is re-cast; it is a pass-through iterator and the
    element type is unchanged by construction.
    """
    if not enabled:
        return items
    try:
        from tqdm import tqdm
    except ImportError:  # pragma: no cover - tqdm is a hard dependency, guarded anyway
        return items
    return cast("Iterable[Mol]", tqdm(items, desc=label, unit="mol"))


def murcko_scaffold(smiles: str, *, generic: bool = False) -> str | None:
    """Bemis-Murcko scaffold of a molecule, as canonical SMILES.

    ``generic=True`` additionally strips atom identity and bond order, which merges
    rings that differ only by heteroatom.  The proposal's scaffold split uses the
    non-generic form, matching MoleculeNet; the generic form is available because it
    makes a strictly harder split and is worth reporting as a stress test.

    Returns ``None`` for unparseable input and the empty string for acyclic molecules,
    which genuinely have no scaffold -- the caller must decide whether to pool those
    together or treat each as its own group, and that decision belongs in the splitter.
    """
    _require_rdkit()
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    return murcko_scaffold_for_mol(mol, generic=generic)


def murcko_scaffold_for_mol(mol: Mol, *, generic: bool = False) -> str | None:
    """Scaffold of an already-parsed molecule, tolerating stale ring info.

    Use this when the molecule came out of a standardisation step rather than straight
    from a SMILES string.

    .. warning::

       ``rdMolStandardize.FragmentParent`` and ``Uncharger`` modify a molecule in place
       and leave RDKit's ring information and implicit valences stale.
       ``GetScaffoldForMol`` needs both, and raises a bare ``RuntimeError``
       ("Pre-condition Violation") when they are missing.

       This cost the phase-1 analysis **13,167 of 81,387 rows, 16% of the dataset**.
       The reconnaissance kernel computed the scaffold inside the same ``try`` as the
       standardisation, so every scaffold failure discarded a perfectly valid molecule
       and was counted under ``dropped_unparseable_smiles``.  The molecules were fine;
       the pipeline was wrong.  Worse, the loss was not random: the failures are
       concentrated in charged species and salts, so the surviving dataset was
       systematically depleted of them.

       Re-parsing through canonical SMILES rebuilds what was invalidated, and repaired
       100% of the observed failures.  Measured, not assumed -- see
       ``docs/FINDINGS_PHASE1.md``.
    """
    _require_rdkit()
    from rdkit import Chem, RDLogger
    from rdkit.Chem.Scaffolds import MurckoScaffold

    RDLogger.DisableLog("rdApp.*")

    def finish(scaffold_mol: Mol) -> str:
        if generic:
            scaffold_mol = MurckoScaffold.MakeScaffoldGeneric(scaffold_mol)
        return str(Chem.MolToSmiles(scaffold_mol, canonical=True))

    try:
        return finish(MurckoScaffold.GetScaffoldForMol(mol))
    except Exception:
        logger.debug("scaffold failed on first attempt; retrying via canonical SMILES")

    # Round-trip to rebuild ring info and implicit valences, then retry once.
    try:
        reparsed = Chem.MolFromSmiles(Chem.MolToSmiles(mol))
    except Exception:
        return None
    if reparsed is None:
        return None
    try:
        return finish(MurckoScaffold.GetScaffoldForMol(reparsed))
    except Exception:
        logger.debug("scaffold genuinely unavailable for this structure")
        return None


def tanimoto_matrix(fingerprints: FloatArray, reference: FloatArray) -> FloatArray:
    """Pairwise Tanimoto similarity between two binary fingerprint matrices.

    Computed as ``|A & B| / (|A| + |B| - |A & B|)`` with a dense dot product, which is
    far faster than RDKit's per-pair loop for the applicability-domain check.  Rows that
    are entirely zero have undefined similarity to everything; those yield 0.0, the
    conservative answer, rather than NaN.
    """
    a = np.asarray(fingerprints, dtype=np.float32)
    b = np.asarray(reference, dtype=np.float32)
    if a.ndim != 2 or b.ndim != 2:
        raise ValueError("both inputs must be 2-D matrices")
    if a.shape[1] != b.shape[1]:
        raise ValueError(f"bit-width mismatch: {a.shape[1]} vs {b.shape[1]}")

    intersection = a @ b.T
    popcount_a = a.sum(axis=1, keepdims=True)
    popcount_b = b.sum(axis=1, keepdims=True).T
    union = popcount_a + popcount_b - intersection
    with np.errstate(divide="ignore", invalid="ignore"):
        similarity = np.where(union > 0, intersection / union, 0.0)
    return similarity.astype(np.float32)


__all__ = [
    "DEFAULT_MORGAN_BITS",
    "DEFAULT_MORGAN_RADIUS",
    "EXCLUDED_DESCRIPTORS",
    "MACCS_BITS",
    "FeatureKind",
    "FeaturiserConfig",
    "compute_descriptors",
    "descriptor_names",
    "featurise_smiles",
    "murcko_scaffold",
    "murcko_scaffold_for_mol",
    "tanimoto_matrix",
]
