"""Stage 2: standardise, deduplicate and label raw bioactivity records.

This is the stage the proposal calls "Handling Messy Data" (S4.7.4).  Every decision it
makes is a judgement call, so every decision is (a) written down as a named rule, (b)
counted into a :class:`~dse.contracts.schemas.CleaningReport`, and (c) reversible by
configuration.  A cleaning step that cannot say how many rows it removed is a silent
bias generator.

Rules applied, in order
----------------------
``C1``  Parse the SMILES with RDKit; drop what will not parse.
``C2``  Standardise: strip salts, neutralise charges, canonicalise tautomer-insensitively,
        and emit a canonical SMILES plus an InChIKey as the molecular identity.
``C3``  Drop censored relations (``>``, ``<``, ``>=``, ``<=``, ``~``).  A ">10 uM" record
        says "inactive" but carries no usable number, and silently treating the bound as
        a measurement inflates the inactive class with fake precision.
``C4``  Drop pChEMBL values outside the physically meaningful window.
``C5``  Drop molecules outside the molecular-weight window; these are usually polymers,
        peptide mixtures or registration artefacts rather than small-molecule drugs.
``C6``  Resolve duplicates: group by (InChIKey, disease).  Agreeing replicates are
        averaged; replicates that disagree by more than ``max_duplicate_spread`` log
        units are discarded entirely rather than averaged, because the mean of two
        contradictory measurements is a number that no experiment produced.
``C7``  Label: active when pChEMBL >= threshold.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass
from typing import TYPE_CHECKING, Final

import numpy as np
import numpy.typing as npt
import pandas as pd

from dse.contracts.schemas import (
    DEFAULT_ACTIVITY_THRESHOLD,
    MW_MAX,
    MW_MIN,
    PCHEMBL_MAX,
    PCHEMBL_MIN,
    CleanBioactivitySchema,
    CleaningReport,
)

if TYPE_CHECKING:  # pragma: no cover
    from rdkit.Chem import Mol

logger = logging.getLogger(__name__)

# Precise array aliases: mypy strict rejects a bare np.ndarray as an unparameterised
# generic, and the imprecision hides real shape/dtype mistakes.
FloatArray = npt.NDArray[np.float64]
IntArray = npt.NDArray[np.int64]
BoolArray = npt.NDArray[np.bool_]


#: Relations that denote a bounded, not an exact, measurement.
CENSORED_RELATIONS: Final[frozenset[str]] = frozenset({">", "<", ">=", "<=", "~", ">>", "<<"})

#: Default maximum spread, in log units, tolerated between replicate measurements.
#: One log unit is a tenfold disagreement in potency.  Replicates that disagree by more
#: than that are not replicates.
DEFAULT_MAX_DUPLICATE_SPREAD: Final[float] = 1.0

#: An InChIKey is always 27 characters: 14-10-1 blocks joined by hyphens.
INCHIKEY_LENGTH: Final[int] = 27


@dataclass(frozen=True, slots=True)
class CleaningConfig:
    """Every knob of the cleaning stage, in one auditable object."""

    activity_threshold: float = DEFAULT_ACTIVITY_THRESHOLD
    mw_min: float = MW_MIN
    mw_max: float = MW_MAX
    pchembl_min: float = PCHEMBL_MIN
    pchembl_max: float = PCHEMBL_MAX
    max_duplicate_spread: float = DEFAULT_MAX_DUPLICATE_SPREAD
    drop_censored: bool = True
    strip_salts: bool = True

    def __post_init__(self) -> None:
        if not self.pchembl_min <= self.activity_threshold <= self.pchembl_max:
            raise ValueError(
                f"activity_threshold {self.activity_threshold} must lie within "
                f"[{self.pchembl_min}, {self.pchembl_max}]"
            )
        if self.mw_min >= self.mw_max:
            raise ValueError(f"mw_min {self.mw_min} must be below mw_max {self.mw_max}")
        if self.max_duplicate_spread < 0:
            raise ValueError("max_duplicate_spread must not be negative")


def _require_rdkit() -> None:
    try:
        import rdkit  # noqa: F401
    except ImportError as exc:  # pragma: no cover - environment dependent
        raise ImportError(
            "RDKit is required for the cleaning stage. Install it with "
            "`pip install rdkit` or use the project's pinned requirements."
        ) from exc


def standardise_molecule(smiles: str, *, strip_salts: bool = True) -> tuple[str, str, float] | None:
    """Standardise one SMILES.

    Returns ``(canonical_smiles, inchikey, molecular_weight)``, or ``None`` when the
    structure will not parse.

    Salt stripping keeps the largest organic fragment.  This is the convention ChEMBL
    itself uses for its parent structures, and it matters: chloroquine and chloroquine
    diphosphate are the same drug and must not become two training rows with different
    descriptors.
    """
    _require_rdkit()
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Descriptors
    from rdkit.Chem.MolStandardize import rdMolStandardize

    RDLogger.DisableLog("rdApp.*")  # RDKit chatters on every malformed input

    mol: Mol | None = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None

    try:
        if strip_salts:
            mol = rdMolStandardize.FragmentParent(mol)
        if mol is None or mol.GetNumAtoms() == 0:
            return None
        mol = rdMolStandardize.Uncharger().uncharge(mol)
        if mol is None or mol.GetNumAtoms() == 0:
            return None
        canonical = Chem.MolToSmiles(mol, canonical=True)
        inchikey = Chem.MolToInchiKey(mol)
        weight = float(Descriptors.MolWt(mol))
    except Exception:
        logger.debug("Standardisation failed for SMILES %r", smiles[:120])
        return None

    if not canonical or not inchikey or len(inchikey) != INCHIKEY_LENGTH:
        return None
    return canonical, inchikey, weight


def clean_bioactivity(
    raw: pd.DataFrame,
    *,
    disease_key: str,
    config: CleaningConfig | None = None,
) -> tuple[pd.DataFrame, CleaningReport]:
    """Apply rules C1-C7 and return the clean table alongside its audit report.

    The report is not optional output.  Callers are expected to persist it next to the
    dataset, because the retention rate is the single most useful signal that an
    upstream source has changed shape.
    """
    config = config or CleaningConfig()
    report = CleaningReport(rows_in=len(raw), rows_out=0)

    if raw.empty:
        return _empty_clean_frame(), report

    frame = raw.copy()

    # --- C3: censored relations -------------------------------------------------
    if config.drop_censored:
        relation = frame["standard_relation"].fillna("=").astype(str).str.strip()
        censored = relation.isin(CENSORED_RELATIONS)
        report.dropped_censored_relation = int(censored.sum())
        frame = frame[~censored]

    # --- C1 precondition: potency present --------------------------------------
    missing_potency = frame["pchembl_value"].isna()
    report.dropped_missing_potency = int(missing_potency.sum())
    frame = frame[~missing_potency]

    # --- C4: potency in range ---------------------------------------------------
    in_range = frame["pchembl_value"].between(config.pchembl_min, config.pchembl_max)
    report.dropped_out_of_range = int((~in_range).sum())
    frame = frame[in_range]

    if frame.empty:
        return _empty_clean_frame(), report

    # --- C1 + C2: parse and standardise ----------------------------------------
    # Standardise each distinct SMILES once, not once per row.  On the malaria pull
    # this is roughly a fivefold saving and it keeps the stage inside a coffee break.
    unique_smiles = frame["smiles"].dropna().unique()
    logger.info("Standardising %d unique structures from %d rows", len(unique_smiles), len(frame))
    lookup: dict[str, tuple[str, str, float]] = {}
    for smi in unique_smiles:
        result = standardise_molecule(str(smi), strip_salts=config.strip_salts)
        if result is not None:
            lookup[str(smi)] = result

    parsed = frame["smiles"].map(lambda s: lookup.get(str(s)) if pd.notna(s) else None)
    unparseable = parsed.isna()
    report.dropped_unparseable_smiles = int(unparseable.sum())
    frame = frame[~unparseable]
    parsed = parsed[~unparseable]

    if frame.empty:
        return _empty_clean_frame(), report

    frame = frame.assign(
        canonical_smiles=[p[0] for p in parsed],
        inchikey=[p[1] for p in parsed],
        molecular_weight=[p[2] for p in parsed],
        disease_key=disease_key,
    )

    # --- C5: molecular-weight window -------------------------------------------
    in_window = frame["molecular_weight"].between(config.mw_min, config.mw_max)
    report.dropped_outside_mw_window = int((~in_window).sum())
    frame = frame[in_window]

    if frame.empty:
        return _empty_clean_frame(), report

    # --- C6: resolve duplicates -------------------------------------------------
    grouped = frame.groupby(["inchikey", "disease_key"], sort=False)["pchembl_value"].agg(
        ["mean", "std", "count", "min", "max"]
    )
    grouped["std"] = grouped["std"].fillna(0.0)
    spread = grouped["max"] - grouped["min"]

    conflicting = (grouped["count"] > 1) & (spread > config.max_duplicate_spread)
    report.discarded_conflicting_duplicates = int(conflicting.sum())
    report.merged_duplicates = int(((grouped["count"] > 1) & ~conflicting).sum())
    grouped = grouped[~conflicting]

    if grouped.empty:
        return _empty_clean_frame(), report

    # One representative row per surviving group; the structure is identical by
    # construction, so taking the first is safe.
    representatives = (
        frame.drop_duplicates(subset=["inchikey", "disease_key"], keep="first")
        .set_index(["inchikey", "disease_key"])
        .loc[grouped.index]
    )

    clean = pd.DataFrame(
        {
            "molecule_id": representatives["molecule_id"].to_numpy(),
            "canonical_smiles": representatives["canonical_smiles"].to_numpy(),
            "inchikey": grouped.index.get_level_values("inchikey").to_numpy(),
            "disease_key": grouped.index.get_level_values("disease_key").to_numpy(),
            "pchembl_value": grouped["mean"].to_numpy(),
            "n_measurements": grouped["count"].astype(int).to_numpy(),
            "pchembl_stdev": grouped["std"].to_numpy(),
        }
    )

    # --- C7: label ---------------------------------------------------------------
    clean["activity_label"] = (clean["pchembl_value"] >= config.activity_threshold).astype(int)

    report.rows_out = len(clean)
    logger.info(
        "Cleaning retained %d of %d rows (%.1f%%); %d actives (%.1f%%)",
        report.rows_out,
        report.rows_in,
        100 * report.retention_rate,
        int(clean["activity_label"].sum()),
        100 * float(clean["activity_label"].mean()),
    )
    validated = CleanBioactivitySchema.validate(clean.reset_index(drop=True))
    return validated, report


def _empty_clean_frame() -> pd.DataFrame:
    """Empty frame carrying the clean contract's columns."""
    return pd.DataFrame(
        {
            "molecule_id": pd.Series(dtype="object"),
            "canonical_smiles": pd.Series(dtype="object"),
            "inchikey": pd.Series(dtype="object"),
            "disease_key": pd.Series(dtype="object"),
            "pchembl_value": pd.Series(dtype="float64"),
            "n_measurements": pd.Series(dtype="int64"),
            "pchembl_stdev": pd.Series(dtype="float64"),
            "activity_label": pd.Series(dtype="int64"),
        }
    )


def class_balance(frame: pd.DataFrame, label_column: str = "activity_label") -> dict[str, float]:
    """Report the class balance.  Used by the pipeline's data-quality gate."""
    if frame.empty:
        return {"n": 0.0, "positive_rate": 0.0, "imbalance_ratio": float("inf")}
    positives = float(frame[label_column].sum())
    n = float(len(frame))
    rate = positives / n
    negatives = n - positives
    ratio = float("inf") if positives == 0 else negatives / positives
    return {"n": n, "positive_rate": rate, "imbalance_ratio": ratio}


def pchembl_to_nanomolar(pchembl: float | FloatArray) -> float | FloatArray:
    """Invert the pChEMBL transform back to nanomolar, for human-readable output."""
    return 10.0 ** (9.0 - np.asarray(pchembl, dtype=float))


__all__ = [
    "CENSORED_RELATIONS",
    "DEFAULT_MAX_DUPLICATE_SPREAD",
    "INCHIKEY_LENGTH",
    "CleaningConfig",
    "class_balance",
    "clean_bioactivity",
    "pchembl_to_nanomolar",
    "standardise_molecule",
]
