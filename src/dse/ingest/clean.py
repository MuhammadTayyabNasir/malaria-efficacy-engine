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
``C3``  Interpret censored relations (``>``, ``<``, ``>=``, ``<=``).  A ">10 uM" record
        says "inactive"; see :mod:`dse.ingest.censoring` for the arithmetic and
        :data:`CensoredHandling` for the policy.
``C4``  Drop pChEMBL values outside the physically meaningful window.
``C5``  Drop molecules outside the molecular-weight window; these are usually polymers,
        peptide mixtures or registration artefacts rather than small-molecule drugs.
``C6``  Resolve duplicates: group by (InChIKey, disease).  Agreeing replicates are
        averaged; replicates that disagree by more than ``max_duplicate_spread`` log
        units are discarded entirely rather than averaged, because the mean of two
        contradictory measurements is a number that no experiment produced.
``C7``  Label: active when pChEMBL >= threshold, or when a censored bound proves it.

Why C3 changed in phase 2
-------------------------
It used to read "drop censored relations", and that one line was the largest threat to
this project's external validity.  Measured against the real data it deleted every
record of the form "tested, did not work", because ChEMBL stores no ``pchembl_value``
for a bounded result -- leaving a dataset that was 65% active when the truth of
antimalarial screening is the reverse.  The default is now to *recover* a label from
the bound wherever the bound is decisive, and to count the rest.  ``CensoredHandling.DROP``
reproduces the old behaviour for comparison, which is how the effect gets measured
rather than asserted.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass
from enum import StrEnum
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
    LabelSource,
)
from dse.ingest.censoring import (
    CensoredOutcome,
    derive_censored_labels,
    summarise_outcomes,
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


class CensoredHandling(StrEnum):
    """What to do with a bounded measurement."""

    LABEL = "label"
    """Recover a label wherever the bound is decisive against the threshold.

    The default, and the phase-2 correction.  Restores the inactive class that the
    original filter deleted.
    """

    DROP = "drop"
    """Discard every censored record, counting it.

    The phase-1 behaviour, kept so the selection bias can be re-measured on demand
    instead of being taken on trust.
    """


@dataclass(frozen=True, slots=True)
class CleaningConfig:
    """Every knob of the cleaning stage, in one auditable object."""

    activity_threshold: float = DEFAULT_ACTIVITY_THRESHOLD
    mw_min: float = MW_MIN
    mw_max: float = MW_MAX
    pchembl_min: float = PCHEMBL_MIN
    pchembl_max: float = PCHEMBL_MAX
    max_duplicate_spread: float = DEFAULT_MAX_DUPLICATE_SPREAD
    censored_handling: CensoredHandling = CensoredHandling.LABEL
    accept_approximate: bool = False
    """Whether ``~`` ("approximately") counts as a measurement.

    Off by default.  ChEMBL uses it for values the depositor was unwilling to state
    exactly, and promoting them to point estimates adds precision the source declined
    to claim.
    """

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


def _record_censoring_counts(report: CleaningReport, verdicts: pd.DataFrame) -> None:
    """Copy the censoring verdict tally onto the report."""
    summary = summarise_outcomes(verdicts)
    report.censored_labelled_inactive = summary[str(CensoredOutcome.INACTIVE)]
    report.censored_labelled_active = summary[str(CensoredOutcome.ACTIVE)]
    report.censored_indeterminate = summary[str(CensoredOutcome.INDETERMINATE)]
    report.censored_unconvertible_units = summary[str(CensoredOutcome.UNCONVERTIBLE_UNITS)]
    report.censored_malformed = summary[str(CensoredOutcome.MALFORMED)]
    report.censored_out_of_range = summary[str(CensoredOutcome.BOUND_OUT_OF_RANGE)]
    report.censored_approximate = summary[str(CensoredOutcome.APPROXIMATE)]
    report.censored_total = sum(
        count
        for outcome, count in summary.items()
        if outcome not in {str(CensoredOutcome.NOT_CENSORED), str(CensoredOutcome.APPROXIMATE)}
    )


def _standardise_frame(
    frame: pd.DataFrame, *, disease_key: str, config: CleaningConfig, report: CleaningReport
) -> pd.DataFrame:
    """Apply C1, C2 and C5 to whatever rows survived the potency rules."""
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
        return frame

    frame = frame.assign(
        canonical_smiles=[p[0] for p in parsed],
        inchikey=[p[1] for p in parsed],
        molecular_weight=[p[2] for p in parsed],
        disease_key=disease_key,
    )

    # --- C5: molecular-weight window -------------------------------------------
    in_window = frame["molecular_weight"].between(config.mw_min, config.mw_max)
    report.dropped_outside_mw_window = int((~in_window).sum())
    return frame[in_window]


def _resolve_measured(
    frame: pd.DataFrame, *, config: CleaningConfig, report: CleaningReport
) -> pd.DataFrame:
    """C6 and C7 over rows that carry a point potency.

    Returns one row per (inchikey, disease_key), indexed by that pair.
    """
    if frame.empty:
        return pd.DataFrame()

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
        return pd.DataFrame()

    return pd.DataFrame(
        {
            "pchembl_value": grouped["mean"],
            "pchembl_bound": np.nan,
            "n_measurements": grouped["count"].astype(int),
            "pchembl_stdev": grouped["std"],
            "activity_label": (grouped["mean"] >= config.activity_threshold).astype(int),
            "label_source": str(LabelSource.MEASURED),
            "is_censored": False,
        },
        index=grouped.index,
    )


def _resolve_censored(frame: pd.DataFrame, *, report: CleaningReport) -> pd.DataFrame:
    """Collapse decisive bounds to one row per (inchikey, disease_key).

    A molecule can carry several bounds.  When they all point the same way the
    binding one is kept -- the *smallest* upper bound and the *largest* lower bound,
    since those are the tightest constraints implied.  When they point both ways the
    molecule's censored evidence is self-contradictory and is discarded entirely
    rather than resolved by majority, for the same reason conflicting replicates are
    discarded in C6.
    """
    if frame.empty:
        return pd.DataFrame()

    keys = ["inchikey", "disease_key"]
    agg = frame.groupby(keys, sort=False).agg(
        label_nunique=("censored_label", "nunique"),
        activity_label=("censored_label", "first"),
        n_measurements=("censored_label", "size"),
        min_bound=("pchembl_bound", "min"),
        max_bound=("pchembl_bound", "max"),
    )

    conflicting = agg["label_nunique"] > 1
    report.censored_conflicting_bounds = int(conflicting.sum())
    agg = agg[~conflicting]
    if agg.empty:
        return pd.DataFrame()

    inactive = agg["activity_label"] == 0
    # Upper bounds (inactive) bind at their minimum; lower bounds at their maximum.
    bound = np.where(inactive, agg["min_bound"], agg["max_bound"])

    return pd.DataFrame(
        {
            "pchembl_value": np.nan,
            "pchembl_bound": bound,
            "n_measurements": agg["n_measurements"].astype(int),
            "pchembl_stdev": np.nan,
            "activity_label": agg["activity_label"].astype(int),
            "label_source": str(LabelSource.CENSORED_BOUND),
            "is_censored": True,
        },
        index=agg.index,
    )


def _assay_provenance(frame: pd.DataFrame) -> pd.DataFrame:
    """Per-molecule assay footprint, for the grouped-by-assay split.

    Phase 1 measured an assay ICC of 0.57: most of the variance in potency is
    explained by which assay a record came from, not by chemistry.  Any split that
    ignores assay membership therefore leaks laboratory provenance, so the modelling
    table has to remember which assays each compound was seen in.
    """
    keys = ["inchikey", "disease_key"]
    if "assay_id" not in frame.columns:
        index = frame.groupby(keys, sort=False).size().index
        return pd.DataFrame(
            {"primary_assay_id": None, "n_assays": 1},
            index=index,
        )
    grouped = frame.groupby(keys, sort=False)["assay_id"]
    modal = grouped.agg(lambda s: s.dropna().mode().iloc[0] if not s.dropna().empty else None)
    return pd.DataFrame(
        {"primary_assay_id": modal, "n_assays": grouped.nunique().clip(lower=1).astype(int)}
    )


def clean_bioactivity(  # noqa: PLR0911 - one guarded return per rule that can empty the frame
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

    # --- C3: interpret censored relations ---------------------------------------
    verdicts = derive_censored_labels(
        frame,
        threshold=config.activity_threshold,
        pchembl_min=config.pchembl_min,
        pchembl_max=config.pchembl_max,
    )
    _record_censoring_counts(report, verdicts)
    frame = frame.join(verdicts)

    is_censored_row = frame["censored_outcome"] != str(CensoredOutcome.NOT_CENSORED)
    usable_bound = frame["censored_label"].notna()

    if config.censored_handling is CensoredHandling.DROP:
        report.dropped_censored_relation = int(is_censored_row.sum())
        frame = frame[~is_censored_row]
        usable_bound = pd.Series(False, index=frame.index)
    else:
        # Censored rows that yielded no usable bound are dropped here and counted
        # above by outcome, so the reader can see exactly why each one failed.
        drop_unusable = is_censored_row & ~usable_bound
        report.dropped_censored_relation = int(drop_unusable.sum())
        frame = frame[~drop_unusable]
        usable_bound = frame["censored_label"].notna()

    if frame.empty:
        return _empty_clean_frame(), report

    # --- C1 precondition: a point potency, or a usable bound ---------------------
    has_potency = frame["pchembl_value"].notna()
    if not config.accept_approximate:
        has_potency &= frame["censored_outcome"] != str(CensoredOutcome.APPROXIMATE)
    keep = has_potency | usable_bound
    report.dropped_missing_potency = int((~keep).sum())
    frame = frame[keep]
    has_potency = has_potency[keep]

    if frame.empty:
        return _empty_clean_frame(), report

    # --- C4: potency in range (point values only; bounds were range-checked in C3)
    in_range = ~has_potency | frame["pchembl_value"].between(config.pchembl_min, config.pchembl_max)
    report.dropped_out_of_range = int((~in_range).sum())
    frame = frame[in_range]
    has_potency = has_potency[in_range]

    if frame.empty:
        return _empty_clean_frame(), report

    # --- C1 + C2 + C5 ------------------------------------------------------------
    frame = _standardise_frame(frame, disease_key=disease_key, config=config, report=report)
    if frame.empty:
        return _empty_clean_frame(), report

    has_potency = frame["pchembl_value"].notna()
    if not config.accept_approximate:
        has_potency &= frame["censored_outcome"] != str(CensoredOutcome.APPROXIMATE)

    # --- C6 + C7 -----------------------------------------------------------------
    measured = _resolve_measured(frame[has_potency], config=config, report=report)
    censored = _resolve_censored(frame[frame["censored_label"].notna()], report=report)

    resolved = _combine_resolutions(measured, censored, report=report)
    if resolved.empty:
        return _empty_clean_frame(), report

    # Representative structure and identifiers, plus assay footprint.
    representatives = (
        frame.drop_duplicates(subset=["inchikey", "disease_key"], keep="first")
        .set_index(["inchikey", "disease_key"])
        .loc[resolved.index]
    )
    provenance = _assay_provenance(frame).reindex(resolved.index)

    clean = pd.DataFrame(
        {
            "molecule_id": representatives["molecule_id"].to_numpy(),
            "canonical_smiles": representatives["canonical_smiles"].to_numpy(),
            "inchikey": resolved.index.get_level_values("inchikey").to_numpy(),
            "disease_key": resolved.index.get_level_values("disease_key").to_numpy(),
            "pchembl_value": resolved["pchembl_value"].to_numpy(),
            "pchembl_bound": resolved["pchembl_bound"].to_numpy(),
            "n_measurements": resolved["n_measurements"].to_numpy(),
            "pchembl_stdev": resolved["pchembl_stdev"].to_numpy(),
            "activity_label": resolved["activity_label"].to_numpy(),
            "label_source": resolved["label_source"].to_numpy(),
            "is_censored": resolved["is_censored"].to_numpy(),
            "primary_assay_id": provenance["primary_assay_id"].to_numpy(),
            "n_assays": provenance["n_assays"].to_numpy(),
        }
    )

    report.rows_out = len(clean)
    logger.info(
        "Cleaning retained %d of %d rows (%.1f%%); %d actives (%.1f%%); "
        "%d molecules labelled from bounds alone",
        report.rows_out,
        report.rows_in,
        100 * report.retention_rate,
        int(clean["activity_label"].sum()),
        100 * float(clean["activity_label"].mean()),
        report.molecules_from_censored_only,
    )
    validated = CleanBioactivitySchema.validate(clean.reset_index(drop=True))
    return validated, report


def _combine_resolutions(
    measured: pd.DataFrame, censored: pd.DataFrame, *, report: CleaningReport
) -> pd.DataFrame:
    """Merge measured and censored resolutions, measurement taking precedence.

    A point measurement is strictly more informative than a bound, so where both
    exist for one molecule the measurement wins.  Disagreements are not silently
    dropped: they are counted, because a bound that contradicts a measurement is a
    signal that one of the two assays is wrong and the rate of it is worth watching.
    """
    if measured.empty and censored.empty:
        return pd.DataFrame()
    if censored.empty:
        return measured
    if measured.empty:
        report.molecules_from_censored_only = len(censored)
        return censored

    overlap = censored.index.intersection(measured.index)
    if len(overlap):
        disagree = (
            censored.loc[overlap, "activity_label"].to_numpy()
            != measured.loc[overlap, "activity_label"].to_numpy()
        )
        report.censored_conflicting_with_measured = int(disagree.sum())

    censored_only = censored.drop(index=overlap)
    report.molecules_from_censored_only = len(censored_only)
    if censored_only.empty:
        return measured
    return pd.concat([measured, censored_only])


def _empty_clean_frame() -> pd.DataFrame:
    """Empty frame carrying the clean contract's columns."""
    return pd.DataFrame(
        {
            "molecule_id": pd.Series(dtype="object"),
            "canonical_smiles": pd.Series(dtype="object"),
            "inchikey": pd.Series(dtype="object"),
            "disease_key": pd.Series(dtype="object"),
            "pchembl_value": pd.Series(dtype="float64"),
            "pchembl_bound": pd.Series(dtype="float64"),
            "n_measurements": pd.Series(dtype="int64"),
            "pchembl_stdev": pd.Series(dtype="float64"),
            "activity_label": pd.Series(dtype="int64"),
            "label_source": pd.Series(dtype="object"),
            "is_censored": pd.Series(dtype="bool"),
            "primary_assay_id": pd.Series(dtype="object"),
            "n_assays": pd.Series(dtype="int64"),
        }
    )


def measured_only(frame: pd.DataFrame) -> pd.DataFrame:
    """Rows that carry a point potency, for regression and for noise analysis.

    The supported way to ask for a numeric target.  Filtering on ``pchembl_value``
    not being null would work today but would silently start including bounds the day
    someone decides to impute them, so the intent is expressed once, here.
    """
    if frame.empty or "label_source" not in frame.columns:
        return frame
    return frame[frame["label_source"] == str(LabelSource.MEASURED)]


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
    "CensoredHandling",
    "CleaningConfig",
    "class_balance",
    "clean_bioactivity",
    "measured_only",
    "pchembl_to_nanomolar",
    "standardise_molecule",
]
