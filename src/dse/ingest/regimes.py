"""Separate the delayed-death campaign from other assays in the ChEMBL pull.

The campaign measures a specific apicoplast phenotype. The observed 0.6%
compound overlap is too small to calibrate the regimes against each other.
The split preserves provenance and gives no basis for pooling with a regime indicator.
"""

from __future__ import annotations

from collections.abc import Collection
from enum import StrEnum
from typing import Final, TypedDict

import numpy as np
import pandas as pd

from dse.contracts.schemas import DEFAULT_ACTIVITY_THRESHOLD
from dse.ingest.censoring import derive_exact_pchembl


class Regime(StrEnum):
    """Experimental provenance within the ChEMBL pull."""

    CURATED = "curated"
    SCREEN = "screen"
    UNKNOWN = "unknown"


#: The ChEMBL document whose assays constitute the screening campaign.
SCREEN_DOCUMENT_IDS: Final[frozenset[str]] = frozenset({"CHEMBL1201862"})
#: Campaign assays known when the pull was audited.
SCREEN_ASSAY_IDS: Final[frozenset[str]] = frozenset(
    {"CHEMBL1794345", "CHEMBL1794580", "CHEMBL1614221", "CHEMBL1614045"}
)


class _RegimeCounts(TypedDict):
    records: int
    assays: int
    molecules: int


class _Comparison(TypedDict):
    n_paired: int
    mean_bias: float | None
    median_bias: float | None
    sd_difference: float | None
    fraction_over_0_3: float | None
    fraction_over_1_0: float | None
    pearson_r: float | None
    kendall_tau: float | None
    binary_agreement: float | None
    both_active: int
    both_inactive: int
    curated_active_screen_inactive: int
    curated_inactive_screen_active: int


def _identifier(frame: pd.DataFrame, column: str) -> pd.Series:
    """Read identifier text, treating blank values as missing."""
    values = frame.get(column, pd.Series(pd.NA, index=frame.index, dtype="string"))
    values = values.astype("string").str.strip()
    return values.replace("", pd.NA)


def label_regimes(
    frame: pd.DataFrame,
    *,
    document_ids: Collection[str] | None = None,
    assay_ids: Collection[str] | None = None,
) -> pd.Series:
    """Label assay-level records in a ChEMBL pull or a projection of it.

    Parameters
    ----------
    frame : pd.DataFrame
        Activity records. Use ``document_id`` or ChEMBL's ``document_chembl_id``
        when available. Where document provenance is unavailable, use ``assay_id``.
        Rows explicitly attributed to another source are unknown.
    document_ids, assay_ids : Collection of str, optional
        Replacement sets of screening campaign IDs. None uses the built-in sets.

    Returns
    -------
    pd.Series
        Regime labels aligned to the input index. A usable document ID wins over
        the assay ID. Other identifiable ChEMBL records are curated within this
        pull. Rows without usable provenance are unknown.
    """
    screen_documents = SCREEN_DOCUMENT_IDS if document_ids is None else document_ids
    screen_assays = SCREEN_ASSAY_IDS if assay_ids is None else assay_ids

    document = _identifier(frame, "document_id")
    document_known = document.isin(screen_documents) | document.str.fullmatch(
        r"CHEMBL[0-9]+", na=False
    )
    if "document_chembl_id" in frame.columns:
        document = document.where(document_known, _identifier(frame, "document_chembl_id"))
        document_known = document.isin(screen_documents) | document.str.fullmatch(
            r"CHEMBL[0-9]+", na=False
        )

    assay = _identifier(frame, "assay_id")
    assay_known = assay.isin(screen_assays) | assay.str.fullmatch(r"CHEMBL[0-9]+", na=False)
    source = _identifier(frame, "source")
    chembl = source.isna() | source.str.casefold().eq("chembl")

    screen = document.isin(screen_documents) | (~document_known & assay.isin(screen_assays))
    labels = pd.Series(Regime.UNKNOWN, index=frame.index, dtype="object", name="regime")
    labels.loc[chembl & (document_known | assay_known)] = Regime.CURATED
    labels.loc[chembl & screen] = Regime.SCREEN
    return labels


def split_regimes(frame: pd.DataFrame) -> dict[Regime, pd.DataFrame]:
    """Partition the input into independent subsets, including empty regimes."""
    labels = label_regimes(frame)
    return {regime: frame.loc[labels.eq(regime)].copy() for regime in Regime}


def regime_summary(frame: pd.DataFrame) -> dict[Regime, _RegimeCounts]:
    """Count records, distinct assay IDs and distinct molecule IDs per regime.

    Null or blank identifiers do not count toward assay or molecule totals.
    A projected-out identifier column contributes zero to its count.
    """
    return {
        regime: {
            "records": len(subset),
            "assays": _identifier(subset, "assay_id").nunique(),
            "molecules": _identifier(subset, "molecule_id").nunique(),
        }
        for regime, subset in split_regimes(frame).items()
    }


def overlap_molecules(frame: pd.DataFrame) -> pd.Index:
    """Return distinct molecule IDs present in both regimes, including censored rows."""
    labels = label_regimes(frame)
    molecules = _identifier(frame, "molecule_id")
    curated = pd.Index(molecules[labels.eq(Regime.CURATED)].dropna().unique())
    screen = pd.Index(molecules[labels.eq(Regime.SCREEN)].dropna().unique())
    return curated.intersection(screen, sort=False)


def compare_regimes(
    frame: pd.DataFrame, *, threshold: float = DEFAULT_ACTIVITY_THRESHOLD
) -> _Comparison:
    """Measure paired potency and binary agreement by raw ChEMBL molecule ID.

    Parameters
    ----------
    frame : pd.DataFrame
        Assay-level records with ``molecule_id`` and ``standard_relation``.
        Exact rows have relation "=" or null. Use the supplied pChEMBL where
        available and recover missing values from convertible concentrations.
    threshold : float, default 6.0
        A median pChEMBL at or above this cut counts as active.

    Returns
    -------
    dict
        Pair count, curated-minus-screen bias, sample SD of the differences,
        fractions beyond 0.3 and 1.0 log units, Pearson r, Kendall tau-b, binary
        agreement and the four confusion counts. Undefined statistics are None.

    Notes
    -----
    Censored bounds are excluded because they constrain potency without measuring
    a point value. Approximate measurements are also excluded. A missing relation
    column cannot establish which rows are exact. Replicates may be skewed, so
    take the median per molecule per regime for robustness to a single bad value.
    The observed 0.6% compound overlap gives too little shared evidence to
    calibrate the two regimes or justify pooling with a regime indicator.
    """
    pairs = _paired_medians(frame)
    curated = pairs[Regime.CURATED]
    screen = pairs[Regime.SCREEN]
    differences = curated - screen
    absolute = differences.abs()
    curated_active = curated.ge(threshold)
    screen_active = screen.ge(threshold)
    n_paired = len(pairs)
    variable = curated.nunique() > 1 and screen.nunique() > 1

    # Allow for floating-point subtraction at the exact log-unit cutoffs.
    over_0_3 = absolute.gt(0.3) & ~np.isclose(absolute, 0.3, rtol=0, atol=1e-12)
    over_1_0 = absolute.gt(1.0) & ~np.isclose(absolute, 1.0, rtol=0, atol=1e-12)
    return {
        "n_paired": n_paired,
        "mean_bias": float(differences.mean()) if n_paired else None,
        "median_bias": float(differences.median()) if n_paired else None,
        "sd_difference": float(differences.std(ddof=1)) if n_paired > 1 else None,
        "fraction_over_0_3": float(over_0_3.mean()) if n_paired else None,
        "fraction_over_1_0": float(over_1_0.mean()) if n_paired else None,
        "pearson_r": float(curated.corr(screen)) if variable else None,
        "kendall_tau": float(curated.corr(screen, method="kendall")) if variable else None,
        "binary_agreement": float(curated_active.eq(screen_active).mean()) if n_paired else None,
        "both_active": int((curated_active & screen_active).sum()),
        "both_inactive": int((~curated_active & ~screen_active).sum()),
        "curated_active_screen_inactive": int((curated_active & ~screen_active).sum()),
        "curated_inactive_screen_active": int((~curated_active & screen_active).sum()),
    }


def _paired_medians(frame: pd.DataFrame) -> pd.DataFrame:
    """Match the exact per-regime medians, keeping one pair per molecule."""
    regimes = [Regime.CURATED, Regime.SCREEN]
    if not {"standard_relation", "molecule_id"}.issubset(frame.columns):
        return pd.DataFrame(columns=pd.Index(regimes), dtype="float64")

    labels = label_regimes(frame)
    relations = frame["standard_relation"].astype("string").str.strip()
    exact = labels.isin(regimes) & (relations.isna() | relations.eq("="))
    measurements = frame.loc[exact]
    supplied = pd.to_numeric(
        measurements.get("pchembl_value", pd.Series(np.nan, index=measurements.index)),
        errors="coerce",
    ).astype("float64")
    potency = supplied.fillna(derive_exact_pchembl(measurements))
    medians = (
        pd.DataFrame(
            {
                "molecule_id": _identifier(measurements, "molecule_id"),
                "regime": labels.loc[exact],
                "potency": potency.where(np.isfinite(potency)),
            }
        )
        .dropna()
        .groupby(["molecule_id", "regime"], sort=False)["potency"]
        .median()
    )
    return medians.unstack().reindex(columns=pd.Index(regimes)).dropna()
