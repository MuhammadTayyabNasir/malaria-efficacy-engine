"""Recover labels from censored (bounded) potency measurements.

Phase 1 measured a selection bias that dominates every other data problem in this
project: requiring a non-null ``pchembl_value`` silently deleted **every** censored
record, and censored records are overwhelmingly the inactive ones.  A screen that
reports ``IC50 > 10 uM`` is reporting a compound that did not work; ChEMBL stores no
``pchembl_value`` for it because there is no point estimate to store.  Filtering those
rows away left a dataset that was 65% active -- an inversion of the real world, where
the overwhelming majority of screened compounds are inactive.

A model trained on that dataset learns the wrong prior and its apparent accuracy is
measured against the wrong base rate.  This module exists to put the inactives back.

The arithmetic
--------------
pChEMBL is defined as :math:`-\\log_{10}(C)` for a concentration :math:`C` in molar, so
**larger pChEMBL means more potent**.  All of :data:`POTENCY_TYPES` are concentrations
at which an effect is observed, so *smaller concentration* means *more potent*, and the
inequality flips when it crosses the logarithm:

.. math::

   \\text{IC}_{50} > c  \\iff  \\text{pChEMBL} < -\\log_{10}(c)

Hence a ``>`` relation puts an **upper** bound on potency, and a ``<`` relation puts a
**lower** bound on it.  Getting this backwards would relabel every inactive compound as
active, so the direction is derived here once, in one place, and tested exhaustively.

Informative versus indeterminate
--------------------------------
A bound only yields a label when it falls on the decisive side of the activity
threshold.  With a threshold of 6.0:

*   ``IC50 > 10 uM`` gives pChEMBL < 5.0.  Since 5.0 <= 6.0, the compound is **certainly**
    inactive.  Usable.
*   ``IC50 > 1 nM`` gives pChEMBL < 9.0.  The true value could be anywhere from 0 to 9,
    which straddles the threshold.  **Indeterminate** -- it carries no label and is
    counted, not guessed.

Treating an indeterminate bound as inactive would be exactly the "fake precision" that
the cleaning stage was written to avoid.  Only decisive bounds become labels.

Strictness is respected.  ``>`` yields a strict inequality on potency while ``>=``
yields a non-strict one, so the comparison against the threshold differs at the
boundary.  This matters for exactly the records sitting on the cut, which phase 1
showed to be 42% of the dataset.
"""

from __future__ import annotations

import logging
import math
from collections.abc import Sequence
from dataclasses import dataclass
from enum import StrEnum
from typing import Any, Final

import numpy as np
import pandas as pd

from dse.contracts.schemas import PCHEMBL_MAX, PCHEMBL_MIN

logger = logging.getLogger(__name__)

#: Concentration units ChEMBL reports for potency, as a multiplier to molar.
UNIT_TO_MOLAR: Final[dict[str, float]] = {
    "M": 1e0,
    "mM": 1e-3,
    "uM": 1e-6,
    "µM": 1e-6,  # micro sign, as distinct from the letter u
    "μM": 1e-6,  # Greek small letter mu; ChEMBL uses both
    "nM": 1e-9,
    "pM": 1e-12,
    "fM": 1e-15,
}

#: ChEMBL's mass concentration unit, which requires a molecular weight to convert.
MASS_CONCENTRATION_UNIT: Final[str] = "ug.mL-1"

#: Relations that bound potency from above (the compound is *weaker* than the bound).
UPPER_BOUND_RELATIONS: Final[frozenset[str]] = frozenset({">", ">=", ">>"})

#: Relations that bound potency from below (the compound is *stronger* than the bound).
LOWER_BOUND_RELATIONS: Final[frozenset[str]] = frozenset({"<", "<=", "<<"})

#: Relations whose inequality is strict, so the bound itself is excluded.
STRICT_RELATIONS: Final[frozenset[str]] = frozenset({">", ">>", "<", "<<"})

#: ``~`` means "approximately", not "bounded".  It is an imprecise point estimate, so it
#: yields no interval and is handled as its own case rather than as a bound.
APPROXIMATE_RELATIONS: Final[frozenset[str]] = frozenset({"~"})


class CensoredOutcome(StrEnum):
    """Why a censored record did or did not produce a label."""

    INACTIVE = "inactive"
    """The upper bound on potency lies at or below the threshold."""

    ACTIVE = "active"
    """The lower bound on potency lies at or above the threshold."""

    INDETERMINATE = "indeterminate"
    """The bound straddles the threshold, so no label follows from it."""

    UNCONVERTIBLE_UNITS = "unconvertible_units"
    """Units are absent or a concentration bound cannot be converted from them."""

    NOT_CENSORED = "not_censored"
    """Relation is ``=`` or missing; this record is not censored at all."""

    APPROXIMATE = "approximate"
    """Relation is ``~``: an imprecise point value, not a bound."""

    BOUND_OUT_OF_RANGE = "bound_out_of_range"
    """The implied pChEMBL bound is outside the physically meaningful window."""

    MALFORMED = "malformed"
    """Value missing, non-positive or non-finite, so no logarithm exists."""


#: Outcomes that yield a usable training label.
LABEL_BEARING: Final[frozenset[CensoredOutcome]] = frozenset(
    {CensoredOutcome.INACTIVE, CensoredOutcome.ACTIVE}
)


@dataclass(frozen=True, slots=True)
class CensoredLabel:
    """The result of interpreting one censored measurement."""

    outcome: CensoredOutcome
    pchembl_bound: float | None
    """The implied bound on pChEMBL, or ``None`` when none could be computed."""

    label: int | None
    """1 active, 0 inactive, ``None`` when the bound is not decisive."""

    is_upper_bound: bool | None
    """True when potency is bounded from above (a ``>`` relation on concentration)."""


def _column(frame: pd.DataFrame, name: str) -> list[Any]:
    """One column as a plain list, or a list of ``None`` when it is absent.

    ``pandas`` NA values are normalised to ``None`` so :func:`classify_censored` sees
    one spelling of "missing" rather than three.
    """
    if name not in frame.columns:
        return [None] * len(frame)
    return [None if pd.isna(v) else v for v in frame[name]]


def _mass_bound_to_pchembl(value: float, molecular_weight: float | None) -> float | None:
    """Convert micrograms per millilitre using molecular weight in grams per mole."""
    if molecular_weight is None or not math.isfinite(molecular_weight) or molecular_weight <= 0.0:
        return None
    molar = value * 1e-3 / molecular_weight
    if 0.0 < molar < math.inf:
        return -math.log10(molar)
    # Evaluate in log space when the ratio is extreme to avoid overflow or underflow.
    return 3.0 + math.log10(molecular_weight) - math.log10(value)


def bound_to_pchembl(
    value: float | None, units: str | None, *, molecular_weight: float | None = None
) -> float | None:
    """Convert a concentration bound to the pChEMBL scale.

    Mass concentration requires the standardised molecule's weight in grams per mole.
    Returns ``None`` when the units cannot be converted or the value cannot be logged
    (missing, zero, negative or non-finite).
    """
    if value is None or units is None:
        return None
    unit = str(units).strip()
    factor = UNIT_TO_MOLAR.get(unit)
    if factor is None and (unit != MASS_CONCENTRATION_UNIT or molecular_weight is None):
        return None
    try:
        numeric = float(value)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(numeric) or numeric <= 0.0:
        return None
    if factor is None:
        return _mass_bound_to_pchembl(numeric, molecular_weight)
    return -math.log10(numeric * factor)


def classify_censored(  # noqa: PLR0911 - one return per CensoredOutcome, by design
    relation: str | None,
    value: float | None,
    units: str | None,
    *,
    threshold: float,
    molecular_weight: float | None = None,
    pchembl_min: float = PCHEMBL_MIN,
    pchembl_max: float = PCHEMBL_MAX,
) -> CensoredLabel:
    """Interpret one censored measurement against the activity threshold.

    See the module docstring for the direction argument.  In short: a ``>`` relation on
    a concentration bounds potency from above, so it can only ever prove *inactivity*;
    a ``<`` relation can only ever prove *activity*.
    """
    text = "" if relation is None else str(relation).strip()

    if text in APPROXIMATE_RELATIONS:
        return CensoredLabel(CensoredOutcome.APPROXIMATE, None, None, None)

    is_upper = text in UPPER_BOUND_RELATIONS
    is_lower = text in LOWER_BOUND_RELATIONS
    if not (is_upper or is_lower):
        return CensoredLabel(CensoredOutcome.NOT_CENSORED, None, None, None)

    pbound = bound_to_pchembl(value, units, molecular_weight=molecular_weight)
    if pbound is None:
        # Distinguish "units I cannot convert" from "number I cannot log", because the
        # first is a coverage gap in this table and the second is an upstream defect.
        if units is None or UNIT_TO_MOLAR.get(str(units).strip()) is None:
            return CensoredLabel(CensoredOutcome.UNCONVERTIBLE_UNITS, None, None, is_upper)
        return CensoredLabel(CensoredOutcome.MALFORMED, None, None, is_upper)

    if not pchembl_min <= pbound <= pchembl_max:
        return CensoredLabel(CensoredOutcome.BOUND_OUT_OF_RANGE, pbound, None, is_upper)

    strict = text in STRICT_RELATIONS

    if is_upper:
        # pChEMBL < pbound (strict) or <= pbound (non-strict).
        # Inactive means pChEMBL < threshold.
        #   strict:     pChEMBL < pbound <= threshold  =>  pChEMBL < threshold.  OK at equality.
        #   non-strict: pChEMBL <= pbound, so pbound must be strictly below threshold,
        #               otherwise pChEMBL could equal the threshold and be active.
        decisive = pbound <= threshold if strict else pbound < threshold
        if decisive:
            return CensoredLabel(CensoredOutcome.INACTIVE, pbound, 0, True)
        return CensoredLabel(CensoredOutcome.INDETERMINATE, pbound, None, True)

    # Lower bound: pChEMBL > pbound (strict) or >= pbound (non-strict).
    # Active means pChEMBL >= threshold, so pbound >= threshold suffices either way.
    if pbound >= threshold:
        return CensoredLabel(CensoredOutcome.ACTIVE, pbound, 1, False)
    return CensoredLabel(CensoredOutcome.INDETERMINATE, pbound, None, False)


def derive_censored_labels(
    frame: pd.DataFrame,
    *,
    threshold: float,
    molecular_weights: Sequence[float | None] | None = None,
    pchembl_min: float = PCHEMBL_MIN,
    pchembl_max: float = PCHEMBL_MAX,
) -> pd.DataFrame:
    """Classify every row of a raw frame, returning one row of verdict per input row.

    The returned frame carries ``censored_outcome``, ``pchembl_bound``,
    ``censored_label`` and ``is_upper_bound``, indexed like the input so it can be
    joined straight back on.  Rows that are not censored come back as
    :attr:`CensoredOutcome.NOT_CENSORED` rather than being dropped, so the caller can
    account for all of them.

    Optional ``molecular_weights`` are standardised structure weights in frame row order.
    """
    if frame.empty:
        return pd.DataFrame(
            {
                "censored_outcome": pd.Series(dtype="object"),
                "pchembl_bound": pd.Series(dtype="float64"),
                "censored_label": pd.Series(dtype="object"),
                "is_upper_bound": pd.Series(dtype="object"),
            },
            index=frame.index,
        )

    # A frame that carries only ``standard_relation`` is accepted: the missing columns
    # are read as nulls, so its censored rows resolve to "no usable bound" and are
    # dropped and counted rather than crashing.  Tightening this into a hard
    # requirement would be an unannounced API break for every caller holding a
    # projection of the raw table.
    relations = _column(frame, "standard_relation")
    values = _column(frame, "standard_value")
    units = _column(frame, "standard_units")
    weights = [None] * len(frame) if molecular_weights is None else molecular_weights

    verdicts = [
        classify_censored(
            row_relation,
            row_value,
            row_units,
            threshold=threshold,
            molecular_weight=weight,
            pchembl_min=pchembl_min,
            pchembl_max=pchembl_max,
        )
        for row_relation, row_value, row_units, weight in zip(
            relations, values, units, weights, strict=True
        )
    ]
    return pd.DataFrame(
        {
            "censored_outcome": [str(v.outcome) for v in verdicts],
            "pchembl_bound": [
                np.nan if v.pchembl_bound is None else v.pchembl_bound for v in verdicts
            ],
            "censored_label": [v.label for v in verdicts],
            "is_upper_bound": [v.is_upper_bound for v in verdicts],
        },
        index=frame.index,
    )


def derive_exact_pchembl(
    frame: pd.DataFrame,
    *,
    pchembl_min: float = PCHEMBL_MIN,
    pchembl_max: float = PCHEMBL_MAX,
) -> pd.Series:
    """Compute pChEMBL for exact measurements that ChEMBL left un-converted.

    ChEMBL populates ``pchembl_value`` for only a fraction of its activity records.
    Most notably it leaves it null for high-throughput ``Potency`` readouts imported
    from screening campaigns, even when ``standard_value`` holds a perfectly good
    nanomolar concentration and ``standard_relation`` is exact.

    **This is the dominant selection bias in the dataset, larger by an order of
    magnitude than the censored-record problem.**  Measured on the full
    *P. falciparum* pull of 410,250 records:

    ======================================  =========
    Population                              Records
    ======================================  =========
    ``pchembl_value`` present (phase 1)        81,387
    Censored, recoverable from a bound         13,760
    **Exact, nM, pChEMBL simply not set**   **306,889**
    ======================================  =========

    That third group is 75% of the data and only **10.9% active** at a pChEMBL cut of
    6.0, against 63.7% in the phase-1 subset.  Excluding it is what made the dataset
    look active-heavy; it is where the inactives live.

    Validation
    ----------
    The conversion is not assumed to match ChEMBL's.  On all 81,387 records where
    ChEMBL supplies *both* a ``pchembl_value`` and a nanomolar ``standard_value``,
    this function reproduces ChEMBL's own figure with a **maximum absolute error of
    0.0055** and 100% of rows inside 0.01 -- the residual being ChEMBL storing
    ``pchembl_value`` rounded to two decimals.  So the derivation is ChEMBL's own
    arithmetic, not a substitute for it.

    Caveat the caller must handle
    -----------------------------
    These records are overwhelmingly ``standard_type = Potency`` from screening
    campaigns, a different experimental regime from the curated IC50 literature.
    Recovering them roughly quintuples the dataset and shifts its character, so
    results should be reported both with and without them rather than silently
    pooled.  :class:`~dse.ingest.clean.CleaningConfig` exposes the switch, and every
    row records whether its potency was derived.

    Returns
    -------
    A float series aligned to ``frame``, carrying a derived pChEMBL only where one was
    both needed and computable, and ``NaN`` everywhere else.  Rows that already have a
    ``pchembl_value`` are left alone: ChEMBL's own value always wins.
    """
    if frame.empty:
        return pd.Series(dtype="float64", index=frame.index)

    existing = _column(frame, "pchembl_value")
    relations = _column(frame, "standard_relation")
    values = _column(frame, "standard_value")
    units = _column(frame, "standard_units")

    derived: list[float] = []
    for current, relation, value, unit in zip(existing, relations, values, units, strict=True):
        if current is not None:
            derived.append(np.nan)  # ChEMBL already decided; do not second-guess it
            continue
        text = "" if relation is None else str(relation).strip()
        # A null relation means "exact" in ChEMBL's schema, and so does "=".  Anything
        # else is a bound or an approximation and is not this function's business.
        if text not in ("", "="):
            derived.append(np.nan)
            continue
        pchembl = bound_to_pchembl(value, unit)
        if pchembl is None or not pchembl_min <= pchembl <= pchembl_max:
            derived.append(np.nan)
            continue
        derived.append(pchembl)

    return pd.Series(derived, index=frame.index, dtype="float64")


def summarise_outcomes(verdicts: pd.DataFrame) -> dict[str, int]:
    """Count verdicts by outcome, including the zeros.

    Every enum member is present in the result whether or not it occurred, so a
    downstream report never has to guess whether a missing key means zero or means the
    stage did not run.
    """
    counts = verdicts["censored_outcome"].value_counts().to_dict() if not verdicts.empty else {}
    return {str(outcome): int(counts.get(str(outcome), 0)) for outcome in CensoredOutcome}


__all__ = [
    "APPROXIMATE_RELATIONS",
    "LABEL_BEARING",
    "LOWER_BOUND_RELATIONS",
    "STRICT_RELATIONS",
    "UNIT_TO_MOLAR",
    "UPPER_BOUND_RELATIONS",
    "CensoredLabel",
    "CensoredOutcome",
    "bound_to_pchembl",
    "classify_censored",
    "derive_censored_labels",
    "derive_exact_pchembl",
    "summarise_outcomes",
]
