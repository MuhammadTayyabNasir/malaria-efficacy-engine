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
from dataclasses import dataclass
from enum import StrEnum
from typing import Any, Final

import numpy as np
import pandas as pd

from dse.contracts.schemas import PCHEMBL_MAX, PCHEMBL_MIN

logger = logging.getLogger(__name__)

#: Concentration units ChEMBL reports for potency, as a multiplier to molar.
#: Mass-per-volume units ("ug.mL-1") are deliberately absent: converting them needs a
#: molecular weight, and silently assuming one would invent a potency.  They are
#: counted as unconvertible instead.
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
    """Units are absent or not a molar concentration (e.g. ug.mL-1)."""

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


def bound_to_pchembl(value: float | None, units: str | None) -> float | None:
    """Convert a concentration bound to the pChEMBL scale.

    Returns ``None`` when the units are not a molar concentration or the value cannot
    be logged (missing, zero, negative or non-finite).  A zero concentration is not a
    very small one: it is a data error, and ``-log10(0)`` is not a number.
    """
    if value is None or units is None:
        return None
    factor = UNIT_TO_MOLAR.get(str(units).strip())
    if factor is None:
        return None
    try:
        numeric = float(value)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(numeric) or numeric <= 0.0:
        return None
    return -math.log10(numeric * factor)


def classify_censored(  # noqa: PLR0911 - one return per CensoredOutcome, by design
    relation: str | None,
    value: float | None,
    units: str | None,
    *,
    threshold: float,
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

    pbound = bound_to_pchembl(value, units)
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
    pchembl_min: float = PCHEMBL_MIN,
    pchembl_max: float = PCHEMBL_MAX,
) -> pd.DataFrame:
    """Classify every row of a raw frame, returning one row of verdict per input row.

    The returned frame carries ``censored_outcome``, ``pchembl_bound``,
    ``censored_label`` and ``is_upper_bound``, indexed like the input so it can be
    joined straight back on.  Rows that are not censored come back as
    :attr:`CensoredOutcome.NOT_CENSORED` rather than being dropped, so the caller can
    account for all of them.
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

    verdicts = [
        classify_censored(
            row_relation,
            row_value,
            row_units,
            threshold=threshold,
            pchembl_min=pchembl_min,
            pchembl_max=pchembl_max,
        )
        for row_relation, row_value, row_units in zip(relations, values, units, strict=True)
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
    "summarise_outcomes",
]
