"""Encoding of the per-compound assay footprint carried by the clean table.

Why this module exists
----------------------
Phase 1 measured an intraclass correlation of 0.466 for potency within assay: most
of the variance in pChEMBL is explained by *which assay* a record came from rather
than by the compound.  A split that ignores assay membership therefore leaks
laboratory provenance, and the only way to prevent that is for the modelling table to
remember **every** assay each compound was seen in.

An earlier version of the clean table kept a single modal ``primary_assay_id`` and a
count, which is strictly less information than the grouped split needs: three
compounds sharing one non-modal assay look unrelated and are placed in different
folds, so that assay straddles the boundary.  The count survived; the set did not.
``docs/AUDIT_FINDINGS.md`` records the reproduction.

The encoding
------------
The set is stored as a single sorted, separator-joined string rather than a list
column, so that the clean table stays one flat table of scalars: it survives CSV, is
readable in a diff, and needs no per-backend list support.  :data:`ASSAY_SEPARATOR`
is rejected inside an identifier rather than escaped -- a silently mangled identifier
would reintroduce exactly the leak this column exists to prevent, so an unsupported
identifier is an error and not a warning.
"""

from __future__ import annotations

from collections.abc import Iterable
from typing import Final

import numpy as np
import pandas as pd

#: Separator between assay identifiers in the encoded column.  Not legal inside an
#: identifier; see :func:`encode_assay_set`.
ASSAY_SEPARATOR: Final[str] = "|"

#: Name of the clean table's assay-footprint column.  Named here rather than spelled
#: out at each use site because splitting and cluster bootstrapping must agree on it:
#: the column holds a *set*, so consumers have to take its connected components rather
#: than treat each distinct string as one group.
ASSAY_SET_COLUMN: Final[str] = "assay_ids"


class AssaySeparatorError(ValueError):
    """Raised when an assay identifier contains :data:`ASSAY_SEPARATOR`.

    Deliberately an error.  Escaping or dropping the offending identifier would
    produce a column that looks like an assay footprint and is not one, which is the
    defect this module was written to remove.
    """


def _is_missing(value: object) -> bool:
    """True for any of pandas' missing markers, and only for scalars.

    ``pd.isna`` returns an array for array-like input and raises for some objects, so
    the result is narrowed to a scalar boolean here; anything else is a present value.
    """
    try:
        result = pd.isna(value)
    except (TypeError, ValueError):  # pragma: no cover - defensive
        return False
    if isinstance(result, bool | np.bool_):
        return bool(result)
    return False


def encode_assay_set(assay_ids: Iterable[object]) -> str | None:
    """Join the distinct, non-empty identifiers into the stored form.

    Returns ``None`` when nothing usable is present, which the contract allows: a
    compound with no recorded assay is a singleton group rather than a member of the
    unnamed one.  Sorting makes the encoding canonical, so two compounds seen in the
    same assays encode identically and comparisons do not depend on row order.

    Identifiers are compared as **exact strings after whitespace stripping**.  There is
    deliberately no case folding and no numeric normalisation, so ``"A1"`` and ``"a1"``
    are two assays, and so are the integer ``1`` and the float ``1.0``.  A source whose
    identifiers are numeric, or inconsistently cased, must normalise them before this
    point: a float64 column with any missing value renders every identifier as
    ``"123.0"`` while a second source yields ``"123"``, and the same assay would then be
    two keys and no longer hold itself out of a fold.  Missing markers are recognised
    (see :func:`_is_missing`) and skipped, so an assay genuinely named ``"nan"`` is kept
    rather than being mistaken for one.
    """
    seen: set[str] = set()
    for raw in assay_ids:
        if raw is None or _is_missing(raw):
            continue
        text = str(raw).strip()
        if not text:
            continue
        if ASSAY_SEPARATOR in text:
            raise AssaySeparatorError(
                f"assay identifier {text!r} contains the reserved separator "
                f"{ASSAY_SEPARATOR!r}; the assay footprint cannot be encoded without "
                "losing group membership"
            )
        seen.add(text)
    if not seen:
        return None
    return ASSAY_SEPARATOR.join(sorted(seen))


def decode_assay_set(encoded: object) -> list[str]:
    """Recover the identifiers from the stored form.

    Accepts the ``None``/NaN that :func:`encode_assay_set` emits for a compound with
    no recorded assay, and also accepts an already-decoded collection so that callers
    holding either shape need no branch of their own.
    """
    if isinstance(encoded, str):
        return [part for part in encoded.split(ASSAY_SEPARATOR) if part]
    # Every missing marker must land here, before the str() fallback below. pandas has
    # several -- None, float('nan'), numpy NaN, pd.NA, pd.NaT -- and the last two are
    # neither None, float nor str, so without this they stringify to "<NA>"/"NaT" and
    # every provenance-less compound is unioned into one fabricated giant component. A
    # nullable "string" dtype anywhere upstream is enough to produce them.
    if encoded is None or _is_missing(encoded):
        return []
    if isinstance(encoded, Iterable):
        return [str(part) for part in encoded if part is not None and not _is_missing(part)]
    text = str(encoded).strip()
    return [text] if text and text.lower() != "nan" else []


__all__ = [
    "ASSAY_SEPARATOR",
    "ASSAY_SET_COLUMN",
    "AssaySeparatorError",
    "decode_assay_set",
    "encode_assay_set",
]
