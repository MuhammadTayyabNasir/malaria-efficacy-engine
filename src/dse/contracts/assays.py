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


def encode_assay_set(assay_ids: Iterable[object]) -> str | None:
    """Join the distinct, non-empty identifiers into the stored form.

    Returns ``None`` when nothing usable is present, which the contract allows: a
    compound with no recorded assay is a singleton group rather than a member of the
    unnamed one.  Sorting makes the encoding canonical, so two compounds seen in the
    same assays encode identically and comparisons do not depend on row order.
    """
    seen: set[str] = set()
    for raw in assay_ids:
        if raw is None:
            continue
        text = str(raw).strip()
        if not text or text.lower() == "nan":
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
    if encoded is None:
        return []
    if isinstance(encoded, str):
        return [part for part in encoded.split(ASSAY_SEPARATOR) if part]
    if isinstance(encoded, float):  # NaN from a column with missing values
        return []
    if isinstance(encoded, Iterable):
        return [str(part) for part in encoded if part is not None and str(part) != ""]
    text = str(encoded).strip()
    return [text] if text and text.lower() != "nan" else []


__all__ = [
    "ASSAY_SEPARATOR",
    "ASSAY_SET_COLUMN",
    "AssaySeparatorError",
    "decode_assay_set",
    "encode_assay_set",
]
