"""Which layer a feature column belongs to, and the rule that keeps them apart.

The framework answers "will this drug work here, now?" in four layers:

1. **Chemistry** -- molecule to the probability it is potent against the parasite
   *in vitro*.  Built, and benchmarked on its own.
2. **Mechanism** -- molecule to the resistance mechanism it is exposed to.
3. **Epidemiology** -- ``(region, year)`` to incidence, trend and resistance-marker
   frequency.
4. **Decision** -- combine Layers 2 and 3 into an answer for one region and one year.
   Layer 1's score is reported alongside that answer, not multiplied into it.

``docs/EPIDEMIOLOGY_JOIN.md`` records the rule that holds the design up:

    Epidemiological context is only informative if the thing being predicted itself
    varies by place and time.  Attach it to a label that does not, and it is
    decoration at best and leakage at worst.

In-vitro activity does not vary by region.  So putting region statistics beside
fingerprint bits in **Layer 1's** feature matrix cannot teach a model anything -- the
same compound carries the same label in every region -- and it does active harm in two
ways that were measured rather than guessed.  Joining roughly 10^3 compounds against
roughly 110 region-years inflates the row count about a hundredfold without adding any
independent information, which makes every bootstrap interval roughly ten times too
narrow; and because every splitter in :mod:`dse.splits` works on row positions, one
compound would occupy about 110 rows and land in both train and test at once.

Epidemiological values therefore enter only at **Layer 4**, and never Layer 1's features.

What they are combined with there is **Layer 2's resistance-mechanism table**, not Layer
1's output.  Layer 1's score is carried into :mod:`dse.decision` for provenance and takes
no part in the arithmetic, because the conversion from an in-vitro potency to a failure
probability is ill-posed rather than merely unbuilt -- ``docs/EC50_CALIBRATION.md`` has the
argument and ``docs/ARCHITECTURE_LAYERS.md`` the consequence.  Four layers exist, three of
them join, and Layer 1 answers a different question: whether a molecule is likely to be
potent against the parasite in a dish.

What this module actually guarantees, and what it does not
----------------------------------------------------------
Each layer owns a column-name namespace, and :func:`require_layer` refuses a column that
is named as another layer's.  Because the check runs when a
:class:`~dse.features.descriptors.FeatureMatrix` is constructed, an epidemiology column
cannot reach Layer 1 by being appended and forgotten about.

It does **not** stop a determined bypass.  A caller who renames ``epi_prevalence`` to
``desc_prevalence`` defeats it, and nothing here can tell that apart from a genuine
descriptor.  That is the intended limit: the rule exists so the mistake has to be made
on purpose rather than by assembling a table and not thinking about it.  A column whose
name matches no namespace is allowed through, because featuriser plugins may name their
own outputs anything.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from enum import IntEnum

import pandas as pd

__all__ = [
    "LAYER_PREFIXES",
    "Layer",
    "LayerViolationError",
    "layer_of",
    "namespace_columns",
    "require_layer",
]


class Layer(IntEnum):
    """The four layers, numbered so that "below" and "above" are unambiguous."""

    CHEMISTRY = 1
    MECHANISM = 2
    EPIDEMIOLOGY = 3
    DECISION = 4


LAYER_PREFIXES: Mapping[Layer, tuple[str, ...]] = {
    Layer.CHEMISTRY: ("fp_", "desc_"),
    Layer.MECHANISM: ("mech_",),
    Layer.EPIDEMIOLOGY: ("epi_",),
}
"""The column-name namespace each layer owns.

Layer 4 owns none: it consumes the others' outputs and produces a decision, not a
feature matrix, so there is nothing for it to namespace.
"""


class LayerViolationError(ValueError):
    """A feature column crossed a layer boundary it is not allowed to cross."""


def layer_of(column: str) -> Layer | None:
    """Return the layer a column name belongs to, or None when it belongs to no namespace.

    None means "unclassified", never "safe".  Featuriser plugins may name their columns
    freely, so an unrecognised name is accepted; see this module's docstring for why that
    is the deliberate limit of the guarantee.
    """
    for layer, prefixes in LAYER_PREFIXES.items():
        if column.startswith(prefixes):
            return layer
    return None


def require_layer(columns: Iterable[str], layer: Layer, *, where: str = "feature matrix") -> None:
    """Raise if any column is named as a layer other than ``layer``.

    ``where`` names the thing being checked, so the message points at the table rather
    than at this function.
    """
    foreign = {
        column: found
        for column in columns
        if (found := layer_of(column)) is not None and found != layer
    }
    if not foreign:
        return
    detail = ", ".join(
        f"{column!r} (layer {found.value}, {found.name.lower()})"
        for column, found in sorted(foreign.items())
    )
    raise LayerViolationError(
        f"{len(foreign)} column(s) in the {where} belong to another layer and cannot enter "
        f"layer {layer.value} ({layer.name.lower()}): {detail}. "
        "Epidemiological and mechanism values combine with layer 1's score at layer 4, "
        "not with its features; see docs/EPIDEMIOLOGY_JOIN.md."
    )


def namespace_columns(
    frame: pd.DataFrame, layer: Layer, *, keep: Iterable[str] = ()
) -> pd.DataFrame:
    """Return ``frame`` with its value columns moved into ``layer``'s namespace.

    Tables keep readable contract names -- ``prevalence_per_1000`` is clearer than
    ``epi_prevalence_per_1000`` in :class:`~dse.contracts.schemas.EpidemiologySchema` --
    so the prefix is applied at the point a table becomes features, which is also the
    point where crossing a boundary would matter.

    ``keep`` lists join keys to leave untouched, such as ``region_code`` and ``year``:
    they identify a row rather than describing it, and prefixing them would break the
    join they exist for.  A column already in the namespace is left as it is, so this is
    safe to apply twice.
    """
    prefixes = LAYER_PREFIXES.get(layer)
    if not prefixes:
        raise ValueError(f"Layer {layer.value} ({layer.name.lower()}) owns no namespace.")
    prefix = prefixes[0]
    preserved = set(keep)
    renames = {
        column: f"{prefix}{column}"
        for column in frame.columns
        if column not in preserved and not str(column).startswith(prefixes)
    }
    return frame.rename(columns=renames)
