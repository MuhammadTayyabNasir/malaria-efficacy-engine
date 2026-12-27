"""Layer 2: mechanism.  The hinge between chemistry (layer 1) and epidemiology (layer 3).

A molecule's structure is evidence about which resistance mechanism it is exposed to.
A compound that has never been tested in a region can still inherit that region's
resistance risk, provided something says which mechanism it shares with the drugs that
have been tested there.  :mod:`dse.mechanism.knowledge_base` is that something.
"""

from dse.mechanism.knowledge_base import (
    ALLOWED_MUTATION_KINDS,
    ALLOWED_STRENGTHS,
    MECHANISM_KB_PATH,
    MechanismKbError,
    ResistanceMarkerSchema,
    load_combinations,
    load_resistance_markers,
    markers_for_drug,
)

__all__ = [
    "ALLOWED_MUTATION_KINDS",
    "ALLOWED_STRENGTHS",
    "MECHANISM_KB_PATH",
    "MechanismKbError",
    "ResistanceMarkerSchema",
    "load_combinations",
    "load_resistance_markers",
    "markers_for_drug",
]
