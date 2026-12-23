"""Layer 4: the decision layer, where Layer 2's mechanisms meet Layer 3's local frequencies.

Layer 1's score is reported alongside the answer, not multiplied into it: see
``docs/ARCHITECTURE_LAYERS.md``.
"""

from dse.decision.assemble import ACCEPTED_STRENGTHS, AssemblyError, assemble_component
from dse.decision.combine import (
    Decision,
    DecisionInputs,
    DecisionPolicy,
    EvidenceBasis,
    GenotypeClass,
    PhiSource,
    Provenance,
    ResponseCurve,
    TherapyComponent,
    decide,
)

__all__ = [
    "ACCEPTED_STRENGTHS",
    "AssemblyError",
    "Decision",
    "DecisionInputs",
    "DecisionPolicy",
    "EvidenceBasis",
    "GenotypeClass",
    "PhiSource",
    "Provenance",
    "ResponseCurve",
    "TherapyComponent",
    "assemble_component",
    "decide",
]
