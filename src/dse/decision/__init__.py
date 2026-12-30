"""Layer 4: the decision layer, where Layer 2's mechanisms meet Layer 3's local frequencies.

Layer 1's score is reported alongside the answer, not multiplied into it: see
``docs/ARCHITECTURE_LAYERS.md``.
"""

from dse.decision.assemble import (
    ACCEPTED_STRENGTHS,
    AssemblyError,
    ComponentPhi,
    TherapyAssembly,
    assemble_component,
    assemble_therapy,
)
from dse.decision.combine import (
    ComponentRefusal,
    Decision,
    DecisionInputs,
    DecisionPolicy,
    EvidenceBasis,
    GenotypeClass,
    PhiSource,
    ProbabilityBound,
    Provenance,
    ResponseCurve,
    TherapyComponent,
    TherapyScope,
    decide,
)

__all__ = [
    "ACCEPTED_STRENGTHS",
    "AssemblyError",
    "ComponentPhi",
    "ComponentRefusal",
    "Decision",
    "DecisionInputs",
    "DecisionPolicy",
    "EvidenceBasis",
    "GenotypeClass",
    "PhiSource",
    "ProbabilityBound",
    "Provenance",
    "ResponseCurve",
    "TherapyAssembly",
    "TherapyComponent",
    "TherapyScope",
    "assemble_component",
    "assemble_therapy",
    "decide",
]
