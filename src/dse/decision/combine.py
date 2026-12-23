"""Layer 4: combine chemistry, mechanism and local epidemiology into one answer.

The question the framework exists to answer is *"will this drug work here, now?"*.
Layers 1 to 3 each answer a piece of it and none answers it alone:

* **Layer 1** says how likely the molecule is to be potent against the parasite in a
  dish.  That number does not change by region -- which is exactly why it is not the
  answer, and why :mod:`dse.contracts.layers` keeps regional data out of its features.
* **Layer 2** says which resistance mechanism the molecule depends on, as weights over
  named mechanisms, with the strength of evidence for each.
* **Layer 3** says how common each resistance marker is in a given region and year, and
  whether that figure was measured or imputed.

This module performs the join those three were built for, and it is the only place in
the codebase where chemistry and epidemiology meet.  What it receives from Layer 1 is a
**single score per compound**, never a feature matrix: that is what stops the
hundredfold row inflation described in ``docs/EPIDEMIOLOGY_JOIN.md`` from reappearing one
layer up.

The combination rule, and its standing
--------------------------------------
In words: a drug works here if it is potent against the parasite *and* the parasites here
do not already carry the resistance that defeats how it works.

.. code-block:: text

    pressure    = sum over covered mechanisms of (exposure weight * local frequency)
                  / sum of those weights
    P(works)    = P(potent) * (1 - pressure)

**The shape of this rule was reasoned, not read.**  It is the simplest form that
respects the layer boundary and propagates provenance, and it was written before the
literature on how marker prevalence maps to clinical failure had been checked.  Two
separate things about it are therefore open:

* *Is survival linear in pressure?*  ``1 - pressure`` says a 10% marker frequency causes
  a tenth of the harm that 100% would.  Partner-drug protection, host immunity and
  parasite fitness costs could all bend that curve, and WHO's 10% treatment-failure
  policy threshold hints at a shape rather than a line.  :class:`ResponseCurve` names the
  choice so that replacing it is a configuration change rather than a rewrite, and
  ``docs/FAILURE_RESPONSE_CURVE.md`` will record what the literature actually supports.
* *Do potency and resistance act independently?*  Multiplying them assumes so.  That is a
  modelling assumption, not a finding.

Until the back-test against recorded treatment failure described in
``docs/EPIDEMIOLOGY_JOIN.md`` has been run, no output of this module may be reported as a
predicted treatment-failure rate.  The structural guarantees below -- withholding,
provenance, the distinction between ignorance and good news -- do not depend on the
arithmetic and stand on their own.

Two states that look alike and are not
--------------------------------------
The distinction this module exists to protect is between:

* **"no mechanism is known to defeat this drug"** -- a new scaffold nobody has
  characterised.  We do not know whether it will work here.
* **"the mechanisms are known and locally rare"** -- genuinely encouraging.

Naive arithmetic collapses both to a low pressure and a cheerful number, and the first is
the dangerous one: it is ignorance wearing the clothes of good news.  Here the first
**withholds an answer** and says why, in the same spirit as D-15's withheld confidence
interval.  Returning Layer 1's score on its own would be worse than refusing, because a
reader asked "will it work *here*" would receive an answer to "is it potent *anywhere*"
and nothing would mark the substitution.
"""

from __future__ import annotations

import math
from collections import Counter
from dataclasses import dataclass
from enum import StrEnum

__all__ = [
    "Decision",
    "DecisionInputs",
    "DecisionPolicy",
    "EvidenceBasis",
    "LocalResistance",
    "MechanismExposure",
    "Provenance",
    "ResponseCurve",
    "decide",
]


class Provenance(StrEnum):
    """Where a local resistance figure came from."""

    MEASURED = "measured"
    """Reported for this region and year by a study."""

    IMPUTED = "imputed"
    """Filled from a neighbouring year, a parent region or a model."""

    ABSENT = "absent"
    """Not available at all.  Distinct from a measured frequency of zero."""


class EvidenceBasis(StrEnum):
    """How strongly the literature ties a mechanism to a drug, in WHO's own vocabulary."""

    VALIDATED = "validated"
    ASSOCIATED = "associated"
    CANDIDATE = "candidate"
    UNKNOWN = "unknown"
    """No mechanism has been characterised for this drug.  Not the same as no exposure."""


_BASIS_ORDER: dict[EvidenceBasis, int] = {
    EvidenceBasis.UNKNOWN: 0,
    EvidenceBasis.CANDIDATE: 1,
    EvidenceBasis.ASSOCIATED: 2,
    EvidenceBasis.VALIDATED: 3,
}
"""Weakest evidence first, so that ``min`` returns the weakest basis in a set."""


class ResponseCurve(StrEnum):
    """How local resistance pressure translates into loss of efficacy.

    Named rather than hard-coded because the shape is an open question, not a detail: see
    this module's docstring.  A new member is added only with a citation in
    ``docs/FAILURE_RESPONSE_CURVE.md``, never because a different curve fits better.
    """

    LINEAR = "linear"
    """``survival = 1 - pressure``.  Provisional, and the only member until the
    literature review lands.  Chosen as the default because it is the form whose
    assumption is easiest for a reader to see and argue with."""


def _survival(pressure: float, curve: ResponseCurve) -> float:
    """Fraction of the drug's in-vitro potency that survives local resistance."""
    if curve is ResponseCurve.LINEAR:
        return 1.0 - pressure
    raise ValueError(f"Unsupported response curve {curve!r}.")  # pragma: no cover - exhaustive


@dataclass(frozen=True)
class MechanismExposure:
    """Layer 2's output for one compound: how much it depends on one mechanism."""

    mechanism: str
    weight: float
    basis: EvidenceBasis = EvidenceBasis.ASSOCIATED

    def __post_init__(self) -> None:
        if not math.isfinite(self.weight) or not 0.0 <= self.weight <= 1.0:
            raise ValueError(f"exposure weight for {self.mechanism!r} must lie in [0, 1]")
        if not self.mechanism:
            raise ValueError("a mechanism must be named")


@dataclass(frozen=True)
class LocalResistance:
    """Layer 3's output for one mechanism in one region and year."""

    mechanism: str
    frequency: float
    provenance: Provenance

    def __post_init__(self) -> None:
        if self.provenance is Provenance.ABSENT:
            if self.frequency == self.frequency:  # not NaN
                raise ValueError(
                    f"{self.mechanism!r} is absent, so it must carry no frequency: pass "
                    "float('nan'). A number here would be indistinguishable from a "
                    "measured zero."
                )
            return
        if not math.isfinite(self.frequency) or not 0.0 <= self.frequency <= 1.0:
            raise ValueError(f"resistance frequency for {self.mechanism!r} must lie in [0, 1]")


@dataclass(frozen=True)
class DecisionPolicy:
    """What the decision layer is willing to answer on.

    ``max_unexplained_exposure`` is the share of a compound's mechanism weight that may
    have no local data before the answer is withheld.  Covered mechanisms are renormalised
    over the weight that remains, which silently assumes the missing mechanisms behave like
    the present ones; this threshold is what bounds that assumption.  At the default a
    quarter of the weight may be missing, which is tolerant -- it is a starting point to be
    set from the validation run, not a tuned value.

    ``require_measured_resistance`` refuses to answer from imputed figures at all.  Off by
    default, because an imputed figure that is flagged as imputed is usable; turn it on for
    a report where that flag would be dropped.
    """

    max_unexplained_exposure: float = 0.25
    require_measured_resistance: bool = False
    response_curve: ResponseCurve = ResponseCurve.LINEAR

    def __post_init__(self) -> None:
        if not 0.0 <= self.max_unexplained_exposure <= 1.0:
            raise ValueError("max_unexplained_exposure must lie in [0, 1]")


@dataclass(frozen=True)
class DecisionInputs:
    """Everything Layer 4 needs, and deliberately nothing more.

    ``chemistry_score`` is Layer 1's output as **one number**.  The type is a float rather
    than an array so that a feature matrix cannot be passed here even by mistake; see
    :mod:`dse.contracts.layers` for why that matters.
    """

    inchikey: str
    region_code: str
    year: int
    chemistry_score: float
    exposures: tuple[MechanismExposure, ...]
    local_resistance: tuple[LocalResistance, ...]

    def __post_init__(self) -> None:
        if not math.isfinite(self.chemistry_score) or not 0.0 <= self.chemistry_score <= 1.0:
            raise ValueError("chemistry_score must be a probability in [0, 1]")
        for field, values in (
            ("exposures", [item.mechanism for item in self.exposures]),
            ("local_resistance", [item.mechanism for item in self.local_resistance]),
        ):
            repeated = sorted(name for name, count in Counter(values).items() if count > 1)
            if repeated:
                raise ValueError(f"{field} names a mechanism more than once: {repeated}")


@dataclass(frozen=True)
class Decision:
    """The answer, or a statement of why there is none.

    ``probability`` and ``withheld`` are mutually exclusive: exactly one is set.  A caller
    that reads ``probability`` without checking ``withheld`` gets ``None`` rather than a
    plausible number, which is the intended failure mode.
    """

    inchikey: str
    region_code: str
    year: int
    probability: float | None
    withheld: str | None
    chemistry_score: float
    resistance_pressure: float | None
    unexplained_exposure: float
    rests_on_imputed: bool
    weakest_basis: EvidenceBasis

    @property
    def answered(self) -> bool:
        """True when a probability is available."""
        return self.probability is not None


def _withhold(inputs: DecisionInputs, reason: str, unexplained: float) -> Decision:
    return Decision(
        inchikey=inputs.inchikey,
        region_code=inputs.region_code,
        year=inputs.year,
        probability=None,
        withheld=reason,
        chemistry_score=inputs.chemistry_score,
        resistance_pressure=None,
        unexplained_exposure=unexplained,
        rests_on_imputed=False,
        weakest_basis=min(
            (item.basis for item in inputs.exposures),
            key=_BASIS_ORDER.__getitem__,
            default=EvidenceBasis.UNKNOWN,
        ),
    )


def decide(inputs: DecisionInputs, *, policy: DecisionPolicy | None = None) -> Decision:
    """Answer "will this drug work here, now?", or state why it cannot be answered.

    See the module docstring for the rule and for the fact that it is an unvalidated
    structural baseline.
    """
    policy = policy or DecisionPolicy()
    available = {
        item.mechanism: item
        for item in inputs.local_resistance
        if item.provenance is not Provenance.ABSENT
    }

    total_weight = sum(item.weight for item in inputs.exposures)
    if total_weight <= 0.0:
        return _withhold(
            inputs,
            "No mechanism is known to defeat this drug, so local resistance data cannot be "
            "applied to it. This is ignorance about the compound, not evidence that it will "
            "work here, and the two must not be reported alike.",
            1.0,
        )

    covered = [item for item in inputs.exposures if item.mechanism in available]
    covered_weight = sum(item.weight for item in covered)
    unexplained = (total_weight - covered_weight) / total_weight

    if not covered:
        missing = sorted(item.mechanism for item in inputs.exposures)
        return _withhold(
            inputs,
            f"This region and year carry no resistance data for any mechanism this drug "
            f"depends on ({', '.join(missing)}). Reporting the chemistry score alone would "
            "answer whether the compound is potent anywhere, not whether it works here.",
            unexplained,
        )

    if unexplained > policy.max_unexplained_exposure:
        return _withhold(
            inputs,
            f"{unexplained:.0%} of this drug's mechanism weight has no local data, above the "
            f"{policy.max_unexplained_exposure:.0%} this policy allows. Renormalising over "
            "the rest would assume the missing mechanisms behave like the present ones.",
            unexplained,
        )

    rests_on_imputed = any(
        available[item.mechanism].provenance is Provenance.IMPUTED for item in covered
    )
    if rests_on_imputed and policy.require_measured_resistance:
        imputed = sorted(
            item.mechanism
            for item in covered
            if available[item.mechanism].provenance is Provenance.IMPUTED
        )
        return _withhold(
            inputs,
            f"This policy requires measured resistance figures, and these are imputed: "
            f"{', '.join(imputed)}.",
            unexplained,
        )

    pressure = (
        sum(item.weight * available[item.mechanism].frequency for item in covered) / covered_weight
    )
    return Decision(
        inchikey=inputs.inchikey,
        region_code=inputs.region_code,
        year=inputs.year,
        probability=inputs.chemistry_score * _survival(pressure, policy.response_curve),
        withheld=None,
        chemistry_score=inputs.chemistry_score,
        resistance_pressure=pressure,
        unexplained_exposure=unexplained,
        rests_on_imputed=rests_on_imputed,
        weakest_basis=min((item.basis for item in covered), key=_BASIS_ORDER.__getitem__),
    )
