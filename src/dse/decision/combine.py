"""Layer 4: combine chemistry, mechanism and local epidemiology into one answer.

The question the framework exists to answer is *"will this drug work here, now?"*.
Layers 1 to 3 each answer a piece of it and none answers it alone:

* **Layer 1** says how likely the molecule is to be potent against the parasite in a dish.
  That number does not change by region -- which is why it is not the answer, and why
  :mod:`dse.contracts.layers` keeps regional data out of its features.
* **Layer 2** says which resistance mechanism the molecule depends on, and how much its
  potency shifts against parasites carrying that mechanism's marker.
* **Layer 3** says how common each genotype is in a given region and year, and whether that
  figure was measured or imputed.

This module performs the join those three were built for.  What it receives from Layer 1 is
never a feature matrix: that is what stops the hundredfold row inflation described in
``docs/EPIDEMIOLOGY_JOIN.md`` from reappearing one layer up.

The rule
--------
For a therapy with components *c* (one for a monotherapy, two for an ACT), each component
having genotype classes *k* with local frequency ``pi`` and monotherapy failure probability
``phi``:

.. code-block:: text

    q_c = sum over k of (pi_ck * phi_ck)      # this component's expected failure
    F   = product over c of q_c              # the therapy fails only if every part does
    P(works) = 1 - F

Failures **multiply across components** and frequencies **mix linearly within** one.  That
is not a guess: it is the arithmetic implied by the field's shared parameterisation, and
``docs/FAILURE_RESPONSE_CURVE.md`` records how it was recovered -- from the 64-genotype
day-28 PCR-corrected efficacy table of Nguyen et al. (S2 Text to PLOS Glob Public Health
2023), which underlies all three independent individual-based models in the Lancet Microbe
2022 consensus study and the Nature Communications 2026 Uganda paper.  Reproducing that
table from this form agrees to about one percentage point.  Multiplying *efficacies*
instead of failures is wrong by roughly 52 points.

This replaces an earlier form of mine
--------------------------------------
``P(works) = P(potent) * (1 - pressure)`` was reasoned from first principles before the
literature had been read, and it was wrong in three separate ways.  All three are recorded
in D-18 rather than quietly dropped, because each is a distinct lesson:

1. **It assumed a resistant parasite always defeats the drug.**  It does not.  With every
   tracked marker at 100%, artemether-lumefantrine still fails only 43% of the time,
   artesunate-amodiaquine 26.5%, dihydroartemisinin-piperaquine 58.5%.  ``1 - pressure`` is
   the special case ``phi_wt = 0, phi_res = 1``, and neither endpoint is supported.
2. **It collapsed the drug components into one number.**  A renormalised weighted sum over
   mechanisms destroys the artemisinin-times-partner-drug interaction, which is the single
   most consequential thing about ACT resistance.  Under the form above the interaction
   appears on its own: adding ``pfkelch13`` 580Y costs about 4 points on a
   piperaquine-sensitive background and about 35 on a resistant one, matching the
   empirical contrast.  An additive pressure term cannot produce that at all.
3. **It multiplied a probability of potency by a probability of survival**, which is a
   category error.  Layer 1 predicts potency, potency implies an ``EC50``, and an ``EC50``
   implies a monotherapy failure probability -- that last quantity is ``phi_wt``.  The
   conversion is a calibration step this project has **not built**, so ``phi`` must
   currently be supplied from outside and ``chemistry_score`` is carried for provenance
   only.  See :class:`DecisionInputs`.

On the worked example in ``docs/FAILURE_RESPONSE_CURVE.md`` the old form returns 58.2%
failure where this one returns 11.6%.  :func:`decide` can still evaluate the old form, as
:attr:`ResponseCurve.LINEAR_SURVIVAL`, so that the gap is reproducible here and not only in
prose.

Two states that look alike and are not
--------------------------------------
* **"no validated marker is known for this component"** -- a molecule nobody has
  characterised.  We do not know whether it will work here.
* **"the markers are known and locally rare"** -- genuinely encouraging.

Naive arithmetic collapses both to a low failure probability and a cheerful number, and the
first is the dangerous one: it is ignorance wearing the clothes of good news.  Here the
first **withholds an answer** and says why, in the same spirit as D-15's withheld confidence
interval.  The equation makes that refusal structural rather than a policy flag, because
there is no value of ``pi`` that means "unknown".  Returning Layer 1's score on its own
would be worse than refusing: a reader who asked "will it work *here*" would receive an
answer to "is it potent *anywhere*", with nothing marking the substitution.

What this is not
----------------
No single functional form is established in the literature -- no paper writes
``P(failure) = g(marker prevalence)`` and fits ``g``.  This is the arithmetic the field's
shared parameterisation implies, made explicit.  It is used because it is least likely to
mislead: it cannot return certainty of failure, it cannot return certainty of success while
``phi_wt > 0``, and every term in it is separately measurable and so separately
falsifiable.  ``docs/FAILURE_RESPONSE_CURVE.md`` section 7 lists six things that would make
it wrong, and section 8.1 records the most serious: for artemisinin markers in Africa the
link from marker to *treatment failure* -- as opposed to parasite clearance rate -- is not
established.  That is the project's flagship mechanism, and no output of this module may be
reported as a predicted treatment-failure rate until the back-test in
``docs/EPIDEMIOLOGY_JOIN.md`` has been run.
"""

from __future__ import annotations

import math
from collections import Counter
from dataclasses import dataclass
from enum import StrEnum

__all__ = [
    "ComponentRefusal",
    "Decision",
    "DecisionInputs",
    "DecisionPolicy",
    "EvidenceBasis",
    "GenotypeClass",
    "ProbabilityBound",
    "Provenance",
    "ResponseCurve",
    "TherapyComponent",
    "TherapyScope",
    "decide",
]


class Provenance(StrEnum):
    """Where a local genotype frequency came from."""

    MEASURED = "measured"
    """Reported for this region and year by a study."""

    IMPUTED = "imputed"
    """Filled from a neighbouring year, a parent region or a model surface."""


class PhiSource(StrEnum):
    """Where a genotype class's failure probability ``phi`` came from.

    ``phi`` is the one input to this layer that is not local: it is a property of the drug
    against a genotype, not of the region.  It can therefore be supplied three ways, and a
    report that cannot tell them apart would present a prediction as a measurement.  There
    is deliberately no default: an unlabelled ``phi`` is refused at construction rather
    than quietly treated as clinical.
    """

    CLINICAL = "clinical"
    """Observed in, or calibrated against, genotype-stratified trial outcomes."""

    PREDICTED = "predicted"
    """Derived from a potency prediction through a pharmacokinetic/pharmacodynamic model.

    Nothing in this repository produces such a value, and on present evidence nothing will:
    ``docs/EC50_CALIBRATION.md`` finds the conversion from layer 1's potency to ``phi``
    ill-posed rather than merely unbuilt, because the published model's ``EC50`` is
    dimensionless and its slope makes ``phi`` far too sensitive to tolerate a predicted
    value.  The member is kept because a ``phi`` may still reach this layer from someone
    else's model, and such a value must be labelled when it does.
    """

    ASSUMED = "assumed"
    """A stand-in -- a drug-class default, or a value carried from a related compound."""


_PHI_ORDER: dict[PhiSource, int] = {
    PhiSource.ASSUMED: 0,
    PhiSource.PREDICTED: 1,
    PhiSource.CLINICAL: 2,
}
"""Weakest first, so that ``min`` returns the weakest source in a set."""


class EvidenceBasis(StrEnum):
    """How strongly the literature ties a marker to a drug, in WHO's own vocabulary."""

    VALIDATED = "validated"
    ASSOCIATED = "associated"
    CANDIDATE = "candidate"
    UNKNOWN = "unknown"
    """No marker has been characterised for this component.  Not the same as no resistance."""


_BASIS_ORDER: dict[EvidenceBasis, int] = {
    EvidenceBasis.UNKNOWN: 0,
    EvidenceBasis.CANDIDATE: 1,
    EvidenceBasis.ASSOCIATED: 2,
    EvidenceBasis.VALIDATED: 3,
}
"""Weakest evidence first, so that ``min`` returns the weakest basis in a set."""


class ResponseCurve(StrEnum):
    """How local resistance translates into loss of efficacy."""

    GENOTYPE_MIXTURE = "genotype_mixture"
    """``F = product_c sum_k pi_ck phi_ck``.  The form recovered from the literature."""

    LINEAR_SURVIVAL = "linear_survival"
    """``P(works) = 1 - mean resistant-class frequency``.

    Retained only so that the two forms can be compared on identical inputs.  It is the
    special case ``phi_wt = 0, phi_res = 1`` of the member above, it ignores ``phi``
    entirely, and ``docs/FAILURE_RESPONSE_CURVE.md`` finds both of its endpoints
    unsupported.  Do not use it for a reported number.
    """


@dataclass(frozen=True)
class GenotypeClass:
    """One genotype class of one therapy component, locally weighted.

    ``failure_probability`` is ``phi``: the probability that this component, **given
    alone**, fails against a parasite of this class, as 28-day PCR-corrected recrudescence.
    Empirically it runs about 0.05 to 0.35 for marker-free parasites and about 0.2 to 0.8
    for marker-carrying ones, and is **never 1**: see this module's docstring.

    ``local_frequency`` is ``pi``: the fraction of local parasites in this class, from
    Layer 3.  ``provenance`` records where that frequency came from; ``phi_source`` records
    where ``failure_probability`` came from, which is a separate question with a separate
    answer, and neither has a default.
    """

    label: str
    local_frequency: float
    failure_probability: float
    provenance: Provenance
    phi_source: PhiSource
    is_resistant: bool = False
    """Marks this class as marker-carrying.  Used only by :attr:`ResponseCurve
    .LINEAR_SURVIVAL`, which has no ``phi`` to work from."""

    def __post_init__(self) -> None:
        if not self.label:
            raise ValueError("a genotype class must be labelled")
        for name, value in (
            ("local_frequency", self.local_frequency),
            ("failure_probability", self.failure_probability),
        ):
            if not math.isfinite(value) or not 0.0 <= value <= 1.0:
                raise ValueError(f"{name} for {self.label!r} must lie in [0, 1]")


@dataclass(frozen=True)
class TherapyComponent:
    """One pharmacologically distinct part of a therapy, with its local genotype mixture.

    A monotherapy has one component; an artemisinin-based combination has two.  They are
    kept separate rather than pooled because combining them multiplicatively is what
    produces the interaction the pooled form destroys.
    """

    name: str
    classes: tuple[GenotypeClass, ...]
    basis: EvidenceBasis = EvidenceBasis.ASSOCIATED

    def __post_init__(self) -> None:
        if not self.name:
            raise ValueError("a therapy component must be named")
        repeated = sorted(
            label
            for label, count in Counter(item.label for item in self.classes).items()
            if count > 1
        )
        if repeated:
            raise ValueError(f"{self.name!r} names a genotype class more than once: {repeated}")

    @property
    def frequency_mass(self) -> float:
        """Total local frequency accounted for.  Should be 1; less means missing classes."""
        return sum(item.local_frequency for item in self.classes)

    def expected_failure(self) -> float:
        """``q_c``: this component's failure probability against a random local parasite."""
        return sum(item.local_frequency * item.failure_probability for item in self.classes)

    def weakest_phi_source(self) -> PhiSource:
        """The least well-founded ``phi`` among this component's classes."""
        return min(
            (item.phi_source for item in self.classes),
            key=_PHI_ORDER.__getitem__,
            default=PhiSource.ASSUMED,
        )

    def resistant_frequency(self) -> float:
        """Local frequency of marker-carrying classes, for the legacy curve only."""
        return sum(item.local_frequency for item in self.classes if item.is_resistant)


@dataclass(frozen=True)
class ComponentRefusal:
    """One component of a therapy that could not be modelled, and why.

    ``reason`` is one sentence, fit to stand inside a result's label.  ``detail`` carries
    the refusal in full where there is more of it -- typically an
    :class:`~dse.decision.assemble.AssemblyError` message -- so that shortening the label
    never costs the reader the whole reason.
    """

    name: str
    reason: str
    detail: str = ""

    def __post_init__(self) -> None:
        if not self.name:
            raise ValueError("a refused component must be named")
        if not self.reason:
            raise ValueError(f"the refusal of {self.name!r} must say why")


@dataclass(frozen=True)
class TherapyScope:
    """What a therapy is, how much of it was modelled, and why the rest was not.

    This type exists because of a measured error.  A regulatory assessment of this
    framework asked it about artemether-lumefantrine in Pakistan and received 31.1%
    predicted treatment failure, against 0.000 measured in every Pakistani
    artemether-lumefantrine arm of 2017 and 2019 in this repository's own ``data/who/``.
    Lumefantrine's markers are graded ``yet_to_be_validated``, so
    :func:`~dse.decision.assemble.assemble_component` had refused that half and the
    arithmetic ran on artemether alone; 31.1% was the assumed wild-type ``phi`` passed
    through a component with no local resistance and handed back unchanged.  Nothing in
    the output said so, and the number was read under the therapy's name.

    The fix is structural rather than advisory.  A therapy name is not a string a caller
    may write beside a result: it is :attr:`therapy_name`, and it **does not exist** while
    any declared component is refused.  :attr:`label` is always available and always names
    what was modelled and what was not, so there is nothing a caller must remember to add
    and no field they can print instead that is shorter and wrong.

    ``declared`` is every component the therapy has, as the therapy's own name implies.
    ``modelled`` and ``refused`` must partition it exactly: a component that is neither
    modelled nor explicitly refused is an unexplained absence, and an unexplained absence
    is how the name came to cover a part in the first place.
    """

    therapy: str
    declared: tuple[str, ...]
    modelled: tuple[str, ...]
    refused: tuple[ComponentRefusal, ...] = ()

    def __post_init__(self) -> None:
        if not self.therapy:
            raise ValueError("a therapy scope must name its therapy")
        if not self.declared:
            raise ValueError(f"{self.therapy!r} declares no component")
        for field_name, names in (
            ("declared", self.declared),
            ("modelled", self.modelled),
            ("refused", tuple(item.name for item in self.refused)),
        ):
            repeated = sorted(name for name, count in Counter(names).items() if count > 1)
            if repeated:
                raise ValueError(f"{field_name} names a component more than once: {repeated}")
        accounted = set(self.modelled) | {item.name for item in self.refused}
        overlap = sorted(set(self.modelled) & {item.name for item in self.refused})
        if overlap:
            raise ValueError(f"{overlap} are both modelled and refused, which cannot both hold")
        if accounted != set(self.declared):
            unexplained = sorted(set(self.declared) - accounted)
            foreign = sorted(accounted - set(self.declared))
            raise ValueError(
                f"the scope does not account for every component of {self.therapy!r}: "
                f"{unexplained} are neither modelled nor refused, and {foreign} are not part "
                "of this therapy. A component that is neither modelled nor refused is an "
                "unexplained absence, and an unexplained absence is how a partial result "
                "came to be reported under a whole therapy's name."
            )

    @classmethod
    def whole(cls, therapy: str, components: tuple[str, ...]) -> TherapyScope:
        """A scope for a therapy every one of whose components was modelled."""
        return cls(therapy=therapy, declared=components, modelled=components, refused=())

    @property
    def complete(self) -> bool:
        """True when every declared component was modelled."""
        return not self.refused

    @property
    def therapy_name(self) -> str | None:
        """The therapy's name, or ``None`` when only part of the therapy was modelled.

        ``None`` is the whole point: a partial result has no therapy name to print.
        """
        return self.therapy if self.complete else None

    @property
    def label(self) -> str:
        """What this result may honestly be called.  Always safe to print."""
        if self.complete:
            return self.therapy
        refusals = "; ".join(f"{item.name} refused ({item.reason})" for item in self.refused)
        if not self.modelled:
            return f"no component of {self.therapy} could be modelled -- {refusals}"
        noun = "component" if len(self.modelled) == 1 else "components"
        return f"{', '.join(self.modelled)} {noun} only -- {refusals}"


@dataclass(frozen=True)
class DecisionPolicy:
    """What the decision layer is willing to answer on.

    ``frequency_tolerance`` is how far a component's genotype frequencies may fall short of
    summing to 1 before the answer is withheld.  Falling short means Layer 3 did not account
    for every parasite, and renormalising the remainder would assume the unaccounted ones
    resemble the accounted ones -- which is the assumption this layer exists to refuse to
    make silently.
    """

    response_curve: ResponseCurve = ResponseCurve.GENOTYPE_MIXTURE
    require_measured_resistance: bool = True
    """Refuse to answer on any genotype frequency that was imputed rather than surveyed.

    **On by default.**  See :attr:`require_clinical_phi` for why both flags point this way.
    """
    require_clinical_phi: bool = True
    """Refuse to answer on any ``phi`` that was predicted or assumed rather than observed.

    **On by default**, as of the DRAP regulatory assessment.  Both flags were previously
    off, which meant the configuration that answers was what happened when nobody chose,
    and the configuration that refuses had to be asked for.  For a layer whose output is a
    treatment-failure probability that is the wrong way round: a caller who has not thought
    about provenance is exactly the caller who must not be handed a number.

    The cost was measured rather than estimated.  Three tests in the decision suites now
    pass a permissive policy by name, and each of the three asserts that a *flag* is set --
    ``rests_on_imputed``, ``rests_on_predicted_phi``, or the ``ASSUMED`` labelling on a
    two-component assembly -- which needs an answer to exist before it can be labelled.  No
    reproduction of a published figure needed loosening: those supply clinical ``phi`` over
    measured frequencies already.  What the reversal does refuse is every therapy this
    project can currently assemble from its own ingested data, because ``phi`` is clinical
    at the wild-type end only (D-25).  That refusal is the state of the evidence, and it is
    now what a caller who has not chosen receives.

    A permissive run remains available -- ``DecisionPolicy(require_clinical_phi=False)`` --
    and is now an explicit act by the caller, recorded in their own code.
    """
    frequency_tolerance: float = 1e-3

    def __post_init__(self) -> None:
        if not 0.0 <= self.frequency_tolerance <= 1.0:
            raise ValueError("frequency_tolerance must lie in [0, 1]")


@dataclass(frozen=True)
class ProbabilityBound:
    """What ``P(works)`` could be once an unmodelled component is allowed for.

    A partial therapy's point answer is not an estimate of the therapy -- it is one end of
    an interval, and which end follows from the arithmetic rather than from a convention.

    The failure model is a product over components, ``F = prod(q_c)``, and
    ``P(works) = 1 - F``.  A therapy fails only if every component fails.  So an unmodelled
    component with ``q`` somewhere in ``[0, 1]`` can only make ``F`` **smaller** than the
    modelled components alone give::

        F_true = F_modelled * q_unmodelled  in  [0, F_modelled]
        P_true = 1 - F_true                 in  [1 - F_modelled, 1]

    The point answer ``1 - F_modelled`` is therefore the **lower** bound on ``P(works)``,
    attained only when every unmodelled component has failed completely.  It is the
    pessimistic end, not the optimistic one, and that is exactly how the regulatory
    assessment recorded in :class:`TherapyScope` came to read 31.1% predicted *failure* for
    a therapy whose measured failure was 0.000: dropping lumefantrine did not flatter
    artemether-lumefantrine, it assumed the lumefantrine half had already lost.

    The width is the finding.  ``[1 - F_modelled, 1]`` is as wide as ``F_modelled``, and for
    an artemisinin-based combination read from the artemisinin alone that is most of the
    range.  An interval that wide says the framework cannot usefully answer for this
    therapy, which is a true statement about the evidence and more use than a point value
    that hides it.

    ``lower`` is reported rather than inferred so that a reader never has to recover it from
    ``predicted_failure``, and ``unmodelled`` names the components the width is owed to.
    """

    lower: float
    upper: float
    unmodelled: tuple[str, ...]

    def __post_init__(self) -> None:
        for field_name, value in (("lower", self.lower), ("upper", self.upper)):
            if not math.isfinite(value) or not 0.0 <= value <= 1.0:
                raise ValueError(f"{field_name} must be a probability in [0, 1]")
        if self.lower > self.upper:
            raise ValueError(
                f"the bound is inverted: lower {self.lower} exceeds upper {self.upper}"
            )
        if not self.unmodelled:
            raise ValueError(
                "a probability bound exists because some component was not modelled, so it "
                "must name at least one. A complete therapy has a point answer, not a bound."
            )

    def contains(self, probability: float) -> bool:
        """True when ``probability`` lies inside this bound."""
        return self.lower <= probability <= self.upper

    @property
    def width(self) -> float:
        """How much of the range the unmodelled components leave open."""
        return self.upper - self.lower

    def describe(self) -> str:
        """One line fit to print beside an answer."""
        return (
            f"P(works) lies in [{self.lower:.4f}, {self.upper:.4f}] once "
            f"{', '.join(self.unmodelled)} is allowed for; the reported value is the lower "
            "end, which assumes that component has failed completely"
        )


@dataclass(frozen=True)
class DecisionInputs:
    """Everything Layer 4 needs, and deliberately nothing more.

    ``chemistry_score`` is Layer 1's output, carried **for provenance and not used in the
    arithmetic**.  The literature review found that multiplying it into the answer is a
    category error, and the conversion that was to replace it **cannot be built**: the
    published model's ``EC50`` is dimensionless, Layer 1 emits a binary label rather than a
    potency, and substituting real potencies returns ``phi`` of 0.001 to 0.004 for every
    drug.  ``phi`` therefore comes from outside and **Layer 1 does not reach Layer 4 at
    all**.  That is a finding rather than a gap awaiting a calculation; it is recorded in
    D-20, argued in ``docs/EC50_CALIBRATION.md``, and its consequence for what this
    framework may claim is in ``docs/ARCHITECTURE_LAYERS.md``.

    The field is a float rather than an array so that a feature matrix cannot be passed
    here even by mistake; see :mod:`dse.contracts.layers`.
    """

    inchikey: str
    region_code: str
    year: int
    therapy: TherapyScope
    chemistry_score: float
    components: tuple[TherapyComponent, ...]

    def __post_init__(self) -> None:
        if not math.isfinite(self.chemistry_score) or not 0.0 <= self.chemistry_score <= 1.0:
            raise ValueError("chemistry_score must be a probability in [0, 1]")
        repeated = sorted(
            name
            for name, count in Counter(item.name for item in self.components).items()
            if count > 1
        )
        if repeated:
            raise ValueError(f"components name a therapy component more than once: {repeated}")
        present = tuple(item.name for item in self.components)
        if set(present) != set(self.therapy.modelled):
            raise ValueError(
                f"the therapy scope says {sorted(self.therapy.modelled)} were modelled, but "
                f"the components given are {sorted(present)}. The scope is what the answer "
                "will be called, so it may not describe a different set of components from "
                "the one the arithmetic runs on."
            )


@dataclass(frozen=True)
class Decision:
    """The answer, or a statement of why there is none.

    ``probability`` and ``withheld`` are mutually exclusive: exactly one is set.  A caller
    that reads ``probability`` without checking ``withheld`` gets ``None`` rather than a
    plausible number, which is the intended failure mode.

    ``bound`` is set whenever any declared component was refused and an answer was still
    given.  It is ``None`` for a complete therapy, where the point answer is the answer, and
    ``None`` when the answer is withheld, where stating an interval would be stating the
    probability claim the refusal just declined to make.  See :class:`ProbabilityBound` for
    why the point answer is the interval's **lower** end.

    ``therapy`` travels with the answer rather than beside it.  A label a caller must
    remember to print is a label that will eventually not be printed, and
    :class:`TherapyScope` records what that cost once.  :attr:`therapy_name` is ``None``
    whenever any component was refused; :attr:`label` is always safe.
    """

    inchikey: str
    region_code: str
    year: int
    therapy: TherapyScope
    probability: float | None
    withheld: str | None
    bound: ProbabilityBound | None
    predicted_failure: float | None
    component_failures: dict[str, float]
    chemistry_score: float
    rests_on_imputed: bool
    rests_on_predicted_phi: bool
    weakest_basis: EvidenceBasis
    weakest_phi_source: PhiSource
    curve: ResponseCurve

    @property
    def answered(self) -> bool:
        """True when a probability is available."""
        return self.probability is not None

    @property
    def therapy_name(self) -> str | None:
        """The therapy this answer is about, or ``None`` when part of it was not modelled."""
        return self.therapy.therapy_name

    @property
    def label(self) -> str:
        """What this answer may honestly be called, components and refusals included."""
        return self.therapy.label


def _weakest(components: tuple[TherapyComponent, ...]) -> EvidenceBasis:
    return min(
        (item.basis for item in components),
        key=_BASIS_ORDER.__getitem__,
        default=EvidenceBasis.UNKNOWN,
    )


def _weakest_phi(components: tuple[TherapyComponent, ...]) -> PhiSource:
    return min(
        (item.weakest_phi_source() for item in components),
        key=_PHI_ORDER.__getitem__,
        default=PhiSource.ASSUMED,
    )


def _withhold(inputs: DecisionInputs, reason: str, curve: ResponseCurve) -> Decision:
    return Decision(
        inchikey=inputs.inchikey,
        region_code=inputs.region_code,
        year=inputs.year,
        therapy=inputs.therapy,
        probability=None,
        withheld=reason,
        bound=None,
        predicted_failure=None,
        component_failures={},
        chemistry_score=inputs.chemistry_score,
        rests_on_imputed=False,
        rests_on_predicted_phi=False,
        weakest_basis=_weakest(inputs.components),
        weakest_phi_source=_weakest_phi(inputs.components),
        curve=curve,
    )


def _policy_refusal(inputs: DecisionInputs, policy: DecisionPolicy) -> str | None:
    """Refusals that come from the caller's policy rather than from missing data.

    Split out from :func:`_refusal` so that neither function hides a branch behind a
    length limit.  Both flags are **on** by default, so these are the refusals a caller who
    has not chosen a policy receives; each exists so that a report which must rest only on
    observation can say so in one place instead of auditing its inputs.
    """
    if policy.require_measured_resistance:
        imputed = sorted(
            item.name
            for item in inputs.components
            if any(cls.provenance is Provenance.IMPUTED for cls in item.classes)
        )
        if imputed:
            return (
                "This policy requires measured genotype frequencies, and these are imputed: "
                f"{', '.join(imputed)}."
            )
    if policy.require_clinical_phi:
        unobserved = sorted(
            f"{item.name} ({item.weakest_phi_source().value})"
            for item in inputs.components
            if item.weakest_phi_source() is not PhiSource.CLINICAL
        )
        if unobserved:
            return (
                "This policy requires failure probabilities observed in trials, and these "
                f"are not: {', '.join(unobserved)}. A predicted or assumed phi may be "
                "reported as such, but not as a measured treatment-failure rate."
            )
    return None


def _refusal(inputs: DecisionInputs, policy: DecisionPolicy) -> str | None:
    """The reason no answer can be given, or None when one can."""
    if not inputs.components:
        return (
            "No therapy component is characterised for this drug, so local genotype "
            "frequencies cannot be applied to it. This is ignorance about the compound, not "
            "evidence that it will work here, and the two must not be reported alike."
        )
    bare = sorted(item.name for item in inputs.components if not item.classes)
    if bare:
        return (
            f"This region and year carry no genotype frequencies for {', '.join(bare)}. "
            "Reporting the chemistry score alone would answer whether the compound is potent "
            "anywhere, not whether it works here."
        )
    unknown = sorted(item.name for item in inputs.components if item.basis is EvidenceBasis.UNKNOWN)
    if unknown:
        return (
            f"No validated resistance marker is known for {', '.join(unknown)}, so there is "
            "no genotype mixture to evaluate. There is no frequency that means 'unknown'."
        )
    short = sorted(
        f"{item.name} ({item.frequency_mass:.3f})"
        for item in inputs.components
        if abs(item.frequency_mass - 1.0) > policy.frequency_tolerance
    )
    if short:
        return (
            f"Genotype frequencies do not account for every local parasite: {', '.join(short)}. "
            "Renormalising would assume the unaccounted parasites resemble the accounted ones."
        )
    return _policy_refusal(inputs, policy)


def decide(inputs: DecisionInputs, *, policy: DecisionPolicy | None = None) -> Decision:
    """Answer "will this drug work here, now?", or state why it cannot be answered.

    See the module docstring for the rule, where it came from, and the standing it has.
    """
    policy = policy or DecisionPolicy()
    reason = _refusal(inputs, policy)
    if reason is not None:
        return _withhold(inputs, reason, policy.response_curve)

    if policy.response_curve is ResponseCurve.GENOTYPE_MIXTURE:
        per_component = {item.name: item.expected_failure() for item in inputs.components}
        failure = math.prod(per_component.values())
    else:
        # The legacy form, kept only for comparison: it ignores phi entirely, so its
        # per-component figure is a resistant-class frequency and not a failure probability.
        per_component = {item.name: item.resistant_frequency() for item in inputs.components}
        failure = sum(per_component.values()) / len(per_component)

    probability = 1.0 - failure
    # An unmodelled component can only shrink ``F``, so the point answer is the interval's
    # lower end.  ``ProbabilityBound`` carries the arithmetic and the reason it runs this way.
    #
    # Only under the genotype mixture, because only there is ``F`` a product.  The legacy
    # curve averages resistant-class frequencies and ignores ``phi`` entirely, so its figure
    # is not a failure probability and no bound follows from it; a bound computed the same
    # way there would be arithmetic borrowed from a model that was not run.
    bound = (
        ProbabilityBound(
            lower=probability,
            upper=1.0,
            unmodelled=tuple(item.name for item in inputs.therapy.refused),
        )
        if inputs.therapy.refused and policy.response_curve is ResponseCurve.GENOTYPE_MIXTURE
        else None
    )

    return Decision(
        inchikey=inputs.inchikey,
        region_code=inputs.region_code,
        year=inputs.year,
        therapy=inputs.therapy,
        probability=probability,
        withheld=None,
        bound=bound,
        predicted_failure=failure,
        component_failures=per_component,
        chemistry_score=inputs.chemistry_score,
        rests_on_imputed=any(
            cls.provenance is Provenance.IMPUTED
            for item in inputs.components
            for cls in item.classes
        ),
        rests_on_predicted_phi=any(
            cls.phi_source is not PhiSource.CLINICAL
            for item in inputs.components
            for cls in item.classes
        ),
        weakest_basis=_weakest(inputs.components),
        weakest_phi_source=_weakest_phi(inputs.components),
        curve=policy.response_curve,
    )
