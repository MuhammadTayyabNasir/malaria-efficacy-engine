"""Turn Layer 2's markers and Layer 3's frequencies into Layer 4's therapy components.

This is the join the project is about.  Layer 2 says which genes a drug is exposed to;
Layer 3 says how common each allele is in one place in one year; Layer 4 needs ``pi`` per
genotype class per drug component.  Nothing else in the framework crosses from one layer
to another with values attached, and it is deliberately the only module that does.

Why it does not live in the pipeline
------------------------------------
Because "wire Layer 3 in" cannot mean registering an epidemiology source beside the
featurisers.  :mod:`dse.contracts.layers` records the measurement that forbids it: in-vitro
activity does not vary by region, so joining region statistics onto Layer 1's rows inflates
the row count about a hundredfold without adding information, narrows every bootstrap
interval about tenfold, and lands one compound in train and test at once.  Layer 3 attaches
to Layer 4, and Layer 4 is not a pipeline stage.  A ``StudyConfig`` therefore does not and
should not be able to name an epidemiology plugin.

What is assumed, and where it stops
-----------------------------------
**Alleles at one locus are mutually exclusive, so their frequencies add.**  A parasite
carries one ``pfk13`` allele, not four, so a component's marker-carrying fraction is the
*sum* over the accepted alleles of that gene.  This is the whole reason the module can work
from marker frequencies at all, and it holds only within a gene.

**Across genes it stops, and this module refuses rather than guessing.**  Chloroquine is
exposed to ``pfcrt`` *and* ``pfmdr1``; piperaquine to ``pfcrt`` and ``pfplasmepsin2-3``.
Combining two genes needs their joint distribution, and marker frequencies do not carry it:
assuming linkage equilibrium would be the assumption ``FAILURE_RESPONSE_CURVE.md`` §7.1
names as the first thing that would break the factorisation, because resistant haplotypes
are commoner than the product of their parts.  Haplotype frequencies would remove the
problem and are an open question, not a setting.

**A mutation is not always the resistant allele.**  Lumefantrine selects *towards* wild-type
``pfmdr1`` N86, so for that drug the wild-type class is the one carrying the elevated
``phi``.  The knowledge base records this as ``mutation_kind ==
"wild_type_allele_selection"`` and this module reads it; treating "mutation present" as
"resistant" would invert lumefantrine's answer.  ``allele_selection`` is excluded outright,
because the knowledge base marks it as a frequency shift rather than a failure marker.

``phi`` is never derived here
-----------------------------
The caller supplies ``phi_wild_type`` and ``phi_marker`` with a :class:`~dse.decision
.combine.PhiSource`, because Layer 1's output cannot produce them -- ``docs/EC50_CALIBRATION
.md`` has the argument, and D-20 the consequence.  This module's job is ``pi``.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from typing import Final

import pandas as pd

from dse.contracts.schemas import MarkerFrequencySchema
from dse.decision.combine import (
    ComponentRefusal,
    EvidenceBasis,
    GenotypeClass,
    PhiSource,
    Provenance,
    TherapyComponent,
    TherapyScope,
)
from dse.mechanism.knowledge_base import markers_for_drug

__all__ = [
    "ACCEPTED_STRENGTHS",
    "STRENGTH_BASIS",
    "AssemblyError",
    "ComponentMarker",
    "ComponentPhi",
    "TherapyAssembly",
    "assemble_component",
    "assemble_therapy",
    "resolve_component_marker",
]


class AssemblyError(ValueError):
    """Layer 3's evidence does not support a component for this drug, place and year.

    Raised rather than returned because every cause is something a caller must decide about
    -- narrow the drug, find the data, or accept that the question cannot be answered here.
    None of them has a safe default, and a component assembled from a default would read in
    Layer 4 exactly like one assembled from evidence.
    """


#: What each of the knowledge base's strengths implies about a component's evidence basis.
#:
#: Every strength in ``ALLOWED_STRENGTHS`` appears, so that a caller who widens
#: :data:`ACCEPTED_STRENGTHS` gets a component whose ``basis`` says what they did rather
#: than a :class:`KeyError`.  ``yet_to_be_validated`` is WHO's wording for "resistance is
#: expected but no marker is validated", which is precisely what
#: :attr:`~dse.decision.combine.EvidenceBasis.UNKNOWN` means, and a component carrying it is
#: refused downstream by ``DecisionPolicy.require_measured_resistance``.
#:
#: Mapping ``listed_molecular_marker`` to ``ASSOCIATED`` is a judgement.  WHO tabulates these
#: without a validation grade, so ``CANDIDATE`` would also be defensible; ``ASSOCIATED`` is
#: used because appearing on WHO's own marker list is stronger evidence than a candidacy
#: claim in one paper.  The basis is on the returned component, so a reader can disagree.
STRENGTH_BASIS: Final[dict[str, EvidenceBasis]] = {
    "validated": EvidenceBasis.VALIDATED,
    "listed_molecular_marker": EvidenceBasis.ASSOCIATED,
    "candidate_or_associated": EvidenceBasis.CANDIDATE,
    "potential_marker": EvidenceBasis.UNKNOWN,
    "yet_to_be_validated": EvidenceBasis.UNKNOWN,
    "resistance_not_documented": EvidenceBasis.UNKNOWN,
    "not_associated": EvidenceBasis.UNKNOWN,
}

#: Strengths accepted unless the caller says otherwise: the grades that name an allele a
#: frequency could be looked up for *and* carry evidence that an outcome tracks it.  A drug
#: whose only markers fall outside this set is refused, which is the correct answer rather
#: than a limitation -- it is what D-18 requires when no validated marker exists, and it is
#: why an artemisinin-based combination cannot be assembled as a pair today.
#:
#: ``potential_marker`` is deliberately **excluded**, and the exclusion is the load-bearing
#: part of this constant rather than an oversight.  WHO's 2026 compendium defines a potential
#: marker as one supported by a single evidence domain, and for the partner drugs that means
#: the laboratory alone: the compendium's Lumefantrine sheet carries exactly one row,
#: ``Pfmdr1 Amplification``, graded "Potential marker (Lab.)", with the clinical and
#: genetic-epidemiology columns empty, under a summary text saying the review "did not
#: identify any validated or candidate molecular markers associated with lumefantrine
#: resistance".  Admitting it would let Layer 4 attach a 28-day treatment-failure probability
#: to a genotype class whose link to any treatment outcome WHO states is unestablished --
#: in a health application, and for the single most widely used ACT in the world.  The same
#: gene and alteration are graded ``validated`` for mefloquine in that same document, which
#: is precisely why the grade must be read per drug-marker pair and never per gene.
#:
#: Widening this set is a claim about evidence, not a configuration change.  Anything that
#: widens it to admit ``potential_marker`` owes the argument, from citations, that WHO's
#: lowest grade supports a failure probability.
ACCEPTED_STRENGTHS: Final[frozenset[str]] = frozenset(
    {"validated", "listed_molecular_marker", "candidate_or_associated"}
)

#: Mutation kinds where the *mutant* class carries the elevated ``phi``.
_ELEVATED_WITH_MUTANT: Final[frozenset[str]] = frozenset(
    {"point_mutation", "haplotype_codon", "copy_number_amplification"}
)

#: Mutation kinds where the *wild-type* class carries it instead.
_ELEVATED_WITH_WILD_TYPE: Final[frozenset[str]] = frozenset({"wild_type_allele_selection"})

#: Weakest first, so that ``min`` returns the weakest basis among a drug's accepted markers.
#: A component is only as well-founded as its worst usable allele.
_BASIS_RANK: Final[dict[EvidenceBasis, int]] = {
    EvidenceBasis.UNKNOWN: 0,
    EvidenceBasis.CANDIDATE: 1,
    EvidenceBasis.ASSOCIATED: 2,
    EvidenceBasis.VALIDATED: 3,
}


def _accepted_markers(
    markers: pd.DataFrame, drug_name: str, accepted: frozenset[str]
) -> pd.DataFrame:
    """Rows for one drug whose strength and kind both make them usable."""
    rows = markers_for_drug(markers, drug_name)
    if rows.empty:
        raise AssemblyError(
            f"the mechanism knowledge base holds nothing about {drug_name!r}. That is not "
            "the same as that drug having no resistance marker, and Layer 4 must not be "
            "told either."
        )

    usable = rows[
        rows["association_strength"].isin(accepted)
        & rows["mutation_kind"].isin(_ELEVATED_WITH_MUTANT | _ELEVATED_WITH_WILD_TYPE)
    ]
    if usable.empty:
        present = sorted(set(rows["association_strength"]))
        raise AssemblyError(
            f"{drug_name!r} has no marker usable as a genotype class: its markers are graded "
            f"{present}, against accepted {sorted(accepted)}. Where WHO says resistance is "
            "expected but no marker is validated, there is no allele whose frequency could "
            "stand in, and Layer 4 should withhold rather than be handed a stand-in."
        )
    return usable


def _single_gene(usable: pd.DataFrame, drug_name: str) -> str:
    """The one gene this component is read from, or a refusal naming why there is no one."""
    genes = sorted(str(item) for item in set(usable["marker_gene"]))
    if len(genes) > 1:
        raise AssemblyError(
            f"{drug_name!r} is exposed to more than one gene ({', '.join(genes)}), and marker "
            "frequencies do not carry their joint distribution. Combining them would assume "
            "linkage equilibrium, which is the assumption FAILURE_RESPONSE_CURVE.md section "
            "7.1 identifies as the first thing that breaks the factorisation, because "
            "resistant haplotypes are commoner than the product of their parts. Supply "
            "haplotype frequencies, or assemble this component by hand."
        )
    return genes[0]


def _direction_is_inverted(usable: pd.DataFrame, drug_name: str, gene: str) -> bool:
    """True when the wild-type class is the one carrying the elevated ``phi``."""
    kinds = set(usable["mutation_kind"])
    inverted = kinds <= _ELEVATED_WITH_WILD_TYPE
    if not inverted and not kinds.isdisjoint(_ELEVATED_WITH_WILD_TYPE):
        raise AssemblyError(
            f"{drug_name!r} mixes selection towards wild-type {gene} with selection towards "
            f"mutant {gene} ({sorted(kinds)}). The two point opposite ways and cannot share "
            "one pair of genotype classes. Narrow the accepted strengths, or assemble this "
            "component by hand."
        )
    return inverted


@dataclass(frozen=True)
class ComponentMarker:
    """Which marker a drug may be read from, and which way round it points.

    Returned by :func:`resolve_component_marker` so that a caller outside
    :func:`assemble_component` -- the Layer 3 back-test is the one that exists -- resolves
    a drug to a gene through the knowledge base instead of writing the pairing down by
    hand.  A hand-written mapping is how ``pfmdr1`` copy number, which the knowledge base
    grades for **mefloquine**, came to stand for lumefantrine; see ``docs/REVIEW_PR8.md``.
    """

    drug_name: str
    gene: str
    inverted: bool
    """True when the **wild-type** class is the one carrying the elevated ``phi``."""

    kinds: frozenset[str]
    """The ``mutation_kind`` values the knowledge base grades for this drug and gene."""


def resolve_component_marker(
    drug_name: str,
    *,
    markers: pd.DataFrame,
    accepted_strengths: frozenset[str] | None = None,
    measured_kinds: Mapping[str, str] | None = None,
) -> ComponentMarker:
    """The one gene a drug may be read from, or a refusal naming why there is none.

    This is :func:`assemble_component`'s first three steps, exposed so that nothing else
    has to repeat them.  It refuses on exactly the same grounds: a drug the knowledge base
    says nothing about, a drug whose markers are all graded below
    ``accepted_strengths``, a drug exposed to more than one gene, and a drug whose markers
    point both ways at once.

    ``measured_kinds`` adds the check a data source needs and the knowledge base cannot
    make alone: it maps a gene to the ``mutation_kind`` that source actually *measures*.
    A gene can be graded for one drug as a point mutation and for another as copy number,
    and a frequency table keyed by gene alone cannot tell them apart.  The WHO Malaria
    Threats Map measures ``pfmdr1`` only as copy number -- which the knowledge base grades
    for mefloquine -- while grading lumefantrine and amodiaquine against ``pfmdr1`` point
    mutations that the download does not carry.  Without this check a gene symbol matches,
    the join succeeds, and one drug's marker stands in for another's.
    """
    accepted = ACCEPTED_STRENGTHS if accepted_strengths is None else accepted_strengths
    unknown = sorted(accepted - set(STRENGTH_BASIS))
    if unknown:
        raise ValueError(f"not strengths the knowledge base uses: {unknown}")
    usable = _accepted_markers(markers, drug_name, accepted)
    gene = _single_gene(usable, drug_name)
    inverted = _direction_is_inverted(usable, drug_name, gene)
    kinds = frozenset(str(item) for item in set(usable["mutation_kind"]))
    if measured_kinds is not None:
        measured = measured_kinds.get(gene)
        if measured is None:
            raise AssemblyError(
                f"{drug_name!r} is read from {gene}, which this source does not measure. "
                f"It measures {sorted(measured_kinds)}. A gene it does not carry is a gap "
                "in the source, and filling it from another gene would answer a different "
                "question."
            )
        if measured not in kinds:
            raise AssemblyError(
                f"this source measures {gene} as {measured!r}, but the knowledge base "
                f"grades {drug_name!r} against {gene} as {sorted(kinds)}. The same gene is "
                "graded for different drugs by different kinds of change -- a point "
                "mutation and a change in copy number are different mechanisms and "
                "different markers -- so a frequency keyed by gene alone would let one "
                "drug's marker stand in for another's."
            )
    return ComponentMarker(drug_name=drug_name, gene=gene, inverted=inverted, kinds=kinds)


def _marker_mass(
    usable: pd.DataFrame,
    frequencies: pd.DataFrame,
    *,
    drug_name: str,
    gene: str,
    region_code: str,
    year: int,
    minimum_denominator: int,
) -> tuple[float, Provenance]:
    """Summed frequency of the accepted alleles, and whether any of it was imputed."""
    wanted = usable[["marker_gene", "mutation"]].drop_duplicates()
    here = frequencies[
        (frequencies["region_code"] == region_code)
        & (frequencies["year"] == year)
        & (frequencies["marker_gene"] == gene)
    ]
    matched = wanted.merge(here, on=["marker_gene", "mutation"], how="left")

    absent = matched[matched["marker_frequency"].isna()]
    if not absent.empty:
        names = sorted(f"{gene} {item or '(no codon)'}" for item in absent["mutation"])
        raise AssemblyError(
            f"Layer 3 has no frequency for {region_code} in {year} for {len(names)} of "
            f"{len(matched)} accepted {drug_name!r} alleles: {', '.join(names)}. Treating a "
            "missing allele as absent would let a gap in the survey read as the absence of "
            "resistance, which is the failure mode Layer 4 exists to refuse. Supply an "
            "explicit zero with its denominator if that is what the survey found."
        )

    thin = matched[matched["denominator"] < minimum_denominator]
    if not thin.empty:
        worst = int(thin["denominator"].min())
        raise AssemblyError(
            f"the thinnest {drug_name!r} allele survey for {region_code} in {year} genotyped "
            f"{worst} isolates, below the {minimum_denominator} this call requires. A "
            "frequency is not more certain for being written down."
        )

    mass = float(matched["marker_frequency"].sum())
    if mass > 1.0:
        raise AssemblyError(
            f"the accepted {gene} alleles for {drug_name!r} in {region_code} in {year} sum to "
            f"{mass:.3f}. Alleles at one locus are mutually exclusive, so a sum above one "
            "means the rows double-count, mix loci, or come from different denominators. "
            "This is a data defect and is not clipped."
        )

    imputed = bool(matched["is_imputed"].any())
    return mass, Provenance.IMPUTED if imputed else Provenance.MEASURED


def assemble_component(
    drug_name: str,
    *,
    markers: pd.DataFrame,
    frequencies: pd.DataFrame,
    region_code: str,
    year: int,
    phi_wild_type: float,
    phi_marker: float,
    phi_source: PhiSource,
    accepted_strengths: frozenset[str] | None = None,
    minimum_denominator: int = 1,
) -> TherapyComponent:
    """Build one therapy component for one drug in one region in one year.

    Parameters
    ----------
    drug_name
        As the mechanism knowledge base spells it; matched case-insensitively.
    markers
        Layer 2's table, from :func:`~dse.mechanism.knowledge_base.load_resistance_markers`.
    frequencies
        Layer 3's table, conforming to
        :class:`~dse.contracts.schemas.MarkerFrequencySchema`.
    region_code, year
        The place and time being decided about.
    phi_wild_type, phi_marker
        The 28-day failure probabilities of the two classes, **supplied, never derived**.
        ``phi_marker`` is the elevated one whichever allele carries it.
    phi_source
        Where those two numbers came from.  Required, with no default, per D-19.
    accepted_strengths
        Marker grades to accept.  Defaults to :data:`ACCEPTED_STRENGTHS`.  Widening it to
        an ungraded strength is allowed and yields a component whose ``basis`` is
        ``UNKNOWN``, which ``DecisionPolicy.require_measured_resistance`` then refuses.
    minimum_denominator
        Refuse if any allele's survey genotyped fewer isolates than this.

    Returns
    -------
    TherapyComponent
        Two genotype classes whose ``local_frequency`` sums to one.

    Raises
    ------
    AssemblyError
        Whenever the evidence does not support a component.  Every message says what is
        missing and what the caller's options are; none of them is a default.

    Notes
    -----
    A component is returned only when one gene answers for the drug, every accepted allele
    of that gene has a frequency for this region and year, and the alleles all point the
    same way.  Those conditions exclude today's artemisinin-based combinations as a pair:
    the partner drugs' markers are graded ``yet_to_be_validated``, so the partner component
    refuses.  That is WHO's position rather than this module's, and the refusal is the
    honest output.
    """
    accepted = ACCEPTED_STRENGTHS if accepted_strengths is None else accepted_strengths
    unknown = sorted(accepted - set(STRENGTH_BASIS))
    if unknown:
        raise ValueError(f"not strengths the knowledge base uses: {unknown}")
    if minimum_denominator < 1:
        raise ValueError("minimum_denominator must be at least 1")

    validated = MarkerFrequencySchema.validate(frequencies)
    usable = _accepted_markers(markers, drug_name, accepted)
    gene = _single_gene(usable, drug_name)
    inverted = _direction_is_inverted(usable, drug_name, gene)

    mass, provenance = _marker_mass(
        usable,
        validated,
        drug_name=drug_name,
        gene=gene,
        region_code=region_code,
        year=year,
        minimum_denominator=minimum_denominator,
    )

    basis = min(
        (STRENGTH_BASIS[item] for item in set(usable["association_strength"])),
        key=_BASIS_RANK.__getitem__,
    )

    alleles = ", ".join(sorted(str(item) for item in usable["mutation"] if pd.notna(item)))
    mutant_label = f"{gene} {alleles}" if alleles else f"{gene} amplified"
    wild_label = f"{gene} wild type"

    # ``mass`` is always the frequency of the *mutant* class; which class carries the
    # elevated ``phi`` is what inversion changes, never which one the survey counted.
    mutant = GenotypeClass(
        label=mutant_label,
        local_frequency=mass,
        failure_probability=phi_wild_type if inverted else phi_marker,
        provenance=provenance,
        phi_source=phi_source,
        is_resistant=not inverted,
    )
    wild = GenotypeClass(
        label=wild_label,
        local_frequency=1.0 - mass,
        failure_probability=phi_marker if inverted else phi_wild_type,
        provenance=provenance,
        phi_source=phi_source,
        is_resistant=inverted,
    )
    return TherapyComponent(name=drug_name, classes=(wild, mutant), basis=basis)


@dataclass(frozen=True)
class ComponentPhi:
    """One component's two failure probabilities and where they came from.

    Grouped so that :func:`assemble_therapy` can take one per component without three
    parallel mappings that could fall out of step with each other.
    """

    wild_type: float
    marker: float
    source: PhiSource


@dataclass(frozen=True)
class TherapyAssembly:
    """Every component of a therapy that could be assembled, and why the rest could not.

    ``scope`` is the thing a caller must not be able to lose: it is handed straight to
    :class:`~dse.decision.combine.DecisionInputs`, which refuses a scope describing a
    different component set from the one it was given, so the label on the answer and the
    arithmetic behind it cannot disagree.
    """

    components: tuple[TherapyComponent, ...]
    scope: TherapyScope


def assemble_therapy(
    therapy: str,
    component_drugs: tuple[str, ...],
    *,
    markers: pd.DataFrame,
    frequencies: pd.DataFrame,
    region_code: str,
    year: int,
    phi: Mapping[str, ComponentPhi],
    accepted_strengths: frozenset[str] | None = None,
    minimum_denominator: int = 1,
) -> TherapyAssembly:
    """Assemble every component of a therapy, recording each refusal rather than dropping it.

    :func:`assemble_component` refuses one drug at a time by raising, which leaves the
    caller holding the decision about what to do with the rest -- and the regulatory
    assessment of this framework found that what callers do is carry on with the components
    that survived and keep the therapy's name.  This function makes the surviving set and
    the refused set arrive together, as a :class:`~dse.decision.combine.TherapyScope` that
    has no therapy name while anything is refused.

    An :class:`AssemblyError` for one component is recorded as a
    :class:`~dse.decision.combine.ComponentRefusal` and does not stop the others.  Anything
    else -- a ``ValueError`` from a bad argument, a schema failure -- propagates, because it
    is a defect in the call rather than a statement about the evidence.

    Raises
    ------
    ValueError
        If ``component_drugs`` is empty, or ``phi`` does not cover every component.  Both
        are mistakes in the call: a therapy with no declared component cannot be labelled,
        and a missing ``phi`` has no safe stand-in.
    """
    if not component_drugs:
        raise ValueError(f"{therapy!r} declares no component to assemble")
    missing = sorted(set(component_drugs) - set(phi))
    if missing:
        raise ValueError(f"no failure probabilities supplied for {missing}")

    built: list[TherapyComponent] = []
    refused: list[ComponentRefusal] = []
    for drug_name in component_drugs:
        values = phi[drug_name]
        try:
            built.append(
                assemble_component(
                    drug_name,
                    markers=markers,
                    frequencies=frequencies,
                    region_code=region_code,
                    year=year,
                    phi_wild_type=values.wild_type,
                    phi_marker=values.marker,
                    phi_source=values.source,
                    accepted_strengths=accepted_strengths,
                    minimum_denominator=minimum_denominator,
                )
            )
        except AssemblyError as error:
            message = str(error)
            refused.append(
                ComponentRefusal(
                    name=drug_name,
                    reason=message.split(". ", maxsplit=1)[0].rstrip("."),
                    detail=message,
                )
            )
    return TherapyAssembly(
        components=tuple(built),
        scope=TherapyScope(
            therapy=therapy,
            declared=component_drugs,
            modelled=tuple(item.name for item in built),
            refused=tuple(refused),
        ),
    )
