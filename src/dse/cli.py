"""The command line this package has declared since before it existed.

``pyproject.toml`` has carried ``[project.scripts] dse = "dse.cli:app"`` and ``typer>=0.12``
for an interface that was never written, so anyone who installed this package got a command
that raised ``ModuleNotFoundError: No module named 'dse.cli'``.  A regulatory assessment of
this framework began by running that command.

Why this was written rather than the declaration removed
--------------------------------------------------------
The alternative was to delete the entry point and the dependency, so that the metadata told
the truth about a library with no command line.  That was argued on the premise that an
honest command could not be built yet: that the decision layer cannot be driven from this
project's own ingested data, because :func:`~dse.decision.assemble.assemble_component`
demands a row per accepted allele including explicit zeros, while
:func:`~dse.ingest.who_threats_map.read_marker_studies` emits only mutant rows.

**That premise is false, and the check is this command.**
:func:`~dse.ingest.who_threats_map.declare_unobserved_absent` is exactly that bridge and is
already in ``src``: it adds the explicit zero rows for alleles a *resolved* survey looked
for and did not find.  Driven through it, Pakistan 2019 assembles from the committed WHO
download without a line of hand-assembly.

What this command will mostly print is a **refusal**, and that is the point.  Hand-assembly
is what produced the error this release exists to fix -- a figure computed from artemether
alone, reported under the name artemether-lumefantrine -- and a command that does the
assembly correctly is what removes the step where that happens.  A refusal that names which
component was modelled, which was refused, and why is this framework's honest current output
for most questions; the remedy for a reader who dislikes it is evidence, not a louder number.

What it does not do
-------------------
It does not invent ``phi``.  ``--phi-wild-type``, ``--phi-marker`` and ``--phi-source`` are
required, with no defaults, because D-19 forbids an unlabelled failure probability and
``docs/EC50_CALIBRATION.md`` establishes that nothing in this repository can derive one.
It does not accept imputed frequencies or a non-clinical ``phi`` unless asked in words:
``DecisionPolicy``'s guards are on by default and each has a flag here that names what it
admits.
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Annotated

import pandas as pd
import typer

from dse.decision.assemble import (
    AssemblyError,
    ComponentPhi,
    TherapyAssembly,
    assemble_therapy,
)
from dse.decision.combine import (
    Decision,
    DecisionInputs,
    DecisionPolicy,
    PhiSource,
    decide,
)
from dse.ingest.who_threats_map import (
    build_marker_frequencies,
    declare_unobserved_absent,
    read_marker_studies,
    therapy_components,
)
from dse.mechanism.knowledge_base import load_resistance_markers

__all__ = ["app", "main"]

logger = logging.getLogger(__name__)

app = typer.Typer(
    add_completion=False,
    help=(
        "Ask Layer 4 whether a therapy works in a place in a year, and be told plainly "
        "when it cannot be asked."
    ),
)

#: The committed WHO Malaria Threats Map molecular-marker download.
DEFAULT_MARKERS = Path("data/who/MTM_MOLECULAR_MARKER_STUDY_20261226.xlsx")

#: Carried for provenance only; Layer 1 does not reach Layer 4 at all (D-20).
_UNKNOWN_INCHIKEY = "AAAAAAAAAAAAAA-UHFFFAOYSAAA-N"


def _graded_alleles(markers: pd.DataFrame) -> dict[str, list[str | None]]:
    """Each gene's graded alleles, as :func:`declare_unobserved_absent` wants them.

    The knowledge base's own list and nothing wider: asserting absence for a codon nobody
    grades would be a claim the survey did not make.
    """
    alleles: dict[str, list[str | None]] = {}
    for gene, frame in markers.groupby("marker_gene"):
        alleles[str(gene)] = sorted(
            {None if pd.isna(item) else str(item) for item in frame["mutation"]},
            key=lambda value: (value is None, value or ""),
        )
    return alleles


def _render(assembly: TherapyAssembly, decision: Decision, *, verbose: bool) -> None:
    """Print the answer under a label that says what it is made of.

    The label comes off the decision itself rather than being composed here: a caller who
    skips this function still cannot read the number without reading what it covers.
    """
    typer.echo(f"therapy asked about : {assembly.scope.therapy}")
    typer.echo(f"label               : {decision.label}")
    typer.echo(f"therapy name        : {decision.therapy_name}")
    typer.echo(f"region, year        : {decision.region_code}, {decision.year}")
    for component in assembly.components:
        typer.echo(
            f"  modelled: {component.name} -- q_c = {component.expected_failure():.4f}, "
            f"basis {component.basis.value}, phi {component.weakest_phi_source().value}"
        )
    for refusal in assembly.scope.refused:
        typer.echo(f"  refused : {refusal.name} -- {refusal.reason}")
        if verbose and refusal.detail:
            typer.echo(f"            {refusal.detail}")
    if decision.answered:
        if decision.bound is None:
            typer.echo(f"P(works)            : {decision.probability:.4f}")
        else:
            # Never the bare point value for a partial therapy.  The point value is the
            # bound's lower end and means "every unmodelled component has already failed";
            # printed alone it reads as an estimate of the whole therapy, which is the
            # error TherapyScope exists to record.
            typer.echo(
                f"P(works)            : [{decision.bound.lower:.4f}, "
                f"{decision.bound.upper:.4f}] -- an interval, not a point"
            )
            typer.echo(f"  bound             : {decision.bound.describe()}")
        typer.echo(f"predicted failure   : {decision.predicted_failure:.4f}")
        typer.echo(f"rests on imputed pi : {decision.rests_on_imputed}")
        typer.echo(f"rests on non-clinical phi: {decision.rests_on_predicted_phi}")
    else:
        typer.echo(f"withheld            : {decision.withheld}")


@app.command()
def answer(  # noqa: PLR0917 - Typer builds the interface from the signature, and
    # every one of these is an input Layer 4 refuses to supply a default for.
    therapy: Annotated[str, typer.Argument(help="Therapy as the WHO efficacy download spells it.")],
    region_code: Annotated[str, typer.Argument(help="ISO-2 region code, e.g. PK.")],
    year: Annotated[int, typer.Argument(help="The year being decided about.")],
    phi_wild_type: Annotated[
        float,
        typer.Option(
            "--phi-wild-type",
            help="Failure probability of the marker-free class. Supplied, never derived.",
        ),
    ],
    phi_marker: Annotated[
        float,
        typer.Option("--phi-marker", help="Failure probability of the marker-carrying class."),
    ],
    phi_source: Annotated[
        PhiSource,
        typer.Option("--phi-source", help="Where those two numbers came from. No default."),
    ],
    markers_path: Annotated[
        Path,
        typer.Option("--markers", help="WHO molecular-marker download."),
    ] = DEFAULT_MARKERS,
    accept_imputed_frequencies: Annotated[
        bool,
        typer.Option(
            "--accept-imputed-frequencies",
            help="Answer on frequencies filled from a neighbour rather than surveyed here.",
        ),
    ] = False,
    accept_unobserved_phi: Annotated[
        bool,
        typer.Option(
            "--accept-unobserved-phi",
            help="Answer on a phi that was predicted or assumed rather than observed.",
        ),
    ] = False,
    verbose: Annotated[bool, typer.Option("--verbose", help="Print each refusal in full.")] = False,
) -> None:
    """Answer "will this therapy work here, now?", or say why it cannot be answered."""
    components = therapy_components(therapy)
    if not components:
        raise typer.BadParameter(f"{therapy!r} names no active ingredient")

    markers = load_resistance_markers()
    studies = read_marker_studies(markers_path)
    frequencies = build_marker_frequencies(
        declare_unobserved_absent(studies, alleles=_graded_alleles(markers))
    )
    phi = ComponentPhi(wild_type=phi_wild_type, marker=phi_marker, source=phi_source)
    try:
        assembly = assemble_therapy(
            therapy,
            components,
            markers=markers,
            frequencies=frequencies,
            region_code=region_code,
            year=year,
            phi=dict.fromkeys(components, phi),
        )
    except (AssemblyError, ValueError) as error:
        raise typer.BadParameter(str(error)) from error

    decision = decide(
        DecisionInputs(
            inchikey=_UNKNOWN_INCHIKEY,
            region_code=region_code,
            year=year,
            therapy=assembly.scope,
            chemistry_score=0.0,
            components=assembly.components,
        ),
        policy=DecisionPolicy(
            require_measured_resistance=not accept_imputed_frequencies,
            require_clinical_phi=not accept_unobserved_phi,
        ),
    )
    _render(assembly, decision, verbose=verbose)


def main() -> None:
    """Entry point, for callers that want a function rather than a Typer app."""
    app()


if __name__ == "__main__":
    main()
