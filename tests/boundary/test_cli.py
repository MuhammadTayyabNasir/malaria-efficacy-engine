"""The command line must exist, and must never print a therapy's name over half a therapy.

``pyproject.toml`` declared ``dse = "dse.cli:app"`` for a module that did not exist, so the
first thing a regulatory assessment of this framework did was run a command that raised
``ModuleNotFoundError``.  The first test here is that regression and nothing more.

The rest are the labelling guarantee at the only place a reader actually meets it.  Layer 4
can be made structurally unable to produce a therapy-named partial result, but a renderer
can still write the therapy's name above an answer that does not cover it, which is what
happened: 31.1% predicted failure for Pakistan, computed from artemether alone, reported as
artemether-lumefantrine, against 0.000 measured in every Pakistani artemether-lumefantrine
arm of 2017 and 2019 in ``data/who/``.
"""

from __future__ import annotations

import pathlib
import tomllib

import pytest
from typer.testing import CliRunner

from dse.cli import DEFAULT_MARKERS, app

runner = CliRunner()

#: The question the regulatory assessment asked, and the arguments it had to hand-assemble.
PAKISTAN = ("Artemether-lumefantrine", "PK", "2019")
PHI = ("--phi-wild-type", "0.311", "--phi-marker", "0.759", "--phi-source", "predicted")


@pytest.fixture(scope="module")
def markers_file() -> pathlib.Path:
    path = pathlib.Path(DEFAULT_MARKERS)
    if not path.exists():  # pragma: no cover - the download is committed
        pytest.skip(f"the WHO molecular-marker download is absent at {path}")
    return path


def test_the_declared_entry_point_resolves() -> None:
    """``pyproject.toml`` promised a command. The promise is kept, or this fails.

    Asserted against the declaration itself rather than against ``dse.cli``, because the
    defect was the gap *between* the two: the module was missing while the declaration
    claimed it, and a test that imports the module by name would not have noticed.
    """
    manifest = tomllib.loads(
        (pathlib.Path(__file__).resolve().parents[2] / "pyproject.toml").read_text(encoding="utf-8")
    )
    target = manifest["project"]["scripts"]["dse"]
    module_name, _, attribute = target.partition(":")
    module = __import__(module_name, fromlist=[attribute])
    assert callable(getattr(module, attribute))


def test_the_help_text_is_available_without_any_data() -> None:
    result = runner.invoke(app, ["--help"])
    assert result.exit_code == 0
    assert "phi-source" in result.output


def test_a_phi_source_has_no_default_so_an_unlabelled_phi_cannot_be_supplied() -> None:
    """D-19: an unlabelled ``phi`` is refused rather than quietly treated as clinical."""
    result = runner.invoke(app, [*PAKISTAN, "--phi-wild-type", "0.311", "--phi-marker", "0.759"])
    assert result.exit_code != 0


def test_the_pakistan_question_is_withheld_and_names_what_was_refused(
    markers_file: pathlib.Path,
) -> None:
    """The answer the regulatory assessment should have received.

    Under the default policy both guards are on, so a predicted ``phi`` is withheld; and
    whether or not it is withheld, the output says that lumefantrine was refused and why.
    """
    result = runner.invoke(app, [*PAKISTAN, *PHI, "--markers", str(markers_file)])
    assert result.exit_code == 0, result.output
    assert "withheld" in result.output
    assert "0.6890" not in result.output
    assert "lumefantrine" in result.output
    assert "yet_to_be_validated" in result.output


def test_the_therapys_name_is_never_printed_over_an_artemether_only_answer(
    markers_file: pathlib.Path,
) -> None:
    """The defect itself, at the renderer.

    With ``--accept-unobserved-phi`` the arithmetic runs and returns the 0.689 the
    assessment was given.  What must not appear anywhere beside it is a claim that the
    number is about artemether-lumefantrine: ``therapy name`` must read ``None``, and the
    label must say which half was modelled and which was refused.

    It must also not appear as a **point value**.  0.689 is the lower end of
    ``P(works) in [0.6890, 1.0000]`` and means "the lumefantrine half has already failed
    completely"; printed on its own it reads as an estimate of the therapy.  See
    ``dse.decision.ProbabilityBound``.
    """
    result = runner.invoke(
        app, [*PAKISTAN, *PHI, "--markers", str(markers_file), "--accept-unobserved-phi"]
    )
    assert result.exit_code == 0, result.output
    assert "P(works)            : [0.6890, 1.0000] -- an interval, not a point" in result.output
    # The bare point value must not be printed anywhere, under any label.
    assert "P(works)            : 0.6890" not in result.output
    assert "lower end" in result.output
    assert "therapy name        : None" in result.output
    assert "artemether component only" in result.output
    assert "lumefantrine refused" in result.output
    # The therapy's name may appear only as the question that was asked, never as the
    # answer's own label.
    for line in result.output.splitlines():
        if "Artemether-lumefantrine" in line:
            assert line.startswith("therapy asked about"), line


def test_an_unparseable_therapy_name_is_refused_rather_than_assembled() -> None:
    result = runner.invoke(app, ["-", "PK", "2019", *PHI])
    assert result.exit_code != 0
