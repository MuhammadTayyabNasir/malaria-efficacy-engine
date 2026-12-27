"""Hold the dependency advisories this project has accepted, and refuse to let them go stale.

A bare ``pip-audit --ignore-vuln`` is a promise with nobody to keep it.  Once an advisory is
silenced, nothing notices when upstream ships the fix, when the dependency is dropped, or when
the advisory is withdrawn -- and the entry outlives the reason for it.  The project's own CI
comment already names the failure mode this guards against: *failing the build on advisories we
can neither fix nor ship would make a red CI the normal state, which is how real findings get
ignored.*  An ignore that cannot expire is the same problem wearing the opposite mask.

So each accepted advisory is recorded here with the reason it is accepted, and this script fails
the build when any of these stops being true:

* **A fix has shipped.**  ``pip-audit`` now reports a fix version, so the advisory must be fixed
  by upgrading rather than accepted.  This is the case the file exists to catch.
* **The advisory is gone.**  It no longer fires at all -- the dependency was dropped, the pin
  moved, or the advisory was withdrawn.  The entry is then dead and must be deleted, because a
  stale ignore quietly widens over time to cover whatever later takes that ID's place.
* **The entry has no reason.**  An empty justification is not an acceptance.

It deliberately does **not** fail on a new, unlisted advisory: the blocking ``pip-audit`` step
does that, and duplicating the gate here would just make the failure arrive twice.

Usage::

    pip-audit --skip-editable -r runtime-requirements.txt --format json --output audit.json
    python scripts/quality/accepted_advisories.py audit.json
"""

from __future__ import annotations

import argparse
import json
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any


@dataclass(frozen=True)
class Accepted:
    """One advisory this project runs with, and why that is defensible.

    ``reachable_because`` is the part that matters at review time.  "No fix exists" is never on
    its own a reason to accept an advisory -- it only explains why upgrading is not the answer.
    What makes acceptance defensible is that the vulnerable code path is not one this project
    enters, and that claim is written out so a reviewer can check it rather than trust it.
    """

    advisory: str
    package: str
    version: str
    summary: str
    reachable_because: str
    checked_on: str


#: Reviewed 25 December 2026.  Each was verified against the repository, not just read.
ACCEPTED: tuple[Accepted, ...] = (
    Accepted(
        advisory="CVE-2026-92786",
        package="lightgbm",
        version="4.7.0",
        summary=(
            "Out-of-bounds write when parsing a crafted LightGBM *text model file*: the child "
            "and split arrays are not validated, and SHAP prediction then writes past the end."
        ),
        reachable_because=(
            "Not reachable here. The vulnerability needs a model file this project did not "
            "produce, and nothing in src/ or scripts/ loads one: there is no Booster(), no "
            "model_file= and no load_model() anywhere. Models are trained by the pipeline and "
            "cached with joblib under the study's own artefact directory. SHAP is a declared "
            "dependency but dse/explain/ is an empty stub and no module imports shap. "
            "4.7.0 is the newest release, so there is also nothing to upgrade to."
        ),
        checked_on="2026-12-25",
    ),
    Accepted(
        advisory="CVE-2026-137940",
        package="pillow",
        version="13.0.0",
        summary="Integer overflow in Pillow's ImageMath component.",
        reachable_because=(
            "Not reachable here. Nothing in src/, scripts/ or tests/ imports PIL at all, let "
            "alone ImageMath. Pillow is transitive via RDKit and is pinned in pyproject.toml as "
            "a security floor rather than a feature requirement, so it cannot simply be "
            "dropped. Debian's tracker reports the flaw present through 13.1.0 and names no "
            "patched release; pip-audit reports no fix version either."
        ),
        checked_on="2026-12-25",
    ),
)


def _advisory_ids(vulnerability: dict[str, Any]) -> set[str]:
    """Every identifier a pip-audit vulnerability entry is known by.

    An advisory can arrive under its ``PYSEC-`` or ``GHSA-`` id with the ``CVE-`` one listed
    only as an alias, so matching on ``id`` alone would miss it and report the entry dead.
    """
    found = {str(vulnerability.get("id", ""))}
    found.update(str(item) for item in vulnerability.get("aliases", []) or [])
    return {item for item in found if item}


def _reported(report: dict[str, Any]) -> dict[str, dict[str, Any]]:
    """Map every advisory id and alias in the report to its entry, with the package attached."""
    index: dict[str, dict[str, Any]] = {}
    for dependency in report.get("dependencies", []):
        for vulnerability in dependency.get("vulns", []) or []:
            entry = dict(vulnerability)
            entry["_package"] = dependency.get("name", "")
            entry["_version"] = dependency.get("version", "")
            for identifier in _advisory_ids(vulnerability):
                index[identifier] = entry
    return index


def check(report: dict[str, Any]) -> list[str]:
    """Return one message per accepted entry that is no longer defensible as written."""
    index = _reported(report)
    problems: list[str] = []

    for item in ACCEPTED:
        if not item.reachable_because.strip():
            problems.append(f"{item.advisory}: accepted with no justification. Write one.")
            continue

        entry = index.get(item.advisory)
        if entry is None:
            problems.append(
                f"{item.advisory} ({item.package}) no longer appears in the audit. The ignore is "
                "stale: delete the entry here and drop the --ignore-vuln flag from the workflow, "
                "so a future advisory cannot inherit the exemption."
            )
            continue

        fixes = [str(version) for version in entry.get("fix_versions", []) or []]
        if fixes:
            problems.append(
                f"{item.advisory} ({entry['_package']} {entry['_version']}) now has a fix: "
                f"{', '.join(fixes)}. Raise the pin and remove the exemption -- an advisory with "
                "a fix available is not one this project may accept."
            )

    return problems


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path, help="pip-audit --format json output")
    args = parser.parse_args(argv)

    try:
        report = json.loads(args.report.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as error:
        print(f"could not read the audit report at {args.report}: {error}", file=sys.stderr)
        return 2

    problems = check(report)
    for message in problems:
        print(f"STALE: {message}", file=sys.stderr)

    if problems:
        print(
            f"\n{len(problems)} accepted advisory entr"
            f"{'y is' if len(problems) == 1 else 'ies are'} no longer defensible as written.",
            file=sys.stderr,
        )
        return 1

    for item in ACCEPTED:
        print(f"accepted, still unfixed and unreachable: {item.advisory} ({item.package})")
    print(f"{len(ACCEPTED)} accepted advisor{'y' if len(ACCEPTED) == 1 else 'ies'}, none stale.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
