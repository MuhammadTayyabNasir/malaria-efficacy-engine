"""Check def-use reports against small examples with independently known reaching sites."""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path
from textwrap import dedent

import pytest

pytestmark = pytest.mark.property
SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "quality" / "dfg_coverage.py"


@pytest.mark.parametrize(
    ("source", "dead", "undefined", "expected_coverage"),
    [
        (
            """
        def f(flag):
            if flag:
                lost = 42
            return flag
        """,
            [("lost", 3)],
            [],
            0.5,
        ),
        (
            """
        def f(values):
            total = 0
            for value in values:
                total = total + value
            return total
        """,
            [],
            [],
            1.0,
        ),
        (
            """
        def f(values, item):
            result = [item * 2 for item in values if item > 0]
            return result, item
        """,
            [],
            [],
            1.0,
        ),
        (
            """
        def f(values):
            result = [0 for lost in values]
            return result
        """,
            [("lost", 2)],
            [],
            2 / 3,
        ),
        (
            """
        def f(flag):
            if flag:
                result = 10
            return result
        """,
            [],
            [("result", 4)],
            1.0,
        ),
        (
            """
        def f(values):
            for item in values:
                last = item
            return last
        """,
            [],
            [("last", 4)],
            1.0,
        ),
        (
            """
        def f(flag):
            if flag and (number := 3):
                return number
            return 0
        """,
            [],
            [],
            1.0,
        ),
        (
            """
        def f(flag):
            if flag or (number := 3):
                return number
            return 0
        """,
            [],
            [("number", 3)],
            1.0,
        ),
        (
            """
        def f(flag):
            result = 1
            result = 2
            _ = 3
            if flag:
                del result
            return result
        """,
            [("result", 2)],
            [("result", 7)],
            2 / 3,
        ),
        (
            """
        def f(values):
            for item in values:
                x = item
                break
            else:
                x = 0
            return x
        """,
            [],
            [],
            1.0,
        ),
        (
            """
        def f(flag):
            try:
                if flag:
                    raise ValueError()
                result = 2
            finally:
                return result
        """,
            [],
            [("result", 7)],
            1.0,
        ),
        (
            """
        def f(values):
            def read():
                return total
            total = sum(values)
            return read()
        """,
            [],
            [],
            1.0,
        ),
        # A lambda capture is a read, exactly as a nested def's capture is. Treating
        # the two differently reported every captured name as a dead store, which is
        # how `deficits` in dse.splits.grouped came to be flagged.
        (
            """
        def f(items):
            weights = [1, 2, 3]
            return max(items, key=lambda i: weights[i])
        """,
            [],
            [],
            1.0,
        ),
        # The lambda's own parameter must shadow the outer binding, so the outer `i`
        # really is dead here and must still be reported.
        (
            """
        def f(items):
            i = 99
            return max(items, key=lambda i: i)
        """,
            [("i", 2)],
            [],
            0.5,
        ),
    ],
)
def test_exact_dfg_findings(
    source: str,
    dead: list[tuple[str, int]],
    undefined: list[tuple[str, int]],
    expected_coverage: float,
    tmp_path: Path,
) -> None:
    """Exercise the same CLI and machine-readable evidence used by CI."""
    (tmp_path / "fixture.py").write_text(dedent(source).lstrip("\n"), encoding="utf-8")
    process = subprocess.run(
        [sys.executable, str(SCRIPT), str(tmp_path)],
        check=False,
        capture_output=True,
        text=True,
        encoding="utf-8",
        env={**os.environ, "PYTHONIOENCODING": "utf-8", "COLUMNS": "160"},
    )
    assert process.returncode == int(bool(dead or undefined)), process.stderr
    reports = json.loads(process.stdout)
    assert [report["function"] for report in reports] == (
        ["f", "f.read"] if "def read()" in source else ["f"]
    )
    report = reports[0]
    assert report["function"] == "f"
    assert report["all_defs_coverage"] == pytest.approx(expected_coverage)
    assert [(item["name"], item["line"]) for item in report["dead_stores"]] == dead
    assert [(item["name"], item["line"]) for item in report["use_before_def"]] == undefined
    if "total = total + value" in source:
        # The second assignment reaches a use on the next iteration and at loop exit.
        loop_definition = next(
            chain
            for chain in report["def_use_chains"]
            if chain["definition"]["name"] == "total" and chain["definition"]["line"] == 4
        )
        assert {site["line"] for site in loop_definition["uses"]} == {4, 5}
    assert "All defs" in process.stderr


@pytest.mark.parametrize(
    ("source", "dead", "coverage"),
    [
        pytest.param(
            """
            def f(used, _ignored):
                return used
            """,
            [],
            1.0,
            id="underscore-parameter-is-exempt",
        ),
        pytest.param(
            """
            def f(used, **_kwargs):
                return used
            """,
            [],
            1.0,
            id="underscore-var-keyword-is-exempt",
        ),
        pytest.param(
            """
            def f(used, *_args):
                return used
            """,
            [],
            1.0,
            id="underscore-var-positional-is-exempt",
        ),
        pytest.param(
            """
            def f(used, ignored):
                return used
            """,
            [("ignored", 1)],
            0.5,
            id="parameter-without-underscore-is-still-reported",
        ),
        pytest.param(
            """
            def f(used):
                _scratch = used + 1
                return used
            """,
            [("_scratch", 2)],
            0.5,
            id="underscore-local-is-still-a-dead-store",
        ),
    ],
)
def test_deliberately_unused_parameters(
    source: str,
    dead: list[tuple[str, int]],
    coverage: float,
    tmp_path: Path,
) -> None:
    """An underscore parameter disclaims a binding the caller forced on the author.

    A `requests` response hook must accept `**kwargs`; a protocol implementation must
    accept every argument of the protocol. There is no edit that keeps such code correct
    and also silences a dead-store warning, so flagging it only teaches readers to
    ignore this report. The exemption is deliberately narrow: it covers parameters only.
    A local the author both named and assigned is a real dead store, because deleting
    the statement is an available fix -- the last two cases pin both halves of that.
    """
    (tmp_path / "fixture.py").write_text(dedent(source).lstrip("\n"), encoding="utf-8")
    process = subprocess.run(
        [sys.executable, str(SCRIPT), str(tmp_path)],
        check=False,
        capture_output=True,
        text=True,
        encoding="utf-8",
        env={**os.environ, "PYTHONIOENCODING": "utf-8", "COLUMNS": "160"},
    )
    assert process.returncode == int(bool(dead)), process.stderr
    report = json.loads(process.stdout)[0]
    assert [(item["name"], item["line"]) for item in report["dead_stores"]] == dead
    assert report["all_defs_coverage"] == pytest.approx(coverage)
