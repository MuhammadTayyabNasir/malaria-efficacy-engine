"""Validate study files before any stage starts."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import pytest
from pydantic import ValidationError

from dse.pipeline import StudyConfig
from dse.studies.malaria_falciparum import STUDY

pytestmark = pytest.mark.boundary


def test_config_round_trips_through_json() -> None:
    restored = StudyConfig.model_validate_json(STUDY.model_dump_json())
    assert restored == STUDY
    assert restored.model_dump(mode="json") == STUDY.model_dump(mode="json")


@pytest.mark.parametrize(
    ("section", "value", "message"),
    [
        ("source", {"name": "missing"}, "Unknown source plugin 'missing'.*chembl"),
        ("features", {"name": "missing"}, "Unknown featuriser plugin 'missing'.*ecfp_counts_rdkit"),
        (
            "splits",
            [{"name": "missing", "role": "reported"}],
            "Unknown splitter plugin 'missing'.*scaffold",
        ),
        ("models", [{"name": "missing"}], "Unknown model plugin 'missing'.*dummy"),
        (
            "evaluation",
            {"metrics": [{"name": "missing"}]},
            "Unknown metric plugin 'missing'.*average_precision",
        ),
        ("models", [], "models.*\n.*at least 1"),
        ("models", [{"name": "dummy"}, {"name": "dummy"}], "models.*unique"),
        ("splits", [{"name": "random", "role": "invalid"}], "role"),
        (
            "splits",
            [{"name": "random", "role": "reported", "fractions": [0.8, 0.1, 0.2]}],
            "fractions must sum to 1",
        ),
        (
            "splits",
            [{"name": "random", "role": "reported", "fractions": [-0.1, 0.6, 0.5]}],
            "fractions",
        ),
        ("cleaning", {"activity_threshold": 15}, "activity_threshold"),
        ("cleaning", {"activity_threshold": -1}, "activity_threshold"),
        ("cleaning", {"activity_threshold": float("nan")}, "activity_threshold"),
        ("cleaning", {"activity_threshold": 7, "mw_min": 1500}, "mw_min.*mw_max"),
        (
            "cleaning",
            {"activity_threshold": 7, "regimes": {"include": ["curated", "curated"]}},
            "unique regime names",
        ),
        (
            "cleaning",
            {"activity_threshold": 7, "regimes": {"include": ["invalid"]}},
            "Unknown campaign regimes",
        ),
        (
            "cleaning",
            {
                "activity_threshold": 7,
                "regimes": {"column": "cohort", "include": ["A"], "assay_ids": ["X"]},
            },
            "cannot be combined with campaign identifiers",
        ),
        (
            "evaluation",
            {"metrics": [{"name": "average_precision"}], "thresholds": [0.5]},
            "thresholds and threshold_metrics",
        ),
        ("source", {"name": "chembl", "params": {"n": float("inf")}}, "JSON compliant"),
    ],
)
def test_invalid_config_fails_at_construction(section: str, value: Any, message: str) -> None:
    data = STUDY.model_dump(mode="json")
    data[section] = value
    with pytest.raises(ValidationError, match=message):
        StudyConfig.model_validate(data)


def test_pipeline_contains_no_study_constants() -> None:
    pipeline = Path(__file__).resolve().parents[2] / "src" / "dse" / "pipeline"
    pattern = re.compile(r"falciparum|Potency|pchembl|\b6\.0\b", flags=re.IGNORECASE)
    sources = sorted(pipeline.rglob("*.py"))
    assert sources, f"No framework source files found in {pipeline}"
    matches = [
        f"{source.name}:{lineno}: {line.strip()}"
        for source in sources
        for lineno, line in enumerate(source.read_text(encoding="utf-8").splitlines(), start=1)
        if pattern.search(line)
    ]
    assert not matches, (
        "Study-specific constants belong in src/dse/studies so a new disease can use the "
        "same framework. Move these values into study settings:\n" + "\n".join(matches)
    )
