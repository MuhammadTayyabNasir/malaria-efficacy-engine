"""Probe reporting and API invariants across generated valid inputs."""

from __future__ import annotations

import struct
from datetime import datetime, timezone

import pytest
from hypothesis import example, given
from hypothesis import strategies as st
from pydantic import ValidationError

from dse.contracts.schemas import (
    PROB_MAX,
    PROB_MIN,
    SMILES_MAX_LEN,
    CleaningReport,
    EvaluationResult,
    PredictionRequest,
    PredictionResponse,
)

pytestmark = pytest.mark.property
probabilities = st.floats(min_value=PROB_MIN, max_value=PROB_MAX, allow_nan=False)


@st.composite
def valid_counts(draw: st.DrawFn) -> tuple[int, int]:
    rows_in = draw(st.integers(min_value=0))
    return rows_in, draw(st.integers(0, rows_in))


@given(counts=valid_counts())
@example(counts=(0, 0))
def test_retention_rate(counts: tuple[int, int]) -> None:
    """The empty report and every feasible retained count must be meaningful ratios."""
    rows_in, rows_out = counts
    report = CleaningReport(rows_in=rows_in, rows_out=rows_out)
    assert 0.0 <= report.retention_rate <= 1.0
    assert report.retention_rate == (rows_out / rows_in if rows_in else 0.0)


@given(
    scores=st.tuples(probabilities, probabilities),
    toxic_recall=st.none() | probabilities,
    target=probabilities,
)
@example(scores=(PROB_MIN, PROB_MAX), toxic_recall=PROB_MAX, target=PROB_MAX)
@example(scores=(PROB_MAX / 2, PROB_MAX), toxic_recall=PROB_MAX, target=PROB_MAX / 2)
def test_target_pass_is_monotone(
    scores: tuple[float, float], toxic_recall: float | None, target: float
) -> None:
    """A higher ROC-AUC cannot disqualify an otherwise unchanged passing evaluation."""
    low, high = sorted(scores)
    result = EvaluationResult(
        model_family="fixture",
        feature_set="joined",
        split_name="test",
        seed=0,
        roc_auc=low,
        pr_auc=low,
        accuracy=low,
        precision=low,
        recall=low,
        f1=low,
        toxic_class_recall=toxic_recall,
        brier_score=low,
        expected_calibration_error=low,
        n_samples=1,
        n_positive=1,
        fit_seconds=0,
    )
    improved = result.model_copy(update={"roc_auc": high})
    originally_passed = result.meets_targets(roc_auc_target=target)
    improved_passed = improved.meets_targets(roc_auc_target=target)
    assert not originally_passed or improved_passed
    if toxic_recall == PROB_MAX:
        assert improved_passed == (high >= target)


@given(efficacy=probabilities, safety=probabilities, uncertainty=probabilities)
def test_probability_json_round_trip(efficacy: float, safety: float, uncertainty: float) -> None:
    """Serialisation must preserve the exact binary value of each public probability."""
    prediction = PredictionResponse.model_validate(
        {
            "request": {"smiles": "CCO", "disease_key": "malaria_pf"},
            "canonical_smiles": "CCO",
            "inchikey": "LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
            "efficacy_probability": efficacy,
            "safety_probability": safety,
            "efficacy_uncertainty": uncertainty,
            "applicability_in_domain": True,
            "applicability_distance": 0,
            "production": {
                "timing": "monitor",
                "relative_scale": "low",
                "rule_id": "PR-03",
                "rationale": "Fixture",
            },
            "model_version": "0.1.0",
            "engine_version": "0.1.0",
            "predicted_at": datetime(2025, 1, 1, tzinfo=timezone.utc),
        }
    )
    restored = PredictionResponse.model_validate_json(prediction.model_dump_json())
    restored_bytes = struct.pack(
        ">ddd",
        restored.efficacy_probability,
        restored.safety_probability,
        restored.efficacy_uncertainty,
    )
    assert restored_bytes == struct.pack(">ddd", efficacy, safety, uncertainty)


@given(values=st.lists(probabilities, min_size=9, max_size=9))
def test_evaluation_json_round_trip(values: list[float]) -> None:
    """Persisted validation metrics must preserve each distinct probability independently."""
    fields = (
        "roc_auc",
        "pr_auc",
        "accuracy",
        "precision",
        "recall",
        "f1",
        "toxic_class_recall",
        "brier_score",
        "expected_calibration_error",
    )
    result = EvaluationResult.model_validate(
        {
            **dict(zip(fields, values, strict=True)),
            "model_family": "fixture",
            "feature_set": "joined",
            "split_name": "test",
            "seed": 0,
            "n_samples": 1,
            "n_positive": 1,
            "fit_seconds": 0,
        }
    )
    restored = EvaluationResult.model_validate_json(result.model_dump_json())
    assert [struct.pack(">d", getattr(restored, field)) for field in fields] == [
        struct.pack(">d", value) for value in values
    ]


@given(
    smiles=st.text(
        alphabet=st.characters(codec="utf-8", exclude_characters="\n\r\t"),
        min_size=1,
        max_size=SMILES_MAX_LEN - 2,
    ).filter(lambda text: text == text.strip()),
    disease=st.text(min_size=2, max_size=62).filter(lambda text: text == text.strip()),
    region=st.text(min_size=2, max_size=6).filter(lambda text: text == text.strip()),
    prefix=st.sampled_from(["", " ", "\t"]),
    suffix=st.sampled_from(["", " ", "\n"]),
)
def test_request_normalisation_is_idempotent(
    smiles: str, disease: str, region: str, prefix: str, suffix: str
) -> None:
    """Normalised requests with valid stripped key lengths can safely cross another boundary."""
    once = PredictionRequest(
        smiles=prefix + smiles + suffix,
        disease_key=prefix + disease + suffix,
        region_code=prefix + region + suffix,
    )
    assert once.smiles == smiles
    assert once.disease_key == (disease.upper() if disease.isupper() else disease)
    assert once.region_code == (region.upper() if region.isupper() else region)
    assert PredictionRequest.model_validate(once.model_dump()) == once


@pytest.mark.xfail(
    strict=True, raises=ValidationError, reason="Key length is checked before trimming"
)
@pytest.mark.parametrize("field", ["disease_key", "region_code"])
def test_short_trimmed_key_cannot_break_idempotence(field: str) -> None:
    """Any accepted request should remain valid when it crosses the same boundary again."""
    try:
        once = PredictionRequest.model_validate({"smiles": "C", "disease_key": "pf", field: " X "})
    except ValidationError as exc:
        assert [error["loc"] for error in exc.errors()] == [(field,)]
        return
    assert PredictionRequest.model_validate(once.model_dump()) == once
