"""Check declared limits independently of the pipeline and optional ML packages."""

from __future__ import annotations

from datetime import datetime, timezone
from hashlib import sha256

import pandas as pd
import pandera.pandas as pa
import pytest
from pydantic import BaseModel, ValidationError

from dse.contracts.schemas import (
    DEFAULT_ACTIVITY_THRESHOLD,
    EPI_YEAR_MAX,
    EPI_YEAR_MIN,
    MW_MAX,
    MW_MIN,
    PCHEMBL_MAX,
    PCHEMBL_MIN,
    PREVALENCE_MAX,
    PREVALENCE_MIN,
    PROB_MAX,
    PROB_MIN,
    RESISTANCE_MAX,
    RESISTANCE_MIN,
    SMILES_MAX_LEN,
    ActivityLabel,
    CleanBioactivitySchema,
    CleaningReport,
    DatasetManifest,
    EpidemiologySchema,
    EvaluationResult,
    JoinedDatasetSchema,
    ModelCard,
    PredictionRequest,
    PredictionResponse,
    RawBioactivitySchema,
)

pytestmark = pytest.mark.boundary

STAMP = datetime(2025, 1, 1, tzinfo=timezone.utc)
DIGEST = sha256(b"fixture").hexdigest()
YEAR_MIDPOINT = (EPI_YEAR_MIN + EPI_YEAR_MAX) // 2
PROBABILITY_MIDPOINT = (PROB_MIN + PROB_MAX) / 2
REQUEST = {"smiles": "CCO", "disease_key": "malaria_pf"}
RESPONSE = {
    "request": REQUEST,
    "canonical_smiles": "CCO",
    "inchikey": "LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
    "efficacy_probability": PROB_MIN,
    "safety_probability": PROB_MAX,
    "efficacy_uncertainty": PROB_MIN,
    "applicability_in_domain": True,
    "applicability_distance": 0.0,
    "production": {
        "timing": "monitor",
        "relative_scale": "low",
        "rule_id": "PR-03",
        "rationale": "Fixture",
    },
    "model_version": "0.1.0",
    "engine_version": "0.1.0",
    "predicted_at": STAMP,
}
CLEANING = {"rows_in": 10, "rows_out": 0}
MANIFEST = {
    "dataset_id": "fixture",
    "version": "1.0.0",
    "source_name": "Fixture",
    "source_url": "https://example.org",
    "licence": "MIT",
    "retrieved_at": STAMP,
    "row_count": 0,
    "column_count": 0,
    "sha256": DIGEST,
}
METRICS = (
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
EVALUATION = {
    **dict.fromkeys(METRICS, PROBABILITY_MIDPOINT),
    "model_family": "fixture",
    "feature_set": "joined",
    "split_name": "test",
    "seed": 5,
    "n_samples": 10,
    "n_positive": 0,
    "fit_seconds": 0.0,
}
CARD = {
    "model_name": "fixture",
    "model_version": "0.1.0",
    "created_at": STAMP,
    "trained_on": [MANIFEST],
    "feature_names": ["feature"],
    "hyperparameters": {},
    "split_strategy": "scaffold",
    "seeds": [5],
    "results": [EVALUATION],
    "intended_use": "Research",
    "out_of_scope_use": "Clinical",
    "known_limitations": [],
}
CLEANING_COUNTERS = (
    "rows_in",
    "rows_out",
    "dropped_unparseable_smiles",
    "dropped_missing_potency",
    "dropped_out_of_range",
    "dropped_outside_mw_window",
    "dropped_censored_relation",
    "merged_duplicates",
    "discarded_conflicting_duplicates",
)


def five_points(
    lower: int | float, nominal: int | float, upper: int | float
) -> tuple[tuple[int | float, bool], ...]:
    """Distinguish inclusive limits from either off-by-one rejection."""
    return ((lower - 1, False), (lower, True), (nominal, True), (upper, True), (upper + 1, False))


def assert_field(
    model: type[BaseModel],
    payload: dict[str, object],
    field: str,
    value: object,
    accepted: bool,
    expected: object,
) -> None:
    """Guard against a passing negative test caused by an invalid sibling field."""
    data = {**payload, field: value}
    if accepted:
        assert getattr(model.model_validate(data), field) == expected
    else:
        with pytest.raises(ValidationError) as exc:
            model.model_validate(data)
        assert [error["loc"] for error in exc.value.errors()] == [(field,)]


@pytest.mark.parametrize(
    ("model", "payload", "field", "value", "accepted"),
    [
        (model, payload, field, value, accepted)
        for model, payload, fields, lower, nominal, upper in (
            (PredictionRequest, REQUEST, ("year",), EPI_YEAR_MIN, YEAR_MIDPOINT, EPI_YEAR_MAX),
            (
                PredictionResponse,
                RESPONSE,
                ("efficacy_probability", "safety_probability", "efficacy_uncertainty"),
                PROB_MIN,
                PROBABILITY_MIDPOINT,
                PROB_MAX,
            ),
            (EvaluationResult, EVALUATION, METRICS, PROB_MIN, PROBABILITY_MIDPOINT, PROB_MAX),
        )
        for field in fields
        for value, accepted in five_points(lower, nominal, upper)
    ],
)
def test_two_sided_scalar_bounds(
    model: type[BaseModel],
    payload: dict[str, object],
    field: str,
    value: int | float,
    accepted: bool,
) -> None:
    """Detect accidental widening or narrowing of published scalar limits."""
    assert_field(model, payload, field, value, accepted, value)


@pytest.mark.parametrize(
    ("model", "payload", "field", "minimum"),
    [
        *((CleaningReport, CLEANING, field, 0) for field in CLEANING_COUNTERS),
        *((DatasetManifest, MANIFEST, field, 0) for field in ("row_count", "column_count")),
        (PredictionResponse, RESPONSE, "applicability_distance", 0.0),
        (EvaluationResult, EVALUATION, "n_samples", 1),
        (EvaluationResult, EVALUATION, "n_positive", 0),
        (EvaluationResult, EVALUATION, "fit_seconds", 0.0),
    ],
)
@pytest.mark.parametrize("offset", [-1, 0, 1])
def test_lower_only_bounds(
    model: type[BaseModel],
    payload: dict[str, object],
    field: str,
    minimum: int | float,
    offset: int,
) -> None:
    """Use three points when the field declares only a lower bound."""
    value = minimum + offset
    assert_field(model, payload, field, value, offset >= 0, value)


@pytest.mark.parametrize(
    ("model", "payload", "field", "limit_field"),
    [
        (CleaningReport, CLEANING, "rows_out", "rows_in"),
        (EvaluationResult, EVALUATION, "n_positive", "n_samples"),
    ],
)
@pytest.mark.parametrize("offset", [-1, 0, 1])
def test_dependent_upper_bound(
    model: type[BaseModel], payload: dict[str, object], field: str, limit_field: str, offset: int
) -> None:
    """A report cannot count more retained or positive rows than it processed."""
    limit = int(str(payload[limit_field]))
    data = {**payload, field: limit + offset}
    if offset <= 0:
        assert getattr(model.model_validate(data), field) == limit + offset
    else:
        with pytest.raises(ValidationError) as exc:
            model.model_validate(data)
        assert len(exc.value.errors()) == 1
        error = exc.value.errors()[0]
        assert error["loc"] == ()
        assert f"{field} cannot exceed {limit_field}" in error["msg"]


@pytest.mark.parametrize(
    ("field", "lower", "upper"),
    [("smiles", 1, SMILES_MAX_LEN), ("disease_key", 2, 64), ("region_code", 2, 8)],
)
@pytest.mark.parametrize("point", range(5))
def test_request_lengths(field: str, lower: int, upper: int, point: int) -> None:
    """Check both inclusive length limits using characters accepted by all three fields."""
    size, accepted = five_points(lower, (lower + upper) // 2, upper)[point]
    value = "C" * int(size)
    assert_field(PredictionRequest, REQUEST, field, value, accepted, value)


@pytest.mark.parametrize("field", ["smiles", "disease_key", "region_code"])
@pytest.mark.parametrize(
    ("value", "accepted_fields", "normalised"),
    [
        ("", (), ""),
        ("\n\t ", ("disease_key", "region_code"), ""),
        ("A\nB", ("disease_key", "region_code"), "A\nB"),
        (" A\tB ", ("disease_key", "region_code"), "A\tB"),
        ("éλ", ("smiles", "disease_key", "region_code"), "éλ"),
    ],
)
def test_request_text_partitions(
    field: str, value: str, accepted_fields: tuple[str, ...], normalised: str
) -> None:
    """Lock down the current whitespace and character handling at the API boundary."""
    assert_field(PredictionRequest, REQUEST, field, value, field in accepted_fields, normalised)


@pytest.mark.parametrize(
    ("value", "accepted"),
    [
        ("", False),
        (" " * len(DIGEST), False),
        (DIGEST[:-1], False),
        (DIGEST, True),
        (DIGEST.upper(), True),
        (DIGEST + "a", False),
        ("\n" + DIGEST[1:], False),
        ("\t" + DIGEST[1:], False),
        ("é" + DIGEST[1:], False),
    ],
)
def test_digest_partitions(value: str, accepted: bool) -> None:
    """A manifest checksum must be precisely one normalised SHA-256 digest."""
    assert_field(DatasetManifest, MANIFEST, "sha256", value, accepted, DIGEST)


@pytest.mark.parametrize(
    ("model", "payload", "field"),
    [
        *(
            (PredictionResponse, RESPONSE, field)
            for field in (
                "canonical_smiles",
                "inchikey",
                "model_version",
                "engine_version",
                "disclaimer",
            )
        ),
        *(
            (DatasetManifest, MANIFEST, field)
            for field in (
                "dataset_id",
                "version",
                "source_name",
                "source_url",
                "source_version",
                "licence",
                "produced_by_commit",
            )
        ),
        (EvaluationResult, EVALUATION, "model_family"),
        *(
            (ModelCard, CARD, field)
            for field in (
                "model_name",
                "model_version",
                "split_strategy",
                "intended_use",
                "out_of_scope_use",
                "licence",
            )
        ),
    ],
)
@pytest.mark.parametrize("value", ["", "   ", "A\nB\tC", "éλ"])
def test_unconstrained_text_is_preserved(
    model: type[BaseModel], payload: dict[str, object], field: str, value: str
) -> None:
    """Detect accidental application of request normalisation to free-form metadata."""
    assert_field(model, payload, field, value, True, value)


@pytest.mark.parametrize(
    ("field", "partitions"),
    [
        ("feature_set", ("chemistry_only", "joined", "epidemiology_only")),
        ("split_name", ("train", "validation", "test")),
    ],
)
def test_evaluation_literal_partitions(field: str, partitions: tuple[str, ...]) -> None:
    """Metrics for an unknown feature set or fold cannot enter a model card."""
    for value in partitions:
        assert_field(EvaluationResult, EVALUATION, field, value, True, value)
    for value in ("", "  ", "test\n", "test\t", "éλ"):
        assert_field(EvaluationResult, EVALUATION, field, value, False, None)


@pytest.mark.parametrize("splits", [(), ("validation",), ("test",), ("train", "test")])
def test_model_card_requires_held_out_result(splits: tuple[str, ...]) -> None:
    """An exported card must disclose held-out performance even if training metrics exist."""
    data = {**CARD, "results": [{**EVALUATION, "split_name": split} for split in splits]}
    if "test" in splits:
        card = ModelCard.model_validate(data)
        assert tuple(result.split_name for result in card.results) == splits
    else:
        with pytest.raises(ValidationError) as exc:
            ModelCard.model_validate(data)
        assert [error["loc"] for error in exc.value.errors()] == [()]
        assert "test-split result" in exc.value.errors()[0]["msg"]


@pytest.mark.parametrize(
    ("model", "field", "lower", "nominal", "upper"),
    [
        *(
            (model, "pchembl_value", PCHEMBL_MIN, DEFAULT_ACTIVITY_THRESHOLD, PCHEMBL_MAX)
            for model in (RawBioactivitySchema, CleanBioactivitySchema)
        ),
        (
            EpidemiologySchema,
            "prevalence_per_1000",
            PREVALENCE_MIN,
            (PREVALENCE_MIN + PREVALENCE_MAX) / 2,
            PREVALENCE_MAX,
        ),
        (
            EpidemiologySchema,
            "resistance_fraction",
            RESISTANCE_MIN,
            (RESISTANCE_MIN + RESISTANCE_MAX) / 2,
            RESISTANCE_MAX,
        ),
        *(
            (model, "year", EPI_YEAR_MIN, YEAR_MIDPOINT, EPI_YEAR_MAX)
            for model in (EpidemiologySchema, JoinedDatasetSchema)
        ),
    ],
)
@pytest.mark.parametrize("point", range(5))
def test_tabular_numeric_bounds(
    model: type[pa.DataFrameModel],
    field: str,
    lower: int | float,
    nominal: int | float,
    upper: int | float,
    point: int,
) -> None:
    """Exercise each real Pandera column independently of fixture defaults."""
    value, accepted = five_points(lower, nominal, upper)[point]
    schema = pa.DataFrameSchema({field: model.to_schema().columns[field]}, coerce=True)
    data = pd.DataFrame({field: [value]})
    if accepted:
        assert schema.validate(data).loc[0, field] == value
    else:
        with pytest.raises(pa.errors.SchemaErrors) as exc:
            schema.validate(data, lazy=True)
        assert set(exc.value.failure_cases["column"]) == {field}


@pytest.mark.parametrize("point", range(5))
def test_cleaning_molecular_weight_window(point: int, monkeypatch: pytest.MonkeyPatch) -> None:
    """Supply exact fabricated masses to exercise the real filter without RDKit rounding."""
    from dse.ingest import clean

    weight, accepted = five_points(MW_MIN, (MW_MIN + MW_MAX) / 2, MW_MAX)[point]

    def molecule(smiles: str, *, strip_salts: bool) -> tuple[str, str, float]:
        return smiles, "LFQSCWFLJHTTHZ-UHFFFAOYSA-N", weight

    monkeypatch.setattr(clean, "standardise_molecule", molecule)
    raw = pd.DataFrame(
        {
            "smiles": ["CCO"],
            "standard_relation": ["="],
            "molecule_id": ["fixture"],
            "pchembl_value": [DEFAULT_ACTIVITY_THRESHOLD],
        }
    )
    frame, report = clean.clean_bioactivity(raw, disease_key="malaria_pf")
    assert len(frame) == report.rows_out == int(accepted)
    assert report.dropped_outside_mw_window == int(not accepted)
    assert report.dropped_unparseable_smiles == 0


@pytest.mark.parametrize(
    ("offset", "label"),
    [(-1, ActivityLabel.INACTIVE), (0, ActivityLabel.ACTIVE), (1, ActivityLabel.ACTIVE)],
)
def test_cleaning_activity_threshold(
    offset: int, label: ActivityLabel, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Detect a label inversion or exclusive comparison at the activity threshold."""
    from dse.ingest import clean

    def molecule(smiles: str, *, strip_salts: bool) -> tuple[str, str, float]:
        return smiles, "LFQSCWFLJHTTHZ-UHFFFAOYSA-N", (MW_MIN + MW_MAX) / 2

    monkeypatch.setattr(clean, "standardise_molecule", molecule)
    raw = pd.DataFrame(
        {
            "smiles": ["CCO"],
            "standard_relation": ["="],
            "molecule_id": ["fixture"],
            "pchembl_value": [DEFAULT_ACTIVITY_THRESHOLD + offset],
        }
    )
    frame, report = clean.clean_bioactivity(raw, disease_key="malaria_pf")
    assert report.rows_out == 1
    assert frame["activity_label"].tolist() == [label.value]
