"""Exercise the pipeline using tiny inputs, isolated plugins and disk checkpoints."""

from __future__ import annotations

import json
import logging
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from threading import Barrier
from typing import Any

import numpy as np
import pandas as pd
import pytest
import requests

from dse.features.descriptors import FeatureMatrix
from dse.pipeline import STAGES, Pipeline, Registry, StudyConfig
from dse.pipeline.registry import default_registry
from dse.pipeline.runner import FeaturedData
from dse.splits.grouped import InfeasibleGroupingError
from dse.splits.scaffold import SplitResult

pytestmark = pytest.mark.integration


class _Classifier:
    classes_ = np.array([1, 0])

    def __init__(self, invert: bool) -> None:
        self.invert = invert

    def fit(self, features: np.ndarray, labels: np.ndarray) -> None:
        assert len(features) == len(labels) == 2

    def predict_proba(self, features: np.ndarray) -> np.ndarray:
        scores = 1 - features[:, 0] if self.invert else features[:, 0]
        return np.column_stack((scores, 1 - scores))


@pytest.fixture
def study() -> tuple[StudyConfig, Registry, Any, list[str]]:
    registry = Registry()
    calls: list[str] = []

    @registry.register("source", "local")
    def source(organism: str, params: dict[str, Any]) -> pd.DataFrame:
        assert organism == "Example organism"
        assert params == {"dataset": "toy"}
        calls.append("ingest")
        return pd.DataFrame(
            {
                "input": ["0", "1", "0", "1", "0", "1", "invalid"],
                "label": [0, 1, 0, 1, 0, 1, 0],
                "group": ["a", "a", "b", "b", "c", None, None],
            }
        )

    def cleaner(frame: pd.DataFrame, name: str, settings: Any) -> tuple[pd.DataFrame, dict]:
        assert name == "example"
        assert settings.activity_threshold == 7
        calls.append("clean")
        clean = frame.rename(columns={"input": "canonical_smiles", "label": "activity_label"})
        return clean, {"input_rows": len(frame)}

    @registry.register("featuriser", "toy")
    def features(smiles: list[str], params: dict[str, Any]) -> FeatureMatrix:
        calls.append("featurise")
        failed = tuple(i for i, text in enumerate(smiles) if text == "invalid")
        matrix = np.array([[float(text)] for text in smiles if text != "invalid"])
        return FeatureMatrix(matrix, ("input",), failed, {})

    @registry.register("splitter", "held_out")
    @registry.register("splitter", "diagnostic")
    def splitter(frame: pd.DataFrame, fractions: tuple, seed: int, params: dict) -> SplitResult:
        calls.append("split")
        assert frame["activity_label"].tolist() == [0, 1, 0, 1, 0, 1]
        return SplitResult(
            np.array([0, 1]), np.array([2, 3]), np.array([4, 5]), "random", seed, 0, -1
        )

    @registry.register("splitter", "failed_group")
    def infeasible(*args: Any) -> SplitResult:
        raise InfeasibleGroupingError("Synthetic grouping cannot be partitioned")

    @registry.register("model", "toy_model")
    @registry.register("model", "second_model")
    def model(params: dict[str, Any]) -> _Classifier:
        calls.append("train")
        return _Classifier(params.get("invert", False))

    @registry.register("metric", "accuracy")
    def score(labels: tuple, scores: tuple, *, threshold: float = 0.5) -> float:
        calls.append("evaluate")
        return float(np.mean(np.asarray(labels) == (np.asarray(scores) >= threshold)))

    config = StudyConfig.model_validate(
        {
            "name": "example",
            "organism": "Example organism",
            "source": {"name": "local", "params": {"dataset": "toy"}},
            "cleaning": {"activity_threshold": 7},
            "features": {"name": "toy"},
            "splits": [
                {"name": "held_out", "role": "reported"},
                {"name": "diagnostic", "role": "leakage_reference"},
                {"name": "failed_group", "role": "appendix"},
            ],
            "models": [
                {"name": "second_model", "params": {"invert": True}},
                {"name": "toy_model"},
            ],
            "evaluation": {
                "metrics": [{"name": "accuracy"}],
                "thresholds": [0.5, 0.75],
                "threshold_metrics": [{"name": "accuracy"}],
                "bootstrap": {"n": 25, "group_column": "group"},
            },
        },
        context={"registry": registry},
    )
    return config, registry, cleaner, calls


def test_full_study_provenance_and_reporting(
    study: tuple, tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    config, registry, cleaner, calls = study
    with caplog.at_level(logging.INFO, logger="dse.pipeline.runner"):
        result = Pipeline(config, registry, cache_dir=tmp_path, cleaner=cleaner).run()
    assert caplog.records[0].message == "Study example plan: " + ", ".join(
        f"{stage} (run)" for stage in STAGES
    )
    assert list(dict.fromkeys(calls)) == list(STAGES)
    assert tuple(result.stages) == tuple(result.outputs) == STAGES
    counts_by_stage = [(0, 7), (7, 7), (7, 6), (6, 12), (8, 8), (8, 8)]
    for stage, counts in zip(STAGES, counts_by_stage, strict=True):
        record = result.stages[stage]
        assert record.stage == stage
        assert record.elapsed_seconds >= 0
        assert (record.rows_in, record.rows_out) == counts
        assert len(record.config_hash) == 64
        assert record.path.is_file()
        assert not record.cached
    evaluation = result.evaluation
    assert evaluation is not None
    ranked = evaluation.rank("held_out", "accuracy")
    assert [row.model for row in ranked] == ["toy_model", "second_model"]
    assert ranked[0].metrics == {"accuracy": 1.0}
    assert ranked[0].thresholds[0.75] == {"accuracy": 1.0}
    assert ranked[0].intervals["accuracy"]["n_clusters"] == 2
    assert (None, "diagnostic") in evaluation.scores
    assert "cannot be partitioned" in evaluation.skipped[None, "failed_group"]
    for protocol in ("diagnostic", "failed_group"):
        with pytest.raises(ValueError, match="requires a reported protocol"):
            evaluation.rank(protocol, "accuracy")
    with pytest.raises(ValueError, match="Unknown split protocol"):
        evaluation.rank("missing", "accuracy")
    with pytest.raises(ValueError, match="Unknown ranking metric"):
        evaluation.rank("held_out", "missing")
    with pytest.raises(ValueError, match="No scores"):
        evaluation.rank("held_out", "accuracy", regime="missing")


def test_resume_in_a_new_pipeline_matches_a_single_run(study: tuple, tmp_path: Path) -> None:
    config, registry, cleaner, calls = study
    cache_dir = tmp_path / "resume"
    first = Pipeline(config, registry, cache_dir=cache_dir, cleaner=cleaner)
    with pytest.raises(ValueError, match=r"Missing prerequisite checkpoints.*ingest, clean"):
        first.run(stages=["featurise"])
    assert calls == []
    first.run(stages=["clean", "ingest"])
    second = Pipeline(
        StudyConfig.model_validate_json(config.model_dump_json(), context={"registry": registry}),
        registry,
        cache_dir=cache_dir,
        cleaner=cleaner,
    )
    resumed = second.run(stages=["featurise"])
    assert resumed.evaluation is None
    assert resumed.stages["ingest"].cached
    assert resumed.stages["clean"].cached
    assert not resumed.stages["featurise"].cached
    assert calls == ["ingest", "clean", "featurise"]

    single = Pipeline(config, registry, cache_dir=tmp_path / "single", cleaner=cleaner).run(
        stages=["ingest", "clean", "featurise"]
    )
    assert single.stages["featurise"].config_hash == resumed.stages["featurise"].config_hash
    actual: FeaturedData = resumed.outputs["featurise"]
    expected: FeaturedData = single.outputs["featurise"]
    pd.testing.assert_frame_equal(actual.frames[None], expected.frames[None])
    np.testing.assert_array_equal(actual.features[None].matrix, expected.features[None].matrix)
    assert actual.features[None].failed_indices == expected.features[None].failed_indices == (6,)


def test_model_change_reuses_upstream_checkpoints(study: tuple, tmp_path: Path) -> None:
    config, registry, cleaner, calls = study
    original = Pipeline(config, registry, cache_dir=tmp_path, cleaner=cleaner).run()
    data = config.model_dump(mode="json")
    data["models"][0]["params"]["invert"] = False
    changed = StudyConfig.model_validate(data, context={"registry": registry})
    calls.clear()
    revised = Pipeline(changed, registry, cache_dir=tmp_path, cleaner=cleaner).run()
    assert set(calls) == {"train", "evaluate"}
    for stage in STAGES[:4]:
        assert revised.stages[stage].cached
        assert revised.stages[stage].config_hash == original.stages[stage].config_hash
    assert revised.stages["train"].config_hash != original.stages["train"].config_hash
    assert revised.stages["evaluate"].config_hash != original.stages["evaluate"].config_hash


def test_reporting_role_change_reuses_training(study: tuple, tmp_path: Path) -> None:
    config, registry, cleaner, calls = study
    Pipeline(config, registry, cache_dir=tmp_path, cleaner=cleaner).run()
    data = config.model_dump(mode="json")
    data["splits"][0]["role"] = "appendix"
    changed = StudyConfig.model_validate(data, context={"registry": registry})
    calls.clear()

    pipeline = Pipeline(changed, registry, cache_dir=tmp_path, cleaner=cleaner)
    result = pipeline.run(stages=["evaluate"])
    assert set(calls) == {"evaluate"}
    assert result.stages["train"].cached
    assert result.evaluation is not None
    with pytest.raises(ValueError, match="requires a reported protocol"):
        result.evaluation.rank("held_out", "accuracy")


def test_stage_failure_preserves_completed_checkpoints(study: tuple, tmp_path: Path) -> None:
    config, registry, cleaner, calls = study
    fail = True

    def flaky_cleaner(*args: Any) -> tuple[pd.DataFrame, dict]:
        if fail:
            raise RuntimeError("injected cleaning failure")
        return cleaner(*args)

    pipeline = Pipeline(config, registry, cache_dir=tmp_path, cleaner=flaky_cleaner)
    with pytest.raises(RuntimeError, match="injected cleaning failure"):
        pipeline.run()
    assert len(list(tmp_path.glob("*.joblib"))) == 1
    fail = False
    recovered = pipeline.run(stages=["clean"])
    assert recovered.stages["ingest"].cached
    assert not recovered.stages["clean"].cached
    assert calls == ["ingest", "clean"]


def test_concurrent_runs_return_the_same_published_source(study: tuple, tmp_path: Path) -> None:
    config, registry, cleaner, _ = study
    ready = Barrier(2, timeout=15)

    @registry.register("source", "race")
    def source(*args: Any) -> pd.DataFrame:
        return pd.DataFrame({"snapshot": [ready.wait()]})

    data = config.model_dump(mode="json")
    data["source"] = {"name": "race"}
    changed = StudyConfig.model_validate(data, context={"registry": registry})
    first = Pipeline(changed, registry, cache_dir=tmp_path, cleaner=cleaner)
    second = Pipeline(changed, registry, cache_dir=tmp_path, cleaner=cleaner)
    with ThreadPoolExecutor(max_workers=2) as pool:
        left = pool.submit(first.run, stages=["ingest"])
        right = pool.submit(second.run, stages=["ingest"])
        results = [left.result(), right.result()]
    assert sorted(result.stages["ingest"].cached for result in results) == [False, True]
    pd.testing.assert_frame_equal(results[0].outputs["ingest"], results[1].outputs["ingest"])


def test_wrapped_source_keeps_document_provenance_and_regimes_separate(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def get(session: requests.Session, url: str, **kwargs: Any) -> requests.Response:
        assert kwargs["params"]["target_organism"] == "Example organism"
        response = requests.Response()
        response.status_code = 200
        response.url = url
        records = [
            ("CHEMBL101", "CHEMBL301", "nM"),
            (None, "CHEMBL302", "nM"),
            ("CHEMBL102", "CHEMBL302", None),
            (None, None, None),
            ("CHEMBL102", "CHEMBL303", "%"),
        ]
        response._content = json.dumps(
            {
                "activities": [
                    {
                        "activity_id": i,
                        "molecule_chembl_id": "CHEMBL200",
                        "target_organism": "Example organism",
                        "document_chembl_id": document,
                        "assay_chembl_id": assay,
                        "standard_units": unit,
                    }
                    for i, (document, assay, unit) in enumerate(records, start=1)
                ]
            }
        ).encode()
        for hook in session.hooks["response"]:
            hook(response)
        return response

    def cleaner(frame: pd.DataFrame, *args: Any) -> tuple[pd.DataFrame, dict]:
        return frame, {"input_rows": len(frame)}

    monkeypatch.setattr(requests.Session, "get", get)
    config = StudyConfig.model_validate(
        {
            "name": "example",
            "organism": "Example organism",
            "source": {"name": "chembl", "params": {"standard_types": ["IC50"]}},
            "cleaning": {
                "activity_threshold": 7,
                "units": ["nM"],
                "regimes": {
                    "document_ids": ["CHEMBL101"],
                    "assay_ids": ["CHEMBL302"],
                    "include": ["curated", "screen"],
                },
            },
            "features": {"name": "ecfp_counts_rdkit"},
            "splits": [{"name": "random", "role": "reported"}],
            "models": [{"name": "dummy"}],
            "evaluation": {"metrics": [{"name": "average_precision"}]},
        }
    )
    result = Pipeline(config, cache_dir=tmp_path, cleaner=cleaner).run(stages=["ingest", "clean"])
    cleaned = result.outputs["clean"]
    assert result.stages["ingest"].rows_out == 5
    assert cleaned.frames["screen"]["source_record_id"].tolist() == ["1", "2"]
    assert cleaned.frames["curated"]["source_record_id"].tolist() == ["3"]
    assert cleaned.excluded_units == cleaned.excluded_regimes == 1


@pytest.mark.parametrize("name", ["dummy", "random_forest", "xgboost", "lightgbm"])
def test_bundled_model_factories_construct_distinct_estimators(name: str) -> None:
    if name in {"xgboost", "lightgbm"}:
        pytest.importorskip(name, reason=f"{name} is an optional model engine for this check")
    factory = default_registry.get("model", name)
    assert factory({}) is not factory({})


def test_bundled_splits_and_features_use_existing_engines() -> None:
    pytest.importorskip("rdkit", reason="Bundled featuriser and scaffold split require RDKit")
    frame = pd.DataFrame(
        {
            "canonical_smiles": ["c1ccccc1", "c1ccncc1", "C1CCCCC1", "CCC", "CCN", "CCO"],
            "activity_label": [0, 1, 0, 1, 0, 1],
            "primary_assay_id": ["a", "a", "b", "b", "c", "c"],
        }
    )
    feature = default_registry.get("featuriser", "ecfp_counts_rdkit")
    block = feature(frame["canonical_smiles"].tolist(), {"bits": 32, "radius": 2})
    assert block.matrix.shape[0] == len(frame)
    assert len(block.column_names) > 32

    for name in default_registry.available("splitter"):
        partition = default_registry.get("splitter", name)(frame, (0.5, 0.25, 0.25), 42, {})
        assert sum(partition.sizes) == len(frame)
        assert partition.strategy == name
    metric = default_registry.get("metric", "average_precision")
    assert metric([0, 1], [0.1, 0.9]) == 1.0


def test_default_cleaner_obeys_config_in_source_defined_regimes(tmp_path: Path) -> None:
    pytest.importorskip("rdkit", reason="Standardizing molecules requires RDKit")
    registry = Registry()

    @registry.register("source", "local")
    def source(*args: Any) -> pd.DataFrame:
        return pd.DataFrame(
            {
                "molecule_id": ["M1", "M1"],
                "smiles": ["CC(=O)Oc1ccccc1C(=O)O"] * 2,
                "assay_id": ["A1", "A2"],
                "standard_type": ["IC50", "IC50"],
                "standard_relation": ["=", ">"],
                "standard_value": [10.0, 1000.0],
                "standard_units": ["nM", "nM"],
                "pchembl_value": [np.nan, np.nan],
                "cohort": ["early", "late"],
            }
        )

    registry.register("featuriser", "toy")(lambda *_: None)
    registry.register("splitter", "toy")(lambda *_: None)
    registry.register("model", "toy")(lambda *_: None)
    registry.register("metric", "toy")(lambda *_: None)
    config = StudyConfig.model_validate(
        {
            "name": "example",
            "organism": "Example organism",
            "source": {"name": "local"},
            "cleaning": {
                "activity_threshold": 7,
                "regimes": {"column": "cohort", "include": ["early", "late"]},
            },
            "features": {"name": "toy"},
            "splits": [{"name": "toy", "role": "reported"}],
            "models": [{"name": "toy"}],
            "evaluation": {"metrics": [{"name": "toy"}]},
        },
        context={"registry": registry},
    )
    cleaned = Pipeline(config, registry, cache_dir=tmp_path).run(stages=["ingest", "clean"])
    data = cleaned.outputs["clean"]
    assert data.frames["early"]["activity_label"].tolist() == [1]
    assert data.frames["late"]["activity_label"].tolist() == [0]
    assert data.reports["early"].rows_out == data.reports["late"].rows_out == 1


def test_invalid_plan_and_single_class_fold(study: tuple, tmp_path: Path) -> None:
    config, registry, cleaner, _ = study

    @registry.register("splitter", "single_class")
    def single_class(*args: Any) -> SplitResult:
        return SplitResult(
            np.array([0, 1]), np.array([3, 5]), np.array([2, 4]), "random", 42, 0, -1
        )

    data = config.model_dump(mode="json")
    data["splits"] = [{"name": "single_class", "role": "reported"}]
    changed = StudyConfig.model_validate(data, context={"registry": registry})
    pipeline = Pipeline(changed, registry, cache_dir=tmp_path, cleaner=cleaner)
    assert pipeline.run(stages=[]).stages == {}
    with pytest.raises(ValueError, match="Unknown stages"):
        pipeline.run(stages=["missing"])
    result = pipeline.run()
    assert result.stages["train"].rows_out == result.stages["evaluate"].rows_out == 0
    assert result.evaluation is not None
    with pytest.raises(ValueError, match="folds must each contain both classes"):
        result.evaluation.rank("single_class", "accuracy")
