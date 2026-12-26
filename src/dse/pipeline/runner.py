"""Execute, checkpoint and resume the stages of a configured study."""

from __future__ import annotations

import hashlib
import json
import logging
import os
import tempfile
from collections.abc import Callable, Iterable
from dataclasses import dataclass, replace
from functools import partial
from pathlib import Path
from time import perf_counter
from typing import TYPE_CHECKING, Any, Literal

import joblib
import numpy as np
import numpy.typing as npt
import pandas as pd

from dse.pipeline.config import CleaningSettings, MetricConfig, SplitRole, StudyConfig
from dse.pipeline.registry import Registry, default_registry

if TYPE_CHECKING:
    from dse.features.descriptors import FeatureMatrix
    from dse.splits.scaffold import SplitResult

logger = logging.getLogger(__name__)
Stage = Literal["ingest", "clean", "featurise", "split", "train", "evaluate"]
STAGES: tuple[Stage, ...] = ("ingest", "clean", "featurise", "split", "train", "evaluate")
_CACHE_VERSION = 1
_Partition = tuple[str | None, str]
Cleaner = Callable[[pd.DataFrame, str, CleaningSettings], tuple[pd.DataFrame, Any]]


@dataclass(frozen=True)
class StageRecord:
    """A checkpoint's provenance, including whether this run reused it.

    Split output counts fold memberships across protocols. Train counts
    training rows used and test predictions made across fits. Evaluate counts
    the test predictions received and scored. Other counts are table rows.
    """

    stage: Stage
    config_hash: str
    elapsed_seconds: float
    rows_in: int
    rows_out: int
    path: Path
    cached: bool = False


@dataclass(frozen=True)
class CleanedData:
    """Clean tables and cleaning reports keyed by regime (None for unpartitioned data)."""

    frames: dict[str | None, pd.DataFrame]
    reports: dict[str | None, Any]
    excluded_units: int
    excluded_regimes: int


@dataclass(frozen=True)
class FeaturedData:
    """Retained rows and their corresponding feature matrices, keyed by regime."""

    frames: dict[str | None, pd.DataFrame]
    features: dict[str | None, FeatureMatrix]


@dataclass(frozen=True)
class SplitData:
    """Fold indices and diagnostics keyed by (regime, protocol)."""

    partitions: dict[_Partition, SplitResult]
    skipped: dict[_Partition, str]


@dataclass(frozen=True)
class Prediction:
    """Fitted estimator and held-out probabilities indexed by the corresponding SplitData."""

    model: str
    estimator: Any
    labels: tuple[int, ...]
    scores: tuple[float, ...]


@dataclass(frozen=True)
class TrainingData:
    """Held-out predictions and diagnostics for each regime and protocol."""

    predictions: dict[_Partition, list[Prediction]]
    skipped: dict[_Partition, str]


@dataclass(frozen=True)
class ModelScore:
    """One model's scores on a single held-out fold."""

    model: str
    metrics: dict[str, float]
    thresholds: dict[float, dict[str, float]]
    intervals: dict[str, dict[str, Any]]


class IncompleteEvaluationError(RuntimeError):
    """A partial evaluation was about to be reported as if it were whole."""


@dataclass(frozen=True)
class Evaluation:
    """Scores and fold diagnostics, with ranking restricted to reported protocols."""

    roles: dict[str, SplitRole]
    scores: dict[_Partition, list[ModelScore]]
    skipped: dict[_Partition, str]

    def rank(
        self, protocol: str, metric: str, *, regime: str | None = None, descending: bool = True
    ) -> list[ModelScore]:
        """Sort models by a score metric within one reported regime and protocol."""
        if protocol not in self.roles:
            available = sorted(self.roles)
            raise ValueError(f"Unknown split protocol {protocol!r}. Available: {available}")
        if self.roles[protocol] != "reported":
            raise ValueError(
                f"Ranking requires a reported protocol. {protocol!r} is {self.roles[protocol]!r}"
            )
        key = (regime, protocol)
        if key not in self.scores:
            detail = self.skipped.get(key, "check the requested regime")
            raise ValueError(f"No scores for {key!r}: {detail}")
        scores = self.scores[key]
        if metric not in scores[0].metrics:
            raise ValueError(f"Unknown ranking metric {metric!r}: {sorted(scores[0].metrics)}")
        return sorted(scores, key=lambda score: score.metrics[metric], reverse=descending)

    @property
    def complete(self) -> bool:
        """True when every attempted regime and protocol produced scores."""
        return not self.skipped

    def require_complete(self, *, allow: Iterable[_Partition] = ()) -> None:
        """Raise unless every attempted partition scored, naming those that did not.

        ``scores`` is a plain mapping, so a caller that iterates it to build a results
        table silently omits whatever was skipped: the table simply comes out shorter,
        with nothing in it to say a protocol was attempted and failed.  A reader would
        have to count rows against the configuration to notice, and nobody does.

        A publisher should therefore call this before reporting, or pass the partitions
        it knowingly accepts in ``allow``.  An infeasible grouping is often the correct
        answer -- a regime whose compounds share too few assays cannot be split by assay,
        and saying so is a finding -- but it has to be acknowledged in code, not left to
        be inferred from an absence.
        """
        permitted = set(allow)
        unacknowledged = {key: why for key, why in self.skipped.items() if key not in permitted}
        if not unacknowledged:
            return
        detail = "; ".join(
            f"{regime or 'all'}/{protocol}: {why}"
            for (regime, protocol), why in sorted(
                unacknowledged.items(), key=lambda item: (item[0][0] or "", item[0][1])
            )
        )
        attempted = len(self.scores) + len(self.skipped)
        raise IncompleteEvaluationError(
            f"{len(unacknowledged)} of {attempted} attempted partitions produced no scores "
            f"and were not acknowledged: {detail}"
        )

    def summary(self) -> dict[str, Any]:
        """Scores and skips side by side, in one object, for reporting.

        Publishing ``scores`` on its own is what hides a skipped protocol.  This keeps
        the two together so that a report cannot carry the first without the second.
        """
        return {
            "roles": dict(self.roles),
            "scored": {
                f"{regime or 'all'}/{protocol}": [score.model for score in models]
                for (regime, protocol), models in self.scores.items()
            },
            "skipped": {
                f"{regime or 'all'}/{protocol}": why
                for (regime, protocol), why in self.skipped.items()
            },
            "complete": self.complete,
        }


@dataclass(frozen=True)
class StudyResult:
    """Provenance and outputs for stages run or loaded as prerequisites."""

    study: str
    stages: dict[Stage, StageRecord]
    outputs: dict[Stage, Any]

    @property
    def evaluation(self) -> Evaluation | None:
        """Return the evaluation if it was part of this run."""
        evaluation: Evaluation | None = self.outputs.get("evaluate")
        return evaluation


def _clean(frame: pd.DataFrame, study: str, settings: CleaningSettings) -> tuple[pd.DataFrame, Any]:
    from dse.ingest.clean import CensoredHandling, CleaningConfig, clean_bioactivity

    # The legacy config orders the minimum and maximum score before the spread.
    config = CleaningConfig(
        settings.activity_threshold,
        settings.mw_min,
        settings.mw_max,
        0,
        14,
        settings.max_duplicate_spread,
        CensoredHandling.LABEL if settings.recover_censored else CensoredHandling.DROP,
        settings.recover_exact,
        settings.accept_approximate,
        settings.strip_salts,
    )
    return clean_bioactivity(frame, disease_key=study, config=config)


def _bootstrap_clusters(frame: pd.DataFrame, column: str) -> npt.NDArray[np.int64]:
    """Cluster labels for the cluster bootstrap, one per test row.

    The assay-footprint column is a *set*, not a label, so its clusters are the
    connected components of the compound-assay graph -- the same unit the grouped
    split places atomically.  Factorising it instead would make two compounds that
    share one assay but differ in another into separate clusters, and the interval
    would be drawn as though their measurements were independent when the assay ICC
    of 0.466 says they are not.  Any other column is a plain label and is factorised.
    """
    from dse.contracts.assays import ASSAY_SET_COLUMN

    if column == ASSAY_SET_COLUMN:
        from dse.splits.grouped import assay_components

        return assay_components(frame[column])

    groups, _ = pd.factorize(frame[column])
    # Treat rows without a cluster identifier as distinct singletons.
    missing = groups == -1
    groups[missing] = -np.arange(1, int(missing.sum()) + 1)
    return np.asarray(groups, dtype=np.int64)


class Pipeline:
    """Run a study using a private, trusted checkpoint directory.

    Checkpoints use joblib and must come from a trusted writer. Use a different
    source snapshot identifier to fetch a new snapshot of mutable upstream data.
    A custom cleaner must be deterministic for its inputs and have a caller-
    maintained version if its implementation or external dependencies change.
    """

    def __init__(
        self,
        config: StudyConfig,
        registry: Registry = default_registry,
        *,
        cache_dir: str | Path = ".dse-cache",
        cleaner: Cleaner = _clean,
        cleaner_version: str = "1",
    ) -> None:
        self.registry = registry
        self.config = StudyConfig.model_validate_json(
            config.model_dump_json(), context={"registry": registry}
        )
        self.cache_dir = Path(cache_dir).resolve()
        self.cleaner = cleaner
        self.cleaner_version = cleaner_version

    def _hashes(self) -> dict[Stage, str]:
        config = self.config
        source, features = config.source, config.features
        identity = self.registry.identity
        slices: dict[Stage, Any] = {
            "ingest": (
                config.organism,
                source.model_dump(mode="json"),
                identity("source", source.name),
            ),
            "clean": (
                config.name,
                config.cleaning.model_dump(mode="json"),
                self.cleaner.__module__,
                self.cleaner.__qualname__,
                self.cleaner_version,
            ),
            "featurise": (features.model_dump(mode="json"), identity("featuriser", features.name)),
            "split": [
                (split.model_dump(mode="json", exclude={"role"}), identity("splitter", split.name))
                for split in config.splits
            ],
            "train": [
                (model.model_dump(mode="json"), identity("model", model.name))
                for model in config.models
            ],
            "evaluate": (
                [split.role for split in config.splits],
                config.evaluation.model_dump(mode="json"),
                [
                    identity("metric", metric.name)
                    for metric in (*config.evaluation.metrics, *config.evaluation.threshold_metrics)
                ],
            ),
        }
        hashes: dict[Stage, str] = {}
        parent = ""
        for stage in STAGES:
            payload = json.dumps(
                (_CACHE_VERSION, stage, parent, slices[stage]), sort_keys=True, allow_nan=False
            )
            parent = hashes[stage] = hashlib.sha256(payload.encode()).hexdigest()
        return hashes

    def run(self, *, stages: Iterable[Stage] | None = None) -> StudyResult:
        """Run selected stages in pipeline order, loading omitted prerequisites.

        Parameters
        ----------
        stages : iterable of str, optional
            Stages to execute if their checkpoints are absent. Defaults to all stages.

        Returns
        -------
        StudyResult
            Outputs and provenance for the selected stages and their prerequisites.

        Raises
        ------
        ValueError
            If a stage name is unknown or an omitted prerequisite lacks a checkpoint.
        """
        requested = set(STAGES if stages is None else stages)
        if unknown := requested.difference(STAGES):
            raise ValueError(f"Unknown stages {sorted(unknown)}. Available stages: {STAGES}")
        end = max((STAGES.index(stage) + 1 for stage in requested), default=0)
        hashes = self._hashes()
        plan = {stage: self.cache_dir / f"{stage}-{hashes[stage]}.joblib" for stage in STAGES[:end]}
        missing = [stage for stage, path in plan.items() if not path.is_file()]
        actions = dict.fromkeys(plan, "cached")
        actions.update((stage, "run" if stage in requested else "missing") for stage in missing)
        logger.info(
            "Study %s plan: %s",
            self.config.name,
            ", ".join(f"{stage} ({action})" for stage, action in actions.items()) or "no stages",
        )
        omitted = [stage for stage in missing if stage not in requested]
        if omitted:
            raise ValueError(f"Missing prerequisite checkpoints for stages: {', '.join(omitted)}")

        records: dict[Stage, StageRecord] = {}
        outputs: dict[Stage, Any] = {}
        for stage, path in plan.items():
            if path.is_file():
                record, output = self._load(path)
            else:
                start = perf_counter()
                output, rows_in, rows_out = self._execute(stage, outputs)
                record = StageRecord(
                    stage, hashes[stage], perf_counter() - start, rows_in, rows_out, path
                )
                if not self._publish(path, record, output):
                    record, output = self._load(path)
            records[stage], outputs[stage] = record, output
        return StudyResult(self.config.name, records, outputs)

    @staticmethod
    def _load(path: Path) -> tuple[StageRecord, Any]:
        record, output = joblib.load(path)
        return replace(record, cached=True, path=path), output

    @staticmethod
    def _publish(path: Path, record: StageRecord, output: Any) -> bool:
        path.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=path.parent) as directory:
            temporary = Path(directory) / path.name
            with temporary.open("wb") as stream:
                joblib.dump((record, output), stream)
                stream.flush()
                os.fsync(stream.fileno())
            # Publish the complete file once, even if another runner finished concurrently.
            try:
                os.link(temporary, path)
            except FileExistsError:
                return False
        return True

    def _execute(self, stage: Stage, outputs: dict[Stage, Any]) -> tuple[Any, int, int]:
        match stage:
            case "ingest":
                source = self.config.source
                ingest = self.registry.get("source", source.name)
                frame = ingest(self.config.organism, source.params)
                return frame, 0, len(frame)
            case "clean":
                return self._clean_stage(outputs["ingest"])
            case "featurise":
                return self._featurise(outputs["clean"])
            case "split":
                return self._split(outputs["featurise"])
            case "train":
                return self._train(outputs["featurise"], outputs["split"])
            case "evaluate":
                return self._evaluate(outputs["featurise"], outputs["split"], outputs["train"])

    def _clean_stage(self, frame: pd.DataFrame) -> tuple[CleanedData, int, int]:
        settings = self.config.cleaning
        selected = frame
        if settings.units is not None:
            units = frame["standard_units"].astype("string").str.strip()
            selected = frame.loc[units.isna() | units.isin(settings.units)]
        partitions: dict[str | None, pd.DataFrame] = {None: selected}
        if settings.regimes is not None:
            from dse.ingest.regimes import label_regimes

            regimes = settings.regimes
            if regimes.column is not None:
                labels = selected[regimes.column].astype("string")
            else:
                labels = label_regimes(
                    selected, document_ids=regimes.document_ids, assay_ids=regimes.assay_ids
                )
            partitions = {name: selected.loc[labels.eq(name)] for name in regimes.include}
        frames, reports = {}, {}
        for name, subset in partitions.items():
            frames[name], reports[name] = self.cleaner(subset.copy(), self.config.name, settings)
        output = CleanedData(
            frames,
            reports,
            len(frame) - len(selected),
            len(selected) - sum(map(len, partitions.values())),
        )
        return output, len(frame), sum(map(len, frames.values()))

    def _featurise(self, data: CleanedData) -> tuple[FeaturedData, int, int]:
        config = self.config.features
        featuriser = self.registry.get("featuriser", config.name)
        frames, features = {}, {}
        for name, frame in data.frames.items():
            block: FeatureMatrix = featuriser(frame["canonical_smiles"].tolist(), config.params)
            positions = np.ones(len(frame), dtype=bool)
            positions[list(block.failed_indices)] = False
            retained = frame.iloc[positions].reset_index(drop=True)
            if len(retained) != block.matrix.shape[0]:
                raise ValueError(f"Misaligned feature rows from {config.name!r} in {name!r}")
            frames[name], features[name] = retained, block
        return (
            FeaturedData(frames, features),
            sum(map(len, data.frames.values())),
            sum(map(len, frames.values())),
        )

    def _split(self, data: FeaturedData) -> tuple[SplitData, int, int]:
        from dse.splits.grouped import InfeasibleGroupingError

        partitions: dict[_Partition, SplitResult] = {}
        skipped: dict[_Partition, str] = {}
        rows_out = 0
        for regime, frame in data.frames.items():
            for protocol in self.config.splits:
                key = (regime, protocol.name)
                if frame.empty:
                    skipped[key] = "No retained compounds"
                    continue
                splitter = self.registry.get("splitter", protocol.name)
                try:
                    split: SplitResult = splitter(
                        frame, protocol.fractions, protocol.seed, protocol.params
                    )
                except InfeasibleGroupingError as error:
                    skipped[key] = str(error)
                    logger.warning("Infeasible split %s: %s", key, error)
                    continue
                positions = np.concatenate((split.train_idx, split.valid_idx, split.test_idx))
                if positions.dtype.kind not in "iu" or not np.array_equal(
                    np.sort(positions), np.arange(len(frame))
                ):
                    raise ValueError(f"Splitter {protocol.name!r} must partition each row once")
                partitions[key] = split
                rows_out += len(positions)
        return SplitData(partitions, skipped), sum(map(len, data.frames.values())), rows_out

    def _train(self, data: FeaturedData, splits: SplitData) -> tuple[TrainingData, int, int]:
        predictions: dict[_Partition, list[Prediction]] = {}
        skipped = dict(splits.skipped)
        rows_in = rows_out = 0
        for key, split in splits.partitions.items():
            regime, _ = key
            matrix = data.features[regime].matrix
            labels = data.frames[regime]["activity_label"].to_numpy()
            train, test = split.train_idx, split.test_idx
            if len(np.unique(labels[train])) != 2 or len(np.unique(labels[test])) != 2:
                skipped[key] = "Train and test folds must each contain both classes"
                logger.warning("Skipping %s: %s", key, skipped[key])
                continue
            predictions[key] = []
            for model in self.config.models:
                estimator = self.registry.get("model", model.name)(model.params)
                estimator.fit(matrix[train], labels[train])
                positive = list(estimator.classes_).index(1)
                scores = tuple(map(float, estimator.predict_proba(matrix[test])[:, positive]))
                test_labels = tuple(map(int, labels[test]))
                predictions[key].append(Prediction(model.name, estimator, test_labels, scores))
                rows_in += len(train)
                rows_out += len(test)
        return TrainingData(predictions, skipped), rows_in, rows_out

    def _metric(self, metric: MetricConfig, prediction: Prediction, **extra: Any) -> float:
        score = self.registry.get("metric", metric.name)
        return float(score(prediction.labels, prediction.scores, **metric.params, **extra))

    def _score(self, prediction: Prediction, groups: Any) -> ModelScore:
        from dse.eval.metrics import bootstrap_ci

        config = self.config.evaluation
        points = {metric.name: self._metric(metric, prediction) for metric in config.metrics}
        thresholds = {
            cutoff: {
                metric.name: self._metric(metric, prediction, threshold=cutoff)
                for metric in config.threshold_metrics
            }
            for cutoff in config.thresholds
        }
        intervals: dict[str, dict[str, Any]] = {}
        if bootstrap := config.bootstrap:
            for metric in config.metrics:
                result = bootstrap_ci(
                    prediction.labels,
                    prediction.scores,
                    partial(self.registry.get("metric", metric.name), **metric.params),
                    groups=groups,
                    n=bootstrap.n,
                    seed=bootstrap.seed,
                    alpha=bootstrap.alpha,
                )
                intervals[metric.name] = dict(result)
        return ModelScore(prediction.model, points, thresholds, intervals)

    def _evaluate(
        self, data: FeaturedData, splits: SplitData, trained: TrainingData
    ) -> tuple[Evaluation, int, int]:
        roles = {split.name: split.role for split in self.config.splits}
        scores: dict[_Partition, list[ModelScore]] = {}
        rows = 0
        for key, predictions in trained.predictions.items():
            groups = None
            if (bootstrap := self.config.evaluation.bootstrap) and bootstrap.group_column:
                frame = data.frames[key[0]].iloc[splits.partitions[key].test_idx]
                groups = _bootstrap_clusters(frame, bootstrap.group_column)
            scores[key] = [self._score(prediction, groups) for prediction in predictions]
            rows += sum(len(prediction.labels) for prediction in predictions)
        return Evaluation(roles, scores, trained.skipped), rows, rows
