"""JSON study settings and validation at the framework boundary."""

from __future__ import annotations

import json
import math
from collections.abc import Iterator, Sequence
from typing import Annotated, ClassVar, Literal, Self

from pydantic import (
    BaseModel,
    ConfigDict,
    Field,
    JsonValue,
    StringConstraints,
    ValidationInfo,
    field_validator,
    model_validator,
)

from dse.pipeline.registry import Namespace, Registry, default_registry

SplitRole = Literal["reported", "leakage_reference", "appendix"]
_Name = Annotated[str, StringConstraints(strip_whitespace=True, min_length=1)]
_Probability = Annotated[float, Field(ge=0, le=1)]
_Fraction = Annotated[float, Field(gt=0, lt=1)]
_Seed = Annotated[int, Field(ge=0, le=2**32 - 1)]


class _Settings(BaseModel):
    model_config = ConfigDict(extra="forbid", allow_inf_nan=False, frozen=True)


class _PluginConfig(_Settings):
    _namespace: ClassVar[Namespace]
    name: _Name
    params: dict[str, JsonValue] = Field(default_factory=dict)

    @field_validator("name")
    @classmethod
    def _known_plugin(cls, name: str, info: ValidationInfo) -> str:
        registry: Registry = (info.context or {}).get("registry", default_registry)
        registry.get(cls._namespace, name)
        return name

    @field_validator("params")
    @classmethod
    def _finite_json(cls, params: dict[str, JsonValue]) -> dict[str, JsonValue]:
        json.dumps(params, allow_nan=False)
        return params


class SourceConfig(_PluginConfig):
    """Source plugin, query parameters and an optional snapshot identifier."""

    _namespace = "source"

    snapshot: _Name | None = None
    """Cache key, **not** a behavioural setting.

    It enters the ingest stage hash and is read nowhere else: it is never passed to the
    source plugin, so it cannot change what the stage fetches. Its purpose is to force a
    fresh pull of an upstream that is mutable and therefore not reproducible from
    configuration alone — change the identifier, invalidate the checkpoint.

    This is the declared exception to D-14 ("a configuration flag that changes nothing is
    a defect"). The distinction that matters: a cache key is documented as one and
    promises nothing about the output, whereas `accept_approximate` was offered as a
    behavioural choice and silently was not one.
    """


class RegimeConfig(_Settings):
    """Retain named partitions from a source column or ChEMBL campaign provenance."""

    column: _Name | None = None
    document_ids: list[_Name] = Field(default_factory=list)
    assay_ids: list[_Name] = Field(default_factory=list)
    include: list[_Name] = Field(min_length=1)

    @field_validator("include")
    @classmethod
    def _unique_regimes(cls, regimes: list[str]) -> list[str]:
        if len(set(regimes)) != len(regimes):
            raise ValueError("include must contain unique regime names")
        return regimes

    @model_validator(mode="after")
    def _labeling(self) -> Self:
        if self.column is None:
            from dse.ingest.regimes import Regime

            if unknown := set(self.include).difference(Regime):
                raise ValueError(f"Unknown campaign regimes: {sorted(unknown)}")
        elif self.document_ids or self.assay_ids:
            raise ValueError("A source regime column cannot be combined with campaign identifiers")
        return self


class CleaningSettings(_Settings):
    """Controls for the existing concentration-based bioactivity cleaner."""

    activity_threshold: float = Field(ge=0, le=14)
    mw_min: float = Field(default=100, ge=0)
    mw_max: float = Field(default=900, gt=0)
    max_duplicate_spread: float = Field(default=1, ge=0)
    recover_exact: bool = True
    recover_censored: bool = True
    accept_approximate: bool = False
    strip_salts: bool = True
    units: list[_Name] | None = Field(default=None, min_length=1)
    regimes: RegimeConfig | None = None

    @model_validator(mode="after")
    def _weight_range(self) -> Self:
        if self.mw_min >= self.mw_max:
            raise ValueError("mw_min must be less than mw_max")
        return self


class FeatureConfig(_PluginConfig):
    """Feature plugin and parameters."""

    _namespace = "featuriser"


class SplitConfig(_PluginConfig):
    """Train/validation/test fractions, seed and reporting role for one protocol."""

    _namespace = "splitter"
    role: SplitRole
    fractions: tuple[_Fraction, _Probability, _Fraction] = (0.8, 0.1, 0.1)
    seed: _Seed = 42

    @field_validator("fractions")
    @classmethod
    def _sum_to_one(cls, fractions: tuple[float, float, float]) -> tuple[float, float, float]:
        if not math.isclose(sum(fractions), 1, abs_tol=1e-6, rel_tol=0):
            raise ValueError(f"fractions must sum to 1, got {sum(fractions):g}")
        return fractions


class ModelConfig(_PluginConfig):
    """Model factory and fixed hyperparameters."""

    _namespace = "model"


class MetricConfig(_PluginConfig):
    """Named score function and keyword parameters."""

    _namespace = "metric"


class BootstrapConfig(_Settings):
    """Percentile interval settings for score metrics."""

    n: int = Field(default=1000, gt=0)
    seed: _Seed = 42
    alpha: _Fraction = 0.05
    group_column: _Name | None = None
    """Column holding the cluster each test row belongs to, or None for row resampling.

    Set it to ``assay_ids`` for assay-clustered data: that column is the full
    per-compound assay footprint, and the runner takes its connected components, which
    is the unit replicate measurements are correlated within.  A modal identifier such
    as ``primary_assay_id`` produces narrower intervals than the data supports and must
    not be used here; see ``docs/AUDIT_FINDINGS.md``.
    """


class EvaluationConfig(_Settings):
    """Test-set metrics, optional bootstrap intervals and fixed score cutoffs."""

    metrics: list[MetricConfig] = Field(min_length=1)
    bootstrap: BootstrapConfig | None = None
    thresholds: list[_Probability] = Field(default_factory=list)
    threshold_metrics: list[MetricConfig] = Field(default_factory=list)

    @model_validator(mode="after")
    def _validate_metrics(self) -> Self:
        if bool(self.thresholds) != bool(self.threshold_metrics):
            raise ValueError("thresholds and threshold_metrics must be configured together")
        if len(set(self.thresholds)) != len(self.thresholds):
            raise ValueError("thresholds must be unique")
        if any("threshold" in metric.params for metric in self.threshold_metrics):
            raise ValueError("threshold_metrics get their threshold from thresholds")
        _require_unique("metrics", self.metrics)
        _require_unique("threshold_metrics", self.threshold_metrics)
        return self


def _require_unique(field: str, configs: Sequence[_PluginConfig]) -> None:
    if len({config.name for config in configs}) != len(configs):
        raise ValueError(f"{field} must contain unique plugin names")


class StudyConfig(_Settings):
    """Complete study description, serializable with Pydantic's JSON methods.

    Pass ``context={"registry": registry}`` to ``model_validate`` or
    ``model_validate_json`` when validating against an isolated plugin registry.
    """

    name: _Name
    organism: _Name
    source: SourceConfig
    cleaning: CleaningSettings
    features: FeatureConfig
    splits: list[SplitConfig] = Field(min_length=1)
    models: list[ModelConfig] = Field(min_length=1)
    evaluation: EvaluationConfig

    def plugin_names(self) -> Iterator[tuple[Namespace, str]]:
        """Yield the plugin lookups required by the study."""
        yield "source", self.source.name
        yield "featuriser", self.features.name
        yield from (("splitter", split.name) for split in self.splits)
        yield from (("model", model.name) for model in self.models)
        yield from (("metric", metric.name) for metric in self.evaluation.metrics)
        yield from (("metric", metric.name) for metric in self.evaluation.threshold_metrics)

    @model_validator(mode="after")
    def _validate_plugins(self, info: ValidationInfo) -> Self:
        registry: Registry = (info.context or {}).get("registry", default_registry)
        _require_unique("splits", self.splits)
        _require_unique("models", self.models)
        for namespace, name in self.plugin_names():
            registry.get(namespace, name)
        return self
