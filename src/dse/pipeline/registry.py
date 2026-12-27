"""Named plugin namespaces with lazy entry points for the bundled engines."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import replace
from typing import Any, Literal, TypeVar

Namespace = Literal["source", "featuriser", "splitter", "model", "metric"]
_NAMESPACES: tuple[Namespace, ...] = ("source", "featuriser", "splitter", "model", "metric")
Plugin = Callable[..., Any]
_Plugin = TypeVar("_Plugin", bound=Plugin)


class Registry:
    """Store independently named source, feature, split, model and metric plugins.

    Source functions receive (organism, params) and return a raw DataFrame.
    Featurisers receive (SMILES, params) and return a FeatureMatrix. Splitters
    receive (clean frame, fractions, seed, params) and return a SplitResult.
    The clean table provides canonical_smiles and activity_label; the bundled
    assay splitters also use assay_ids, the full per-compound assay footprint.
    Model factories receive params and return a binary probabilistic classifier
    with fit, predict_proba and classes_ that can be serialized by joblib.
    Metrics receive (labels, scores, **params) and return a scalar.
    """

    def __init__(self) -> None:
        self._plugins: dict[Namespace, dict[str, tuple[Plugin, str]]] = {
            namespace: {} for namespace in _NAMESPACES
        }

    def register(
        self, namespace: Namespace, name: str, *, version: str = "1"
    ) -> Callable[[_Plugin], _Plugin]:
        """Decorate a plugin, declaring a version for checkpoint invalidation."""
        entries = self._plugins[namespace]

        def decorate(plugin: _Plugin) -> _Plugin:
            if name in entries:
                raise ValueError(f"{namespace} plugin {name!r} is already registered")
            entries[name] = (plugin, version)
            return plugin

        return decorate

    def available(self, namespace: Namespace) -> tuple[str, ...]:
        """Return the registered names in sorted order."""
        return tuple(sorted(self._plugins[namespace]))

    def _entry(self, namespace: Namespace, name: str) -> tuple[Plugin, str]:
        try:
            return self._plugins[namespace][name]
        except KeyError:
            names = ", ".join(self.available(namespace)) or "(none)"
            raise ValueError(
                f"Unknown {namespace} plugin {name!r}. Registered names: {names}"
            ) from None

    def get(self, namespace: Namespace, name: str) -> Plugin:
        """Resolve a plugin by namespace and name."""
        return self._entry(namespace, name)[0]

    def identity(self, namespace: Namespace, name: str) -> tuple[str, str, str]:
        """Return the entry point and its declared version."""
        plugin, version = self._entry(namespace, name)
        return plugin.__module__, plugin.__qualname__, version


default_registry = Registry()


def _registrar(namespace: Namespace) -> Callable[..., Callable[[_Plugin], _Plugin]]:
    def register(name: str, *, version: str = "1") -> Callable[[_Plugin], _Plugin]:
        return default_registry.register(namespace, name, version=version)

    return register


register_source = _registrar("source")
register_featuriser = _registrar("featuriser")
register_splitter = _registrar("splitter")
register_model = _registrar("model")
register_metric = _registrar("metric")
available = default_registry.available


@register_source("chembl")
def _chembl(organism: str, params: dict[str, Any]) -> Any:
    from requests import RequestException, Response

    from dse.ingest.chembl import _session, fetch_bioactivity

    documents: dict[str, str | None] = {}

    def retain_documents(response: Response, **_kwargs: Any) -> None:
        # The raw contract projects out document provenance, which regime labeling can use.
        if not 200 <= response.status_code < 300:
            return
        try:
            payload = response.json()
        except (ValueError, RequestException):
            # The fetcher owns response diagnostics AND retries. Reading the body here
            # is what makes this hook able to fail at all: a stream that stops early
            # raises ChunkedEncodingError, and before this catch existed it escaped
            # from the hook rather than from the fetcher, so the fetcher's backoff
            # never saw it. Provenance is an enrichment -- losing it for one page must
            # never cost the page.
            return
        for record in payload.get("activities", []):
            activity_id = str(record.get("activity_id", ""))
            documents.setdefault(activity_id, record.get("document_chembl_id"))

    with _session() as session:
        session.hooks["response"].append(retain_documents)
        frame = fetch_bioactivity(target_organism=organism, session=session, **params)
    return frame.assign(document_id=frame["source_record_id"].map(documents))


@register_featuriser("ecfp_counts_rdkit")
def _ecfp_counts(smiles: list[str], params: dict[str, Any]) -> Any:
    from dse.features.descriptors import featurise

    return featurise(smiles, **params)


def _scaffolds(frame: Any, *, generic: bool = False) -> list[str]:
    from dse.features.molecular import murcko_scaffold

    return [murcko_scaffold(smiles, generic=generic) or "" for smiles in frame["canonical_smiles"]]


@register_splitter("scaffold")
def _scaffold(
    frame: Any, fractions: tuple[float, float, float], seed: int, params: dict[str, Any]
) -> Any:
    from dse.splits.scaffold import scaffold_split

    return scaffold_split(
        _scaffolds(frame, **params), fractions=fractions, seed=seed, labels=frame["activity_label"]
    )


@register_splitter("random")
def _random(
    frame: Any, fractions: tuple[float, float, float], seed: int, params: dict[str, Any]
) -> Any:
    from dse.splits.scaffold import scaffold_split

    result = scaffold_split(
        [""] * len(frame),
        strategy="random",
        fractions=fractions,
        seed=seed,
        labels=frame["activity_label"],
        **params,
    )
    return replace(result, n_scaffolds=0)


def _assay_footprints(frame: Any) -> Any:
    """The clean table's full assay footprint per row.

    Raises rather than falling back to ``primary_assay_id``.  That fallback is what
    the audit found: a modal identifier produces a partition that looks assay-disjoint,
    reports zero group overlap, and is not assay-disjoint.  A loud failure is the only
    safe behaviour for a table that cannot support the split it was asked for.
    """
    from dse.contracts.assays import ASSAY_SEPARATOR, ASSAY_SET_COLUMN

    if ASSAY_SET_COLUMN not in frame.columns:
        raise KeyError(
            f"assay-grouped splitting needs the {ASSAY_SET_COLUMN!r} column (every assay "
            "each compound was seen in). The table does not carry it; re-run stage 2 "
            "(dse.ingest.clean) to produce it. primary_assay_id is not a substitute -- "
            "see docs/AUDIT_FINDINGS.md."
        )
    footprints = frame[ASSAY_SET_COLUMN]

    # A column of bare identifiers is indistinguishable from a footprint column on data
    # where every compound really was seen in one assay, so shape alone cannot tell them
    # apart. n_assays can: if it says some compound was seen in several assays and no
    # footprint holds more than one, the set was collapsed somewhere upstream. That is
    # provable, not heuristic, so it is an error rather than a warning.
    if "n_assays" in frame.columns and len(frame):
        multiple = bool((frame["n_assays"] > 1).any())
        # regex=False matters: the separator "|" is regex alternation, and a regex search
        # for it matches the empty string, so every row would look joined and the guard
        # would never fire. Its own test caught exactly that.
        joined = bool(
            footprints.astype("object").fillna("").str.contains(ASSAY_SEPARATOR, regex=False).any()
        )
        if multiple and not joined:
            raise ValueError(
                f"{ASSAY_SET_COLUMN!r} holds one identifier per compound, but n_assays "
                "reports compounds seen in several assays. The assay footprint was "
                "collapsed upstream; grouping on it would not hold those assays out. "
                "See docs/AUDIT_FINDINGS.md."
            )
    return footprints


@register_splitter("assay_group")
def _assay_group(
    frame: Any, fractions: tuple[float, float, float], seed: int, params: dict[str, Any]
) -> Any:
    from dse.splits.grouped import assay_split

    # assay_split, not assay_components + grouped_split: the same partition, but it
    # re-verifies against the raw identifiers rather than the labels it just produced.
    return assay_split(
        _assay_footprints(frame),
        fractions=fractions,
        seed=seed,
        labels=frame["activity_label"],
        **params,
    )


@register_splitter("scaffold_assay_group")
def _scaffold_assay(
    frame: Any, fractions: tuple[float, float, float], seed: int, params: dict[str, Any]
) -> Any:
    from dse.splits.grouped import scaffold_assay_split

    return scaffold_assay_split(
        _scaffolds(frame, **params),
        _assay_footprints(frame),
        fractions=fractions,
        seed=seed,
        labels=frame["activity_label"],
    )


@register_model("dummy")
def _dummy(params: dict[str, Any]) -> Any:
    from sklearn.dummy import DummyClassifier

    return DummyClassifier(**params)


@register_model("random_forest")
def _random_forest(params: dict[str, Any]) -> Any:
    from sklearn.ensemble import RandomForestClassifier

    return RandomForestClassifier(**params)


@register_model("xgboost")
def _xgboost(params: dict[str, Any]) -> Any:
    # Imported from the defining module rather than the package root: ``xgboost``'s root does
    # not re-export this name explicitly, so under mypy's strict no-implicit-reexport the
    # shorter path is an error on some versions.  ``xgboost.sklearn`` is where the class is
    # defined and is the documented module path.
    from xgboost.sklearn import XGBClassifier

    return XGBClassifier(**params)


@register_model("lightgbm")
def _lightgbm(params: dict[str, Any]) -> Any:
    from lightgbm import LGBMClassifier

    return LGBMClassifier(**params)


def _register_metrics() -> None:
    for name in (
        "average_precision",
        "roc_auc",
        "bedroc",
        "rie",
        "enrichment_factor",
        "matthews_corrcoef_at",
        "balanced_accuracy_at",
    ):
        register_metric(name)(_metric(name))


def _metric(name: str) -> Plugin:
    def score(labels: Any, scores: Any, **params: Any) -> float:
        from dse.eval import metrics

        return float(getattr(metrics, name)(labels, scores, **params))

    return score


_register_metrics()
