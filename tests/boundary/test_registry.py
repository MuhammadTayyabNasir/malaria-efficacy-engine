"""Plugin lookup and registration behavior."""

from __future__ import annotations

import pytest

from dse.pipeline.registry import Registry, available, default_registry

pytestmark = pytest.mark.boundary


def test_registry_namespaces_and_lookup() -> None:
    registry = Registry()

    @registry.register("source", "zeta")
    @registry.register("model", "zeta")
    def plugin() -> str:
        return "registered"

    registry.register("source", "alpha")(plugin)
    assert registry.get("source", "zeta") is plugin
    assert registry.get("model", "zeta")() == "registered"
    assert registry.available("source") == ("alpha", "zeta")
    assert registry.available("model") == ("zeta",)
    assert registry.available("metric") == ()
    with pytest.raises(ValueError, match=r"Unknown source plugin 'missing'.*alpha, zeta"):
        registry.get("source", "missing")
    with pytest.raises(ValueError, match=r"Registered names: \(none\)"):
        registry.get("metric", "zeta")


def test_duplicate_is_rejected_and_original_is_retained() -> None:
    registry = Registry()
    original = registry.register("source", "local", version="2")(lambda: "first")
    with pytest.raises(ValueError, match="source plugin 'local' is already registered"):
        registry.register("source", "local")(lambda: "second")
    assert registry.get("source", "local") is original
    assert registry.identity("source", "local")[-1] == "2"


def test_bundled_plugins_are_discoverable() -> None:
    assert available("source") == ("chembl",)
    assert available("featuriser") == ("ecfp_counts_rdkit",)
    assert available("splitter") == ("assay_group", "random", "scaffold", "scaffold_assay_group")
    assert available("model") == ("dummy", "lightgbm", "random_forest", "xgboost")
    assert "average_precision" in available("metric")
    assert callable(default_registry.get("metric", "average_precision"))
