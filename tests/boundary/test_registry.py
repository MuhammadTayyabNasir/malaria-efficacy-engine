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


class _HookCapturingSession:
    """Stands in for a requests Session so the ChEMBL source's hook can be invoked."""

    def __init__(self) -> None:
        self.hooks: dict[str, list] = {"response": []}

    def __enter__(self) -> _HookCapturingSession:
        return self

    def __exit__(self, *_exc: object) -> None:
        return None


class _BrokenBodyResponse:
    """A 200 whose body stops arriving when something tries to read it."""

    status_code = 200

    def json(self) -> object:
        import requests

        raise requests.exceptions.ChunkedEncodingError("Connection broken: IncompleteRead")


def test_the_provenance_hook_never_fails_a_request(monkeypatch: pytest.MonkeyPatch) -> None:
    """Losing document provenance for one page must not cost the page.

    The ChEMBL source attaches a response hook that reads each body to collect document
    identifiers, which regime labelling later uses. Reading the body is what makes the
    hook able to fail at all: a stream that stops early raises ChunkedEncodingError from
    inside the hook, which escapes *from the hook* rather than from the fetcher, so the
    fetcher's own backoff never sees it. The hook catches it, the fetcher retries, and
    provenance for that page is simply absent.

    Found by the tuberculosis study, whose pull is large enough to hit it.
    """
    import pandas as pd

    from dse.ingest import chembl as chembl_module

    session = _HookCapturingSession()
    monkeypatch.setattr(chembl_module, "_session", lambda: session)
    monkeypatch.setattr(
        chembl_module,
        "fetch_bioactivity",
        lambda **_kwargs: pd.DataFrame({"source_record_id": ["1"]}),
    )

    default_registry.get("source", "chembl")("Mycobacterium tuberculosis", {})

    assert session.hooks["response"], "the source should install a provenance hook"
    hook = session.hooks["response"][0]
    # The assertion is simply that this returns. Before the fix it raised.
    assert hook(_BrokenBodyResponse()) is None


def test_the_provenance_hook_also_survives_a_non_json_body(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The original ValueError guard must not be lost while widening it."""
    import pandas as pd

    from dse.ingest import chembl as chembl_module

    class _NotJson:
        status_code = 200

        def json(self) -> object:
            raise ValueError("not json")

    session = _HookCapturingSession()
    monkeypatch.setattr(chembl_module, "_session", lambda: session)
    monkeypatch.setattr(
        chembl_module,
        "fetch_bioactivity",
        lambda **_kwargs: pd.DataFrame({"source_record_id": ["1"]}),
    )
    default_registry.get("source", "chembl")("Mycobacterium tuberculosis", {})
    assert session.hooks["response"][0](_NotJson()) is None
