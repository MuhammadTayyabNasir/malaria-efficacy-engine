"""Deterministic resources and collection policy shared by the suites."""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pytest
from hypothesis import settings

settings.register_profile("dev", max_examples=50, deadline=None)
settings.register_profile("ci", max_examples=250, deadline=500)
settings.load_profile(
    "ci" if os.environ.get("CI", "").lower() not in {"", "0", "false"} else "dev"
)


@pytest.fixture
def rng() -> np.random.Generator:
    """Give each test its own stream so ordering cannot affect its draws."""
    return np.random.default_rng(2025)


@pytest.fixture
def tmp_artifacts(tmp_path: Path) -> Path:
    """Keep generated evidence isolated between tests."""
    directory = tmp_path / "artifacts"
    directory.mkdir()
    return directory


def pytest_collection_modifyitems(items: list[pytest.Item]) -> None:
    if os.environ.get("DSE_ALLOW_NETWORK") != "1":
        for item in items:
            if item.get_closest_marker("network") is not None:
                item.add_marker(pytest.mark.skip(reason="enable with DSE_ALLOW_NETWORK=1"))
