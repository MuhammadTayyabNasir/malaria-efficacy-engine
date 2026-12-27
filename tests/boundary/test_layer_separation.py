"""Epidemiology must not be able to reach the chemistry feature matrix by accident.

``docs/EPIDEMIOLOGY_JOIN.md`` states the rule and says the architecture "should make it
awkward rather than rely on remembering not to".  These tests pin what the wall actually
stops, and -- as importantly -- what it does not, so that a later reader does not take it
for a stronger guarantee than it is.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from dse.contracts.layers import (
    Layer,
    LayerViolationError,
    layer_of,
    namespace_columns,
    require_layer,
)
from dse.features.descriptors import FeatureMatrix


def _matrix(columns: tuple[str, ...]) -> FeatureMatrix:
    return FeatureMatrix(np.zeros((2, len(columns)), dtype=np.float32), columns, (), {})


# --- classification -------------------------------------------------------------------


@pytest.mark.parametrize(
    ("column", "expected"),
    [
        ("fp_0", Layer.CHEMISTRY),
        ("fp_2047", Layer.CHEMISTRY),
        ("desc_MolWt", Layer.CHEMISTRY),
        ("mech_pfcrt", Layer.MECHANISM),
        ("epi_prevalence_per_1000", Layer.EPIDEMIOLOGY),
    ],
)
def test_a_namespaced_column_is_classified(column: str, expected: Layer) -> None:
    assert layer_of(column) == expected


def test_an_unnamespaced_column_is_unclassified_rather_than_safe() -> None:
    """None means "no namespace matched", and that distinction is the point."""
    assert layer_of("input") is None
    assert layer_of("prevalence_per_1000") is None, "the bare contract name is not namespaced"


# --- the rule -------------------------------------------------------------------------


def test_chemistry_columns_pass_the_chemistry_check() -> None:
    require_layer(("fp_0", "desc_MolWt"), Layer.CHEMISTRY)


def test_unclassified_columns_pass_because_plugins_name_their_own_outputs() -> None:
    require_layer(("input", "whatever_a_plugin_produced"), Layer.CHEMISTRY)


def test_an_epidemiology_column_is_refused_from_chemistry() -> None:
    with pytest.raises(LayerViolationError) as raised:
        require_layer(("fp_0", "epi_prevalence_per_1000"), Layer.CHEMISTRY)

    message = str(raised.value)
    assert "epi_prevalence_per_1000" in message
    assert "layer 3" in message
    assert "docs/EPIDEMIOLOGY_JOIN.md" in message, "the reader needs to be told why"


def test_every_offending_column_is_named_not_just_the_first() -> None:
    with pytest.raises(LayerViolationError) as raised:
        require_layer(("epi_trend", "mech_pfkelch13", "fp_0"), Layer.CHEMISTRY)

    message = str(raised.value)
    assert "epi_trend" in message
    assert "mech_pfkelch13" in message
    assert "2 column(s)" in message


def test_a_chemistry_column_is_refused_from_the_epidemiology_side_too() -> None:
    """The rule is symmetric: it is about crossing, not about one privileged layer."""
    with pytest.raises(LayerViolationError):
        require_layer(("epi_trend", "fp_0"), Layer.EPIDEMIOLOGY)


def test_the_message_names_the_table_being_checked() -> None:
    with pytest.raises(LayerViolationError) as raised:
        require_layer(("epi_trend",), Layer.CHEMISTRY, where="joined modelling table")

    assert "joined modelling table" in str(raised.value)


# --- the wall -------------------------------------------------------------------------


def test_a_feature_matrix_cannot_be_built_with_epidemiology_columns() -> None:
    """Construction-time, so appending a column and forgetting is not possible."""
    with pytest.raises(LayerViolationError):
        _matrix(("fp_0", "epi_prevalence_per_1000"))


def test_a_feature_matrix_cannot_be_built_with_mechanism_columns_either() -> None:
    with pytest.raises(LayerViolationError):
        _matrix(("fp_0", "mech_pfcrt"))


def test_an_ordinary_feature_matrix_still_builds() -> None:
    assert _matrix(("fp_0", "desc_MolWt")).column_names == ("fp_0", "desc_MolWt")


def test_a_plugin_featuriser_with_its_own_column_names_still_builds() -> None:
    """`tests/integration/test_pipeline_runner.py` uses a featuriser that emits "input"."""
    assert _matrix(("input",)).column_names == ("input",)


def test_renaming_around_the_wall_is_not_prevented_and_that_is_documented() -> None:
    """The honest limit: a deliberate rename defeats this, and nothing can tell.

    Recorded as a test so the guarantee is not later overstated in a report.
    """
    disguised = _matrix(("fp_0", "desc_prevalence_per_1000"))

    assert layer_of("desc_prevalence_per_1000") == Layer.CHEMISTRY
    assert "desc_prevalence_per_1000" in disguised.column_names


# --- namespacing ------------------------------------------------------------------------


def test_namespacing_prefixes_values_but_leaves_join_keys_alone() -> None:
    epi = pd.DataFrame(
        {
            "region_code": ["PAK"],
            "year": [2016],
            "prevalence_per_1000": [12.4],
            "trend": ["falling"],
        }
    )

    namespaced = namespace_columns(epi, Layer.EPIDEMIOLOGY, keep=("region_code", "year"))

    assert list(namespaced.columns) == [
        "region_code",
        "year",
        "epi_prevalence_per_1000",
        "epi_trend",
    ]


def test_namespacing_twice_changes_nothing_the_second_time() -> None:
    frame = pd.DataFrame({"region_code": ["PAK"], "prevalence_per_1000": [12.4]})

    once = namespace_columns(frame, Layer.EPIDEMIOLOGY, keep=("region_code",))
    twice = namespace_columns(once, Layer.EPIDEMIOLOGY, keep=("region_code",))

    assert list(once.columns) == list(twice.columns)


def test_a_namespaced_epidemiology_table_cannot_become_chemistry_features() -> None:
    """The two halves together: this is the mistake the design is built to prevent."""
    epi = pd.DataFrame({"region_code": ["PAK", "NGA"], "prevalence_per_1000": [12.4, 98.1]})
    namespaced = namespace_columns(epi, Layer.EPIDEMIOLOGY, keep=("region_code",))

    columns = tuple(c for c in namespaced.columns if c != "region_code")

    with pytest.raises(LayerViolationError):
        _matrix(("fp_0", *columns))


def test_the_decision_layer_owns_no_namespace() -> None:
    """Layer 4 produces a decision, not features, so there is nothing to prefix."""
    with pytest.raises(ValueError, match="owns no namespace"):
        namespace_columns(pd.DataFrame({"a": [1]}), Layer.DECISION)
