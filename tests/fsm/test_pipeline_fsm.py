"""Protect the stage order and make failure handling part of transition coverage."""

from __future__ import annotations

from enum import Enum
from itertools import product

import pytest
from pipeline_model import INITIAL, TERMINALS, TRANSITIONS, advance, simple_paths

pytestmark = pytest.mark.fsm

HAPPY_EVENTS = ("ingest", "clean", "featurize", "split", "train", "evaluate", "export")
HAPPY_STATES = (
    "INIT",
    "INGESTED",
    "CLEANED",
    "FEATURIZED",
    "SPLIT",
    "TRAINED",
    "EVALUATED",
    "EXPORTED",
)
EVENTS = set(HAPPY_EVENTS) | {"fail"}


def test_exercise_every_legal_transition() -> None:
    """Exercise each abort from a realistic prefix and compare the visited edge set."""
    covered = set()
    state = INITIAL
    for event, expected in zip(HAPPY_EVENTS, HAPPY_STATES[1:], strict=True):
        failed = advance(state, "fail")
        assert failed == "FAILED"
        covered.add((state, "fail", failed))
        destination = advance(state, event)
        assert destination == expected
        covered.add((state, event, destination))
        state = destination
    assert covered == {
        (source, event, destination)
        for source, events in TRANSITIONS.items()
        for event, destination in events.items()
    }


@pytest.mark.parametrize(
    ("state", "event"),
    [
        (state, event)
        for state, event in product(TRANSITIONS, sorted(EVENTS | {"unknown"}))
        if event not in TRANSITIONS[state]
    ],
)
def test_illegal_transition(state: str, event: str) -> None:
    """Terminal and out-of-order requests must fail before another stage can run."""
    with pytest.raises(ValueError, match=f"invalid in {state}"):
        advance(state, event)


def test_reachability_and_terminal_states() -> None:
    """Detect orphan states and paths that can never reach a terminal outcome."""
    reached: set[str] = set()
    pending = [INITIAL]
    while pending:
        state = pending.pop()
        if state not in reached:
            reached.add(state)
            pending.extend(TRANSITIONS[state].values())
    assert reached == set(TRANSITIONS)
    assert {state for state, events in TRANSITIONS.items() if not events} == TERMINALS
    assert all(any(simple_paths(state, terminal) for terminal in TERMINALS) for state in reached)


def test_unique_happy_path() -> None:
    """An alternative export route could omit a prerequisite stage."""
    assert simple_paths(INITIAL, "EXPORTED") == [HAPPY_STATES]


@pytest.fixture
def engine_states() -> type[Enum]:
    pipeline = pytest.importorskip("dse.pipeline")
    states = getattr(pipeline, "PipelineState", None)
    if states is None:
        pytest.skip("dse.pipeline is a stub pending PipelineState")
    assert isinstance(states, type) and issubclass(states, Enum)
    return states


def test_engine_state_vocabulary(engine_states: type[Enum]) -> None:
    """Bind the graph to the public state enum when the engine exposes it."""
    assert set(engine_states.__members__) == set(TRANSITIONS)
