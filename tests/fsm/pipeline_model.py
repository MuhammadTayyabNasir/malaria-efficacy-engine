"""Executable specification for the stage lifecycle."""

from __future__ import annotations

INITIAL = "INIT"
TERMINALS = frozenset({"EXPORTED", "FAILED"})
TRANSITIONS = {
    "INIT": {"ingest": "INGESTED", "fail": "FAILED"},
    "INGESTED": {"clean": "CLEANED", "fail": "FAILED"},
    "CLEANED": {"featurize": "FEATURIZED", "fail": "FAILED"},
    "FEATURIZED": {"split": "SPLIT", "fail": "FAILED"},
    "SPLIT": {"train": "TRAINED", "fail": "FAILED"},
    "TRAINED": {"evaluate": "EVALUATED", "fail": "FAILED"},
    "EVALUATED": {"export": "EXPORTED", "fail": "FAILED"},
    "EXPORTED": {},
    "FAILED": {},
}


def advance(state: str, event: str) -> str:
    """Reject invalid events at the point where a caller would skip a stage."""
    try:
        return TRANSITIONS[state][event]
    except KeyError as exc:
        raise ValueError(f"{event!r} is invalid in {state}") from exc


def simple_paths(start: str, goal: str, visited: tuple[str, ...] = ()) -> list[tuple[str, ...]]:
    """Enumerate distinct routes while bounding traversal if a cycle is introduced."""
    path = (*visited, start)
    if start == goal:
        return [path]
    return [
        route
        for destination in TRANSITIONS[start].values()
        if destination not in path
        for route in simple_paths(destination, goal, path)
    ]
