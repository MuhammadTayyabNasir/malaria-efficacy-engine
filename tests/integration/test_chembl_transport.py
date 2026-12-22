"""Mocked-transport tests for :mod:`dse.ingest.chembl`.

This module was the worst-covered file in the package at 21%, and it is the one place
where a failure would be **invisible rather than loud**.  Everywhere else a mistake
crashes or produces an obviously wrong number.  Here, if the organism filter stops
being applied, nothing breaks: ChEMBL returns 200 with millions of rows of mostly human
data, cleaning accepts them, a model trains on them, and every figure downstream is
quietly about the wrong species.  The module's own docstring records that this is not
hypothetical -- ``assay_organism`` is accepted and silently ignored by the endpoint.

So these tests assert on the **outgoing query**, not just on the parsed result.  A test
that only checked returned rows would pass even if the filter were dropped entirely,
because the fake transport would hand back clean data regardless.  That is the specific
false confidence being avoided here.

Nothing in this file touches the network: the suite must pass offline, and must not be
skipped when it cannot reach EBI.
"""

from __future__ import annotations

from datetime import UTC, datetime
from typing import Any

import pandas as pd
import pytest
import requests
from tenacity import stop_after_attempt, wait_none

from dse.ingest import chembl
from dse.ingest.chembl import (
    FILTER_MATCH_THRESHOLD,
    ChemblError,
    FilterNotAppliedError,
    _as_float,
    _get,
    _normalise_record,
    _RetryableHTTPError,
    assert_filter_applied,
    empty_raw_frame,
    fetch_bioactivity,
    fetch_many_organisms,
    iter_activities,
)

ORGANISM = "Plasmodium falciparum"


# --------------------------------------------------------------------------------------
# Fake transport
# --------------------------------------------------------------------------------------


class _FakeResponse:
    def __init__(
        self,
        payload: Any = None,
        *,
        status_code: int = 200,
        url: str = "https://fake/activity.json",
        headers: dict[str, str] | None = None,
        raise_on_json: bool = False,
    ) -> None:
        self._payload = payload
        self.status_code = status_code
        self.url = url
        self.headers = headers or {}
        self._raise_on_json = raise_on_json

    @property
    def ok(self) -> bool:
        return 200 <= self.status_code < 400

    def json(self) -> Any:
        if self._raise_on_json:
            raise ValueError("not json")
        return self._payload


class _FakeSession:
    """Records every outgoing call so tests can assert on the query, not the result."""

    def __init__(self, responses: list[_FakeResponse]) -> None:
        self._responses = list(responses)
        self.calls: list[tuple[str, dict[str, Any] | None]] = []
        self.closed = False
        self.headers: dict[str, str] = {}

    def get(self, url: str, params: dict[str, Any] | None = None, timeout: float = 0) -> Any:
        self.calls.append((url, None if params is None else dict(params)))
        if not self._responses:
            raise AssertionError(f"unexpected extra request to {url}")
        return self._responses.pop(0)

    def close(self) -> None:
        self.closed = True

    @property
    def first_query(self) -> dict[str, Any]:
        assert self.calls, "no request was made"
        params = self.calls[0][1]
        assert params is not None, "the first request must carry the query"
        return params


def _activity(
    activity_id: int,
    *,
    molecule: str | None = None,
    organism: str | None = ORGANISM,
    pchembl: Any = "7.0",
    relation: str | None = "=",
    value: Any = "100.0",
) -> dict[str, Any]:
    return {
        "activity_id": activity_id,
        "molecule_chembl_id": molecule if molecule is not None else f"CHEMBL{activity_id}",
        "canonical_smiles": "CC(=O)Nc1ccc(O)cc1",
        "target_organism": organism,
        "assay_organism": None,
        "assay_chembl_id": f"CHEMBL_A{activity_id}",
        "standard_type": "IC50",
        "standard_relation": relation,
        "standard_value": value,
        "standard_units": "nM",
        "pchembl_value": pchembl,
    }


def _page(records: list[dict[str, Any]], *, next_path: str | None = None) -> _FakeResponse:
    return _FakeResponse({"activities": records, "page_meta": {"next": next_path}})


# --------------------------------------------------------------------------------------
# The outgoing query -- the part that fails silently
# --------------------------------------------------------------------------------------


def test_the_organism_filter_is_actually_sent() -> None:
    """Assert on the query, because a dropped filter produces no error at all.

    ChEMBL returns 200 and unrelated data when it does not recognise a filter, so the
    only way to know the filter was requested is to look at what was sent.
    """
    session = _FakeSession([_page([_activity(1)])])
    list(iter_activities(target_organism=ORGANISM, session=session))
    assert session.first_query["target_organism"] == ORGANISM


def test_standard_types_are_sent_as_a_comma_joined_list() -> None:
    session = _FakeSession([_page([_activity(1)])])
    list(
        iter_activities(target_organism=ORGANISM, standard_types=("IC50", "EC50"), session=session)
    )
    assert session.first_query["standard_type__in"] == "IC50,EC50"


def test_require_pchembl_defaults_to_not_filtering() -> None:
    """The default must not ask ChEMBL for pre-computed pChEMBL values.

    This default was changed in phase 2 and the change is the single most consequential
    line in the module.  Requiring ``pchembl_value`` looks like a quality filter and is
    in fact the project's largest selection bias: ChEMBL leaves the field null for
    censored results and for most high-throughput Potency readouts, so the filter
    removed 328,863 of 410,250 records -- and the removed part is where the inactive
    compounds are.  A regression here reintroduces that bias invisibly, which is why it
    is pinned rather than merely documented.
    """
    session = _FakeSession([_page([_activity(1)])])
    list(iter_activities(target_organism=ORGANISM, session=session))
    assert "pchembl_value__isnull" not in session.first_query


def test_require_pchembl_true_reproduces_the_phase_one_query() -> None:
    session = _FakeSession([_page([_activity(1)])])
    list(iter_activities(target_organism=ORGANISM, session=session, require_pchembl=True))
    assert session.first_query["pchembl_value__isnull"] == "false"


def test_the_query_is_sent_once_and_never_resent() -> None:
    """Later pages carry their own query string; resending would double-apply it."""
    session = _FakeSession(
        [
            _page([_activity(1)], next_path="/chembl/api/data/activity.json?limit=1&offset=1"),
            _page([_activity(2)]),
        ]
    )
    list(iter_activities(target_organism=ORGANISM, page_size=1, session=session))
    assert len(session.calls) == 2
    assert session.calls[0][1] is not None, "first request carries the query"
    assert session.calls[1][1] is None, "paged request must not resend the query"


# --------------------------------------------------------------------------------------
# Pagination
# --------------------------------------------------------------------------------------


def test_pagination_follows_next_and_preserves_order() -> None:
    session = _FakeSession(
        [
            _page([_activity(1), _activity(2)], next_path="/chembl/api/data/activity.json?p=2"),
            _page([_activity(3)], next_path="/chembl/api/data/activity.json?p=3"),
            _page([_activity(4)]),
        ]
    )
    got = list(iter_activities(target_organism=ORGANISM, page_size=2, session=session))
    assert [r["activity_id"] for r in got] == [1, 2, 3, 4]


def test_pagination_builds_an_absolute_url_from_the_relative_next_path() -> None:
    session = _FakeSession(
        [
            _page([_activity(1)], next_path="/chembl/api/data/activity.json?offset=1"),
            _page([_activity(2)]),
        ]
    )
    list(iter_activities(target_organism=ORGANISM, page_size=1, session=session))
    assert session.calls[1][0] == "https://www.ebi.ac.uk/chembl/api/data/activity.json?offset=1"


def test_a_single_page_terminates() -> None:
    session = _FakeSession([_page([_activity(1)])])
    assert len(list(iter_activities(target_organism=ORGANISM, session=session))) == 1


def test_an_empty_first_page_yields_nothing_and_stops() -> None:
    session = _FakeSession([_page([])])
    assert list(iter_activities(target_organism=ORGANISM, session=session)) == []
    assert len(session.calls) == 1


def test_an_empty_later_page_stops_rather_than_looping() -> None:
    session = _FakeSession(
        [
            _page([_activity(1)], next_path="/chembl/api/data/activity.json?p=2"),
            _page([], next_path="/chembl/api/data/activity.json?p=3"),
        ]
    )
    got = list(iter_activities(target_organism=ORGANISM, page_size=1, session=session))
    assert [r["activity_id"] for r in got] == [1]


def test_a_missing_page_meta_terminates() -> None:
    """A payload with no page_meta at all must end the walk, not raise."""
    session = _FakeSession([_FakeResponse({"activities": [_activity(1)]})])
    assert len(list(iter_activities(target_organism=ORGANISM, session=session))) == 1


@pytest.mark.boundary
@pytest.mark.parametrize("limit", [1, 2, 3])
def test_max_records_truncates_exactly_and_stops_requesting(limit: int) -> None:
    session = _FakeSession(
        [
            _page(
                [_activity(1), _activity(2)],
                next_path="/chembl/api/data/activity.json?p=2",
            ),
            _page([_activity(3), _activity(4)]),
        ]
    )
    got = list(
        iter_activities(target_organism=ORGANISM, page_size=2, max_records=limit, session=session)
    )
    assert len(got) == limit
    # Only the pages genuinely needed may be requested.
    assert len(session.calls) == (1 if limit <= 2 else 2)


# --------------------------------------------------------------------------------------
# Argument validation and session ownership
# --------------------------------------------------------------------------------------


@pytest.mark.boundary
@pytest.mark.parametrize("page_size", [0, -1, 1001])
def test_page_size_outside_the_allowed_range_is_refused(page_size: int) -> None:
    with pytest.raises(ValueError, match="page_size"):
        list(iter_activities(target_organism=ORGANISM, page_size=page_size))


@pytest.mark.boundary
@pytest.mark.parametrize("page_size", [1, 1000])
def test_page_size_at_the_edges_is_accepted(page_size: int) -> None:
    session = _FakeSession([_page([_activity(1)])])
    list(iter_activities(target_organism=ORGANISM, page_size=page_size, session=session))
    assert session.first_query["limit"] == page_size


@pytest.mark.boundary
@pytest.mark.parametrize("max_records", [0, -1])
def test_non_positive_max_records_is_refused(max_records: int) -> None:
    with pytest.raises(ValueError, match="max_records"):
        list(iter_activities(target_organism=ORGANISM, max_records=max_records))


def test_a_caller_supplied_session_is_not_closed() -> None:
    """Closing a borrowed session would break fetch_many_organisms mid-walk."""
    session = _FakeSession([_page([_activity(1)])])
    list(iter_activities(target_organism=ORGANISM, session=session))
    assert not session.closed


def test_an_owned_session_is_closed_even_on_early_exit(monkeypatch: Any) -> None:
    session = _FakeSession([_page([_activity(1), _activity(2)])])
    monkeypatch.setattr(chembl, "_session", lambda: session)
    list(iter_activities(target_organism=ORGANISM, max_records=1))
    assert session.closed


def test_an_owned_session_is_closed_when_the_consumer_abandons_the_iterator(
    monkeypatch: Any,
) -> None:
    session = _FakeSession([_page([_activity(1), _activity(2)])])
    monkeypatch.setattr(chembl, "_session", lambda: session)
    walk = iter_activities(target_organism=ORGANISM)
    next(walk)
    walk.close()
    assert session.closed


# --------------------------------------------------------------------------------------
# HTTP status handling
# --------------------------------------------------------------------------------------


@pytest.mark.parametrize("status", [429, 500, 502, 503, 504])
def test_retryable_statuses_are_marked_for_retry(status: int) -> None:
    session = _FakeSession([_FakeResponse(status_code=status)])
    bare = _get.__wrapped__  # the undecorated body, so the test does not sleep
    with pytest.raises(_RetryableHTTPError, match=str(status)):
        bare(session, "https://fake/activity.json", None)


@pytest.mark.parametrize("status", [400, 401, 403, 404, 422])
def test_client_errors_are_not_retried_and_name_the_status(status: int) -> None:
    session = _FakeSession([_FakeResponse(status_code=status)])
    bare = _get.__wrapped__
    with pytest.raises(ChemblError, match=str(status)):
        bare(session, "https://fake/activity.json", None)


def test_a_retry_after_header_is_honoured_but_capped(monkeypatch: Any) -> None:
    slept: list[float] = []
    monkeypatch.setattr(chembl.time, "sleep", slept.append)
    session = _FakeSession([_FakeResponse(status_code=429, headers={"Retry-After": "3600"})])
    with pytest.raises(_RetryableHTTPError):
        _get.__wrapped__(session, "https://fake/activity.json", None)
    assert slept == [60], "an hour-long Retry-After must be capped, not obeyed"


def test_a_nonsense_retry_after_header_does_not_crash(monkeypatch: Any) -> None:
    slept: list[float] = []
    monkeypatch.setattr(chembl.time, "sleep", slept.append)
    session = _FakeSession([_FakeResponse(status_code=503, headers={"Retry-After": "soon"})])
    with pytest.raises(_RetryableHTTPError):
        _get.__wrapped__(session, "https://fake/activity.json", None)
    assert slept == []


def test_non_json_body_becomes_a_chembl_error() -> None:
    session = _FakeSession([_FakeResponse(raise_on_json=True)])
    with pytest.raises(ChemblError, match="non-JSON"):
        _get.__wrapped__(session, "https://fake/activity.json", None)


def test_a_transient_failure_is_retried_and_then_succeeds() -> None:
    """A 503 followed by a 200 must yield data, not propagate the 503."""
    session = _FakeSession([_FakeResponse(status_code=503), _page([_activity(1)])])
    patient = _get.retry_with(wait=wait_none(), stop=stop_after_attempt(3))
    payload = patient(session, "https://fake/activity.json", {"a": 1})
    assert payload["activities"][0]["activity_id"] == 1
    assert len(session.calls) == 2


def test_retries_eventually_give_up_rather_than_loop_forever() -> None:
    session = _FakeSession([_FakeResponse(status_code=500) for _ in range(4)])
    patient = _get.retry_with(wait=wait_none(), stop=stop_after_attempt(4))
    with pytest.raises(_RetryableHTTPError):
        patient(session, "https://fake/activity.json", None)
    assert len(session.calls) == 4


@pytest.mark.parametrize("error", [requests.Timeout, requests.ConnectionError])
def test_network_errors_are_retried(error: type[Exception]) -> None:
    attempts: list[int] = []

    class _Flaky:
        def __init__(self) -> None:
            self.headers: dict[str, str] = {}

        def get(self, url: str, params: Any = None, timeout: float = 0) -> Any:
            attempts.append(1)
            if len(attempts) < 2:
                raise error("boom")
            return _page([_activity(1)])

    patient = _get.retry_with(wait=wait_none(), stop=stop_after_attempt(3))
    payload = patient(_Flaky(), "https://fake/activity.json", None)
    assert payload["activities"][0]["activity_id"] == 1
    assert len(attempts) == 2


# --------------------------------------------------------------------------------------
# The organism guard
# --------------------------------------------------------------------------------------


def test_contaminated_results_raise_and_name_the_contaminants() -> None:
    """The error message must identify what came back, or debugging is guesswork."""
    frame = pd.DataFrame({"target_organism": [ORGANISM] + ["Homo sapiens"] * 19})
    with pytest.raises(FilterNotAppliedError) as excinfo:
        assert_filter_applied(frame, target_organism=ORGANISM)
    message = str(excinfo.value)
    assert "Homo sapiens" in message
    assert "5.0%" in message


def test_all_null_organisms_raise_because_the_filter_cannot_be_verified() -> None:
    """Unverifiable is not the same as fine, and must not be treated as fine."""
    frame = pd.DataFrame({"target_organism": [None, None, None]})
    with pytest.raises(FilterNotAppliedError, match="cannot be verified"):
        assert_filter_applied(frame, target_organism=ORGANISM)


def test_an_empty_frame_is_not_a_filter_failure() -> None:
    assert_filter_applied(empty_raw_frame(), target_organism=ORGANISM)


def test_case_and_whitespace_differences_are_tolerated() -> None:
    frame = pd.DataFrame({"target_organism": ["  plasmodium FALCIPARUM  "] * 10})
    assert_filter_applied(frame, target_organism=ORGANISM)


@pytest.mark.boundary
def test_the_threshold_boundary_is_inclusive() -> None:
    """At exactly the threshold the data must be accepted, just below it refused.

    Pinned because the tolerance exists for a reason -- ChEMBL leaves the organism null
    on a few legitimate records -- and a drift either way is silent: tighten it and good
    pulls abort, loosen it and contamination gets through.
    """
    matching = int(FILTER_MATCH_THRESHOLD * 100)
    at_threshold = pd.DataFrame(
        {"target_organism": [ORGANISM] * matching + ["Homo sapiens"] * (100 - matching)}
    )
    assert_filter_applied(at_threshold, target_organism=ORGANISM)

    below = pd.DataFrame(
        {"target_organism": [ORGANISM] * (matching - 1) + ["Homo sapiens"] * (101 - matching)}
    )
    with pytest.raises(FilterNotAppliedError):
        assert_filter_applied(below, target_organism=ORGANISM)


def test_nulls_are_excluded_from_the_ratio_not_counted_against_it() -> None:
    frame = pd.DataFrame({"target_organism": [ORGANISM] * 5 + [None] * 50})
    assert_filter_applied(frame, target_organism=ORGANISM)


def test_the_verified_field_is_the_one_that_was_filtered() -> None:
    """Pins the preference order in _normalise_record, which was backwards.

    The endpoint filters on ``target_organism``; ``assay_organism`` is accepted and
    silently ignored.  The normaliser used to prefer ``assay_organism``, which worked
    only because that field is null on every record the endpoint returns -- verified
    over 1,000 live records and all 410,250 of the phase-2 pull -- so the ``or`` always
    fell through to the correct field.  ChEMBL does populate it elsewhere, with
    strain-level values such as "Plasmodium falciparum 3D7", and had it ever appeared
    here the old order would have written it into this column and the guard would have
    aborted a perfectly good pull on a false alarm.
    """
    record = _activity(1)
    record["assay_organism"] = "Plasmodium falciparum 3D7"
    normalised = _normalise_record(record, datetime.now(UTC))
    assert normalised["target_organism"] == ORGANISM

    # The fallback still works when the filtered field is the one that is missing.
    record["target_organism"] = None
    fallback = _normalise_record(record, datetime.now(UTC))
    assert fallback["target_organism"] == "Plasmodium falciparum 3D7"


# --------------------------------------------------------------------------------------
# Value coercion
# --------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("raw", "expected"),
    [("1.5", 1.5), (2, 2.0), (2.5, 2.5), ("", None), (None, None), ("n/a", None), ([], None)],
)
def test_junk_numbers_become_none_rather_than_crashing_the_page(
    raw: Any, expected: float | None
) -> None:
    assert _as_float(raw) == expected


# --------------------------------------------------------------------------------------
# fetch_bioactivity
# --------------------------------------------------------------------------------------


def test_fetch_returns_a_contract_valid_frame() -> None:
    session = _FakeSession([_page([_activity(1), _activity(2)])])
    frame = fetch_bioactivity(target_organism=ORGANISM, session=session)
    assert len(frame) == 2
    assert frame["source"].eq("chembl").all()
    assert set(empty_raw_frame().columns) <= set(frame.columns)


def test_fetch_on_an_empty_result_returns_the_contract_shape_not_none() -> None:
    """Downstream stages must never have to branch on emptiness."""
    session = _FakeSession([_page([])])
    frame = fetch_bioactivity(target_organism=ORGANISM, session=session)
    assert frame.empty
    assert list(frame.columns) == list(empty_raw_frame().columns)


def test_rows_without_a_molecule_identifier_are_dropped() -> None:
    session = _FakeSession([_page([_activity(1), _activity(2, molecule="")])])
    frame = fetch_bioactivity(target_organism=ORGANISM, session=session)
    assert frame["source_record_id"].tolist() == ["1"]


def test_duplicate_source_record_ids_are_collapsed() -> None:
    session = _FakeSession([_page([_activity(1), _activity(1)])])
    frame = fetch_bioactivity(target_organism=ORGANISM, session=session)
    assert len(frame) == 1


def test_fetch_raises_on_contaminated_data_rather_than_returning_it() -> None:
    """The whole point of the guard: wrong-species data must not reach cleaning."""
    session = _FakeSession([_page([_activity(i, organism="Homo sapiens") for i in range(1, 21)])])
    with pytest.raises(FilterNotAppliedError):
        fetch_bioactivity(target_organism=ORGANISM, session=session)


def test_verification_can_be_switched_off_for_tests_only() -> None:
    session = _FakeSession([_page([_activity(i, organism="Homo sapiens") for i in range(1, 21)])])
    frame = fetch_bioactivity(target_organism=ORGANISM, session=session, verify_filter=False)
    assert len(frame) == 20


def test_censored_and_unconverted_rows_survive_ingestion() -> None:
    """Ingestion must land the source faithfully; judgement belongs to cleaning.

    A censored row and a row with no pChEMBL are exactly the records phase 1 lost.  If
    they were filtered here they could never be counted, which is the difference
    between a documented decision and a silent one.
    """
    session = _FakeSession(
        [
            _page(
                [
                    _activity(1, relation=">", pchembl=None, value="50000"),
                    _activity(2, relation=None, pchembl=None, value="1000"),
                ]
            )
        ]
    )
    frame = fetch_bioactivity(target_organism=ORGANISM, session=session)
    assert len(frame) == 2
    assert frame["pchembl_value"].isna().all()
    assert frame["standard_relation"].tolist() == [">", None]


# --------------------------------------------------------------------------------------
# fetch_many_organisms
# --------------------------------------------------------------------------------------


def test_many_organisms_rejects_an_empty_list() -> None:
    with pytest.raises(ValueError, match="organisms must not be empty"):
        fetch_many_organisms([])


def test_many_organisms_concatenates_and_dedupes(monkeypatch: Any) -> None:
    session = _FakeSession(
        [
            _page([_activity(1)]),
            _page([_activity(1), _activity(2)]),  # id 1 repeats across organisms
        ]
    )
    monkeypatch.setattr(chembl, "_session", lambda: session)
    frame = fetch_many_organisms([ORGANISM, ORGANISM])
    assert sorted(frame["source_record_id"]) == ["1", "2"]
    assert session.closed


def test_many_organisms_returns_the_contract_shape_when_all_are_empty(
    monkeypatch: Any,
) -> None:
    session = _FakeSession([_page([]), _page([])])
    monkeypatch.setattr(chembl, "_session", lambda: session)
    frame = fetch_many_organisms([ORGANISM, "Plasmodium vivax"])
    assert frame.empty
    assert list(frame.columns) == list(empty_raw_frame().columns)


def test_many_organisms_closes_the_session_even_when_a_fetch_raises(
    monkeypatch: Any,
) -> None:
    session = _FakeSession([_page([_activity(i, organism="Homo sapiens") for i in range(1, 21)])])
    monkeypatch.setattr(chembl, "_session", lambda: session)
    with pytest.raises(FilterNotAppliedError):
        fetch_many_organisms([ORGANISM])
    assert session.closed, "a leaked session holds a connection open after a failure"


# --------------------------------------------------------------------------------------
# empty_raw_frame
# --------------------------------------------------------------------------------------


def test_empty_raw_frame_matches_the_contract_and_validates() -> None:
    from dse.contracts.schemas import RawBioactivitySchema

    frame = empty_raw_frame()
    assert frame.empty
    assert set(frame.columns) == set(RawBioactivitySchema.to_schema().columns)


class _TruncatingSession(_FakeSession):
    """Raises ChunkedEncodingError on the first call, then behaves normally.

    A body that stops arriving mid-stream is what EBI actually does under load, and it
    is the failure the tuberculosis pull hit on its first attempt.
    """

    def get(self, url: str, params: dict[str, Any] | None = None, timeout: float = 0) -> Any:
        self.calls.append((url, None if params is None else dict(params)))
        if len(self.calls) == 1:
            raise requests.exceptions.ChunkedEncodingError(
                "Connection broken: IncompleteRead(468222 bytes read, 1008955 more expected)"
            )
        if not self._responses:
            raise AssertionError(f"unexpected extra request to {url}")
        return self._responses.pop(0)


def test_a_truncated_body_is_retried_rather_than_fatal() -> None:
    """ChunkedEncodingError must be retryable.

    It is a RequestException but NOT a ConnectionError, so it has to be named in the
    retry predicate explicitly. Before it was, a single truncated page failed an entire
    pull -- and the larger the pull, the likelier that becomes. A GET is idempotent, so
    retrying is safe.
    """
    session = _TruncatingSession([_FakeResponse({"activities": [{"activity_id": 1}]})])
    patient = _get.retry_with(wait=wait_none(), stop=stop_after_attempt(3))
    payload = patient(session, "https://fake/activity.json", {"a": 1})
    assert payload["activities"][0]["activity_id"] == 1
    assert len(session.calls) == 2, "the truncated attempt should have been retried once"


def test_a_truncated_body_still_gives_up_eventually() -> None:
    """Retrying must not become an infinite loop against a permanently broken stream."""

    class _AlwaysTruncates(_FakeSession):
        def get(self, url: str, params: dict[str, Any] | None = None, timeout: float = 0) -> Any:
            self.calls.append((url, None if params is None else dict(params)))
            raise requests.exceptions.ChunkedEncodingError("always broken")

    session = _AlwaysTruncates([])
    patient = _get.retry_with(wait=wait_none(), stop=stop_after_attempt(3))
    with pytest.raises(requests.exceptions.ChunkedEncodingError):
        patient(session, "https://fake/activity.json", None)
    assert len(session.calls) == 3
