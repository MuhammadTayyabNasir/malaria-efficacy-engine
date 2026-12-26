"""Boundary tests for the NASA POWER environmental ingester.

These test what can actually break, not coverage.  The failures this module can have are
silent ones: POWER answers HTTP 200 and puts ``-999.0`` where it has no data, so a naive
average publishes about -400 degrees, and a month POWER never mentioned simply vanishes
from the frame where a later consumer reads its absence as "not requested".  Both would
produce a frame that validates.

Every test mocks the network.  Nothing here touches a live service.
"""

from __future__ import annotations

import calendar
import json
from collections.abc import Iterator, Mapping
from datetime import date
from pathlib import Path
from typing import Any

import pandas as pd
import pytest
import requests

from dse.ingest.environment import (
    MEASUREMENT_COLUMNS,
    POWER_FILL_VALUE,
    POWER_FIRST_YEAR,
    POWER_PARAMETERS,
    EnvironmentSchema,
    GridPoint,
    PowerApiError,
    UnknownRegionError,
    ValueStatus,
    build_environment_table,
    fetch_point_daily,
    monthly_from_daily,
)

pytestmark = pytest.mark.boundary

LAHORE = GridPoint(31.52, 74.35)
REFERENCE = date(2026, 12, 23)


# ----------------------------------------------------------------------------------
# Fakes.  A POWER payload is a flat {"YYYYMMDD": value} map per parameter.
# ----------------------------------------------------------------------------------


def _dates(year: int, month: int) -> Iterator[str]:
    for day in range(1, calendar.monthrange(year, month)[1] + 1):
        yield f"{year}{month:02d}{day:02d}"


def make_payload(
    series: Mapping[str, Mapping[str, float]],
    *,
    fill_value: float = POWER_FILL_VALUE,
    sources: list[str] | None = None,
) -> dict[str, Any]:
    """A POWER-shaped payload.  Any parameter not given is filled with a constant."""
    defaults = {
        "PRECTOTCORR": 1.0,
        "T2M": 20.0,
        "T2M_MAX": 25.0,
        "T2M_MIN": 15.0,
        "RH2M": 50.0,
        "GWETTOP": 0.4,
    }
    keys = next(iter(series.values())).keys() if series else []
    parameter: dict[str, dict[str, float]] = {}
    for code in POWER_PARAMETERS:
        if code in series:
            parameter[code] = dict(series[code])
        else:
            parameter[code] = dict.fromkeys(keys, defaults[code])
    return {
        "type": "Feature",
        "geometry": {"type": "Point", "coordinates": [74.35, 31.52, 209.49]},
        "properties": {"parameter": parameter},
        "header": {"fill_value": fill_value, "sources": sources or ["MERRA2"]},
    }


#: Physically plausible constants, one per POWER parameter.  Using a single number for
#: every parameter would put 10 into soil wetness, which the schema rightly refuses.
PLAUSIBLE: dict[str, float] = {
    "PRECTOTCORR": 2.0,
    "T2M": 24.0,
    "T2M_MAX": 31.0,
    "T2M_MIN": 17.0,
    "RH2M": 62.0,
    "GWETTOP": 0.45,
}


def plausible_days(*day_keys: str) -> dict[str, dict[str, float]]:
    """A complete, in-range series for every parameter over the given days."""
    return {code: dict.fromkeys(day_keys, value) for code, value in PLAUSIBLE.items()}


def flat_year(year: int, **overrides: float) -> dict[str, dict[str, float]]:
    """A complete year of constant values, one series per overridden parameter."""
    keys = [d for month in range(1, 13) for d in _dates(year, month)]
    return {code: dict.fromkeys(keys, value) for code, value in overrides.items()} or {
        "T2M": dict.fromkeys(keys, 20.0)
    }


class FakeResponse:
    def __init__(self, payload: Any, status_code: int = 200, *, text: str = "") -> None:
        self._payload = payload
        self.status_code = status_code
        self.text = text or json.dumps(payload) if payload is not None else text

    @property
    def ok(self) -> bool:
        return 200 <= self.status_code < 300

    def json(self) -> Any:
        if self._payload is None:
            raise ValueError("no JSON body")
        return self._payload


class FakeSession:
    """Stands in for requests.Session.  Counts calls so a cache hit is provable."""

    def __init__(self, *responses: Any, raises: BaseException | None = None) -> None:
        self._responses = list(responses)
        self._raises = raises
        self.headers: dict[str, str] = {}
        self.calls: list[dict[str, Any]] = []
        self.closed = False

    def get(self, url: str, params: Any = None, timeout: float | None = None) -> FakeResponse:
        self.calls.append({"url": url, "params": params, "timeout": timeout})
        if self._raises is not None:
            raise self._raises
        if not self._responses:
            raise AssertionError("FakeSession ran out of responses")
        nxt = self._responses.pop(0)
        return nxt if isinstance(nxt, FakeResponse) else FakeResponse(nxt)

    def close(self) -> None:
        self.closed = True


@pytest.fixture(autouse=True)
def _no_retry_sleep(monkeypatch: pytest.MonkeyPatch) -> None:
    """Keep tenacity's backoff from making the suite wait on deliberate failures."""
    from dse.ingest import environment

    monkeypatch.setattr(environment._get_payload.retry, "sleep", lambda _seconds: None)


# ----------------------------------------------------------------------------------
# A missing month is reported missing, and is never interpolated into existence.
# ----------------------------------------------------------------------------------


def test_month_absent_from_payload_is_reported_missing_not_interpolated() -> None:
    """POWER returning only January must not make February disappear or be guessed.

    Both failure modes are silent.  A dropped row reads downstream as "that month was
    not requested"; an interpolated row reads as a measurement.  Neither is true.
    """
    january = plausible_days(*_dates(2020, 1))
    session = FakeSession(make_payload(january))

    frame = build_environment_table(
        regions={"PAK": [LAHORE]},
        start_year=2020,
        end_year=2020,
        session=session,
        today=REFERENCE,
    )

    assert len(frame) == 12, "every requested month must appear as a row"
    jan = frame[frame["month"] == 1].iloc[0]
    assert jan["value_status"] == ValueStatus.AGGREGATED.value
    assert jan["days_observed"] == 31

    rest = frame[frame["month"] > 1]
    assert (rest["value_status"] == ValueStatus.MISSING.value).all()
    assert (rest["days_observed"] == 0).all()
    for column in MEASUREMENT_COLUMNS:
        assert rest[column].isna().all(), f"{column} was filled in for a month with no data"


def test_interior_gap_is_not_bridged_by_its_neighbours() -> None:
    """January and March present, February absent: February stays absent.

    A month surrounded by data is where interpolation is most tempting and most wrong --
    a dry February between two wet months is exactly the signal the lookback experiment
    is looking for.
    """
    series = plausible_days(*_dates(2020, 1), *_dates(2020, 3))
    session = FakeSession(make_payload(series))

    frame = build_environment_table(
        regions={"PAK": [LAHORE]},
        start_year=2020,
        end_year=2020,
        session=session,
        today=REFERENCE,
    )
    february = frame[frame["month"] == 2].iloc[0]
    assert february["value_status"] == ValueStatus.MISSING.value
    assert pd.isna(february["precip_mm_per_day"])
    assert pd.isna(february["temp_mean_c"])


def test_a_month_of_pure_fill_values_is_missing_not_minus_999() -> None:
    """The trap: ``-999.0`` arrives inside an HTTP 200 and averages to nonsense."""
    keys = list(_dates(2020, 1))
    series = {code: dict.fromkeys(keys, POWER_FILL_VALUE) for code in POWER_PARAMETERS}
    session = FakeSession(make_payload(series))

    frame = build_environment_table(
        regions={"PAK": [LAHORE]},
        start_year=2020,
        end_year=2020,
        session=session,
        today=REFERENCE,
    )
    jan = frame[frame["month"] == 1].iloc[0]
    assert jan["value_status"] == ValueStatus.MISSING.value
    assert jan["days_observed"] == 0
    assert pd.isna(jan["temp_mean_c"])
    assert not (frame["temp_mean_c"].fillna(0) < -100).any()


def test_partial_fill_values_are_excluded_from_the_mean_not_averaged_in() -> None:
    """Thirty days of 20 C and one fill value must still average to 20, not to -11."""
    keys = list(_dates(2020, 1))
    temps = dict.fromkeys(keys, 20.0)
    temps[keys[-1]] = POWER_FILL_VALUE
    session = FakeSession(make_payload({"T2M": temps}))

    frame = build_environment_table(
        regions={"PAK": [LAHORE]},
        start_year=2020,
        end_year=2020,
        session=session,
        today=REFERENCE,
    )
    jan = frame[frame["month"] == 1].iloc[0]
    assert jan["temp_mean_c"] == pytest.approx(20.0)
    assert jan["days_observed"] == 30, "the fill-value day must not count as observed"
    assert jan["days_in_month"] == 31


# ----------------------------------------------------------------------------------
# The measured / aggregated / imputed flag is never wrong.
# ----------------------------------------------------------------------------------


def test_nothing_is_ever_flagged_imputed_or_measured() -> None:
    """This module reduces days to months, so every real value is ``aggregated``.

    ``imputed`` exists in the vocabulary so a consumer that *does* impute shares the
    word; this module must never write it, and must never claim ``measured`` for a figure
    it computed itself.
    """
    session = FakeSession(make_payload(flat_year(2020, T2M=21.0)))
    frame = build_environment_table(
        regions={"PAK": [LAHORE]},
        start_year=2020,
        end_year=2020,
        session=session,
        today=REFERENCE,
    )
    statuses = set(frame["value_status"])
    assert ValueStatus.IMPUTED.value not in statuses
    assert ValueStatus.MEASURED.value not in statuses
    assert statuses <= {ValueStatus.AGGREGATED.value, ValueStatus.MISSING.value}


def test_status_and_measurements_agree_on_every_row() -> None:
    """``missing`` iff no usable day, and a ``missing`` row never carries a number.

    This is the invariant that makes the flag trustworthy: it is checked against the
    measurements themselves, not against the code that set it.
    """
    series = plausible_days(*_dates(2020, 1), *_dates(2020, 7))
    session = FakeSession(make_payload(series))
    frame = build_environment_table(
        regions={"PAK": [LAHORE]},
        start_year=2020,
        end_year=2020,
        session=session,
        today=REFERENCE,
    )
    for row in frame.itertuples():
        is_missing = row.value_status == ValueStatus.MISSING.value
        assert is_missing == (row.days_observed == 0)
        values = [getattr(row, column) for column in MEASUREMENT_COLUMNS]
        if is_missing:
            assert all(pd.isna(v) for v in values), "a missing month carries a number"
        else:
            assert not any(pd.isna(v) for v in values), "an aggregated month has a hole"


def test_region_month_is_only_as_complete_as_its_thinnest_point() -> None:
    """Two points, one with a short month: the region reports the shorter count.

    Claiming thirty-one days because the first point had thirty-one would overstate how
    much of the region was actually observed.
    """
    full = plausible_days(*_dates(2020, 1))
    short = plausible_days(*list(_dates(2020, 1))[:5])
    session = FakeSession(make_payload(full), make_payload(short))

    frame = build_environment_table(
        regions={"PAK": [LAHORE, GridPoint(25.0, 68.0)]},
        start_year=2020,
        end_year=2020,
        session=session,
        today=REFERENCE,
    )
    jan = frame[frame["month"] == 1].iloc[0]
    assert jan["days_observed"] == 5
    assert jan["grid_points"] == 2


# ----------------------------------------------------------------------------------
# The diurnal range is the mean daily swing, not the monthly extreme spread.
# ----------------------------------------------------------------------------------


def test_diurnal_range_is_the_mean_daily_swing_not_the_monthly_extreme_spread() -> None:
    """The main technical finding of the research, pinned as a regression test.

    POWER's *monthly* T2M_MAX/T2M_MIN are the month's extremes.  One hot day in an
    otherwise mild month would make the extreme spread 30 C while the mean daily swing
    stays near 10 C.  The parasite's development inside the mosquito responds to the
    daily swing, so computing it from the extremes would be wrong by about a factor of
    two.
    """
    keys = list(_dates(2020, 1))
    highs = dict.fromkeys(keys, 25.0)
    lows = dict.fromkeys(keys, 15.0)
    highs[keys[0]] = 40.0  # one hot day
    lows[keys[1]] = 10.0  # one cold night
    session = FakeSession(make_payload({"T2M_MAX": highs, "T2M_MIN": lows}))

    frame = build_environment_table(
        regions={"PAK": [LAHORE]},
        start_year=2020,
        end_year=2020,
        session=session,
        today=REFERENCE,
    )
    observed = float(frame[frame["month"] == 1]["temp_diurnal_range_c"].iloc[0])

    daily_swings = [highs[k] - lows[k] for k in keys]
    assert observed == pytest.approx(sum(daily_swings) / len(daily_swings))
    extreme_spread = max(highs.values()) - min(lows.values())
    assert extreme_spread == pytest.approx(30.0)
    assert observed < extreme_spread / 2, "the extreme spread leaked into the diurnal range"


# ----------------------------------------------------------------------------------
# Out-of-range years are refused at the boundary.
# ----------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("start_year", "end_year", "fragment"),
    [
        (POWER_FIRST_YEAR - 1, POWER_FIRST_YEAR, "before POWER's record"),
        (1900, 1901, "before POWER's record"),
        (2020, REFERENCE.year + 1, "in the future"),
        (REFERENCE.year + 5, REFERENCE.year + 6, "in the future"),
        (2020, 2019, "is after end_year"),
    ],
)
def test_out_of_range_years_are_refused(start_year: int, end_year: int, fragment: str) -> None:
    session = FakeSession()
    with pytest.raises(ValueError, match=fragment):
        build_environment_table(
            regions={"PAK": [LAHORE]},
            start_year=start_year,
            end_year=end_year,
            session=session,
            today=REFERENCE,
        )
    assert session.calls == [], "a rejected year range must not reach the network"


@pytest.mark.parametrize("year", [POWER_FIRST_YEAR, REFERENCE.year])
def test_years_on_the_boundary_are_accepted(year: int) -> None:
    """1981 and the current year are inside the record, not outside it."""
    session = FakeSession(make_payload(flat_year(year, T2M=20.0)))
    frame = build_environment_table(
        regions={"PAK": [LAHORE]},
        start_year=year,
        end_year=year,
        session=session,
        today=REFERENCE,
    )
    assert set(frame["year"]) == {year}


def test_year_bound_follows_the_clock_not_a_hardcoded_literal() -> None:
    """With ``today`` in 2030, 2029 is history and must be allowed."""
    session = FakeSession(make_payload(flat_year(2029, T2M=20.0)))
    frame = build_environment_table(
        regions={"PAK": [LAHORE]},
        start_year=2029,
        end_year=2029,
        session=session,
        today=date(2030, 6, 1),
    )
    assert len(frame) == 12


# ----------------------------------------------------------------------------------
# Region codes that do not exist produce a clear error.
# ----------------------------------------------------------------------------------


def test_unknown_region_code_raises_with_the_known_codes_listed() -> None:
    session = FakeSession()
    with pytest.raises(UnknownRegionError) as excinfo:
        build_environment_table(
            regions={"PAK": [LAHORE]},
            start_year=2020,
            end_year=2020,
            region_codes=["NGA"],
            session=session,
            today=REFERENCE,
        )
    message = str(excinfo.value)
    assert "NGA" in message
    assert "PAK" in message, "the error must say which codes are known"
    assert session.calls == []


def test_empty_regions_mapping_is_refused_rather_than_returning_an_empty_frame() -> None:
    with pytest.raises(ValueError, match="regions is empty"):
        build_environment_table(
            regions={}, start_year=2020, end_year=2020, session=FakeSession(), today=REFERENCE
        )


def test_region_with_no_sampling_points_is_refused() -> None:
    with pytest.raises(ValueError, match="empty list of sampling points"):
        build_environment_table(
            regions={"PAK": []},
            start_year=2020,
            end_year=2020,
            session=FakeSession(),
            today=REFERENCE,
        )


@pytest.mark.parametrize("code", ["P", "TOOLONGCODE"])
def test_region_codes_outside_who_gho_length_bounds_are_refused(code: str) -> None:
    """Keeping the 2-8 character bound aligned with who_gho.py is what makes the join
    on ``(region_code, year)`` meaningful rather than coincidental."""
    with pytest.raises(UnknownRegionError, match="characters to match who_gho"):
        build_environment_table(
            regions={code: [LAHORE]},
            start_year=2020,
            end_year=2020,
            session=FakeSession(),
            today=REFERENCE,
        )


@pytest.mark.parametrize(
    "point", [GridPoint(91.0, 0.0), GridPoint(-91.0, 0.0), GridPoint(0.0, 181.0)]
)
def test_points_off_the_globe_are_refused_before_any_request(point: GridPoint) -> None:
    session = FakeSession()
    with pytest.raises(ValueError, match="must be in"):
        fetch_point_daily(point, 2020, 2020, session=session)
    assert session.calls == []


# ----------------------------------------------------------------------------------
# The cache returns the same frame as a fresh fetch, and makes no second request.
# ----------------------------------------------------------------------------------


def test_cache_returns_the_same_frame_as_a_fresh_fetch(tmp_path: Path) -> None:
    payload = make_payload(flat_year(2020, T2M=19.5, PRECTOTCORR=3.25))

    fresh_session = FakeSession(payload)
    fresh = build_environment_table(
        regions={"PAK": [LAHORE]},
        start_year=2020,
        end_year=2020,
        cache_dir=tmp_path,
        session=fresh_session,
        today=REFERENCE,
    )
    assert len(fresh_session.calls) == 1

    # A session with no responses left: any network access at all raises.
    cached_session = FakeSession()
    cached = build_environment_table(
        regions={"PAK": [LAHORE]},
        start_year=2020,
        end_year=2020,
        cache_dir=tmp_path,
        session=cached_session,
        today=REFERENCE,
    )
    assert cached_session.calls == [], "a cache hit must not touch the network"
    pd.testing.assert_frame_equal(fresh, cached)


def test_a_different_year_range_is_a_different_cache_entry(tmp_path: Path) -> None:
    """A re-run that asks for more years must not be served the narrower cached answer."""
    session = FakeSession(
        make_payload(flat_year(2020, T2M=19.0)), make_payload(flat_year(2019, T2M=18.0))
    )
    build_environment_table(
        regions={"PAK": [LAHORE]},
        start_year=2020,
        end_year=2020,
        cache_dir=tmp_path,
        session=session,
        today=REFERENCE,
    )
    build_environment_table(
        regions={"PAK": [LAHORE]},
        start_year=2019,
        end_year=2019,
        cache_dir=tmp_path,
        session=session,
        today=REFERENCE,
    )
    assert len(session.calls) == 2
    assert len(list(tmp_path.glob("power-daily-*.json"))) == 2


def test_a_corrupt_cache_file_is_refetched_not_trusted(tmp_path: Path) -> None:
    """A truncated cache file must not become a truncated frame."""
    from dse.ingest import environment

    path = environment._cache_path(tmp_path, LAHORE, 2020, 2020)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("{not json", encoding="utf-8")

    session = FakeSession(make_payload(flat_year(2020, T2M=20.0)))
    frame = fetch_point_daily(LAHORE, 2020, 2020, cache_dir=tmp_path, session=session)
    assert len(session.calls) == 1
    assert len(frame) == 366  # 2020 is a leap year


def test_no_cache_file_is_written_when_caching_is_disabled(tmp_path: Path) -> None:
    session = FakeSession(make_payload(flat_year(2020, T2M=20.0)))
    fetch_point_daily(LAHORE, 2020, 2020, cache_dir=None, session=session)
    assert list(tmp_path.iterdir()) == []


# ----------------------------------------------------------------------------------
# Network trouble fails loudly; it never becomes an empty or partial frame.
# ----------------------------------------------------------------------------------


@pytest.mark.parametrize(
    "error",
    [
        requests.ConnectionError("name resolution failed"),
        requests.Timeout("timed out"),
        requests.TooManyRedirects("redirect loop"),
    ],
)
def test_transport_failure_raises_power_api_error(error: Exception) -> None:
    session = FakeSession(raises=error)
    with pytest.raises(PowerApiError):
        build_environment_table(
            regions={"PAK": [LAHORE]},
            start_year=2020,
            end_year=2020,
            session=session,
            today=REFERENCE,
        )


@pytest.mark.parametrize("status", [401, 404, 422, 429, 500, 503])
def test_http_error_status_raises_with_the_status_in_the_message(status: int) -> None:
    session = FakeSession(FakeResponse({"detail": "nope"}, status_code=status))
    with pytest.raises(PowerApiError, match=str(status)):
        build_environment_table(
            regions={"PAK": [LAHORE]},
            start_year=2020,
            end_year=2020,
            session=session,
            today=REFERENCE,
        )


def test_non_json_body_raises_rather_than_returning_nothing() -> None:
    session = FakeSession(FakeResponse(None, status_code=200, text="<html>maintenance</html>"))
    with pytest.raises(PowerApiError, match="non-JSON"):
        fetch_point_daily(LAHORE, 2020, 2020, session=session)


@pytest.mark.parametrize(
    ("payload", "fragment"),
    [
        ({"properties": {}}, "no properties.parameter"),
        ({"properties": {"parameter": {}}}, "carries no parameters"),
        ({"header": {}}, "no properties.parameter"),
    ],
)
def test_malformed_payload_raises_instead_of_producing_an_empty_frame(
    payload: dict[str, Any], fragment: str
) -> None:
    session = FakeSession(payload)
    with pytest.raises(PowerApiError, match=fragment):
        fetch_point_daily(LAHORE, 2020, 2020, session=session)


def test_a_payload_missing_one_parameter_is_refused() -> None:
    """A silent parameter drop would leave a column of NaN that looks like missing data.

    POWER answers 200 for a parameter it does not recognise, so this is the failure mode
    a renamed parameter code would actually produce.
    """
    payload = make_payload(flat_year(2020, T2M=20.0))
    del payload["properties"]["parameter"]["GWETTOP"]
    session = FakeSession(payload)
    with pytest.raises(PowerApiError, match=r"missing parameters.*GWETTOP"):
        fetch_point_daily(LAHORE, 2020, 2020, session=session)


def test_unparseable_date_keys_are_refused() -> None:
    series = {code: {"not-a-date": 1.0} for code in POWER_PARAMETERS}
    session = FakeSession(make_payload(series))
    with pytest.raises(PowerApiError, match="unparseable date keys"):
        fetch_point_daily(LAHORE, 2020, 2020, session=session)


# ----------------------------------------------------------------------------------
# Contract and provenance.
# ----------------------------------------------------------------------------------


def test_frame_satisfies_its_own_schema_and_is_uniquely_keyed() -> None:
    session = FakeSession(
        make_payload(flat_year(2020, T2M=20.0)), make_payload(flat_year(2020, T2M=22.0))
    )
    frame = build_environment_table(
        regions={"PAK": [LAHORE], "NGA": [GridPoint(9.0, 8.0)]},
        start_year=2020,
        end_year=2020,
        session=session,
        today=REFERENCE,
    )
    EnvironmentSchema.validate(frame)
    assert not frame.duplicated(subset=["region_code", "year", "month"]).any()
    assert len(frame) == 24


def test_source_string_records_the_archive_that_answered() -> None:
    """Recent POWER daily data comes from GEOS-IT, not MERRA-2.  The row must say which."""
    session = FakeSession(make_payload(flat_year(2020, T2M=20.0), sources=["GEOSIT", "POWER"]))
    frame = build_environment_table(
        regions={"PAK": [LAHORE]},
        start_year=2020,
        end_year=2020,
        session=session,
        today=REFERENCE,
    )
    assert frame["source"].str.contains("GEOSIT").all()
    assert frame["source"].str.contains("NASA POWER").all()


def test_payload_fill_value_overrides_the_module_constant() -> None:
    """POWER states its fill value per response; trusting the response is safer."""
    keys = list(_dates(2020, 1))
    temps = dict.fromkeys(keys, -888.0)
    session = FakeSession(make_payload({"T2M": temps}, fill_value=-888.0))
    frame = build_environment_table(
        regions={"PAK": [LAHORE]},
        start_year=2020,
        end_year=2020,
        session=session,
        today=REFERENCE,
    )
    assert pd.isna(frame[frame["month"] == 1]["temp_mean_c"].iloc[0])


def test_monthly_from_daily_on_an_empty_frame_returns_an_empty_frame_not_an_error() -> None:
    empty = monthly_from_daily(pd.DataFrame())
    assert empty.empty
    assert "days_observed" in empty.columns
