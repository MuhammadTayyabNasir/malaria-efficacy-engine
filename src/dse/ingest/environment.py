"""Environmental covariates: the mosquito-pressure half of "will this drug work here?".

Malaria incidence is downstream of transmission, and transmission is downstream of the
mosquito.  *Anopheles* needs standing water to breed in and a particular temperature and
humidity band to survive in; the malaria parasite's own development *inside* the mosquito
is temperature-dependent too.  None of that is visible in a yearly country incidence
figure, so this module adds the climate drivers at **monthly** resolution.

Why monthly, and why that is evidence rather than tuning
--------------------------------------------------------
The framework is built to ask which lookback window best explains treatment outcome --
one month, one year, five years, ten.  That answer is a *finding*, not a hyperparameter:
a signal that peaks at one month is mosquito breeding responding to rain and heat, while
a signal that only shows up at ten years is drug resistance evolving.  Without monthly
covariates the short-window arm of that comparison cannot be run at all.

The source, and why this one
----------------------------
NASA POWER's **daily** point API (``power.larc.nasa.gov``).  The full comparison lives in
``docs/ENVIRONMENTAL_DATA.md``; the short version is that POWER is the only candidate
that gives every variable we need, by point, with **no account, no registration form and
no personal details**, and without pulling a raster/GIS stack into the project.  ERA5 --
the source the literature standardises on -- was verified to return HTTP 401
"authentication required" and is therefore unavailable to automated use here.

Why the *daily* endpoint and not the monthly one
------------------------------------------------
POWER's monthly ``T2M_MAX``/``T2M_MIN`` are the monthly **extremes**, not the mean daily
maximum and minimum.  Subtracting them gives the monthly temperature extreme range, which
is not the *diurnal* temperature range transmission models need, and is wrong by roughly
a factor of two.  The diurnal range has to be the mean over the month of each day's
(max - min), so the daily series is the only correct input.

Aggregation: what it is, and what it loses
------------------------------------------
Two reductions happen here, both unweighted arithmetic means, both documented because a
later reader must not be able to mistake them for something better:

1. **Day -> month**, per sample point.  Only days POWER actually reported are averaged.
2. **Point -> region**, per month.  An unweighted mean over the sample points the caller
   supplies for that region code.

**What this loses.**  A country mean over a country that spans a desert and a river delta
is close to meaningless for mosquito breeding.  The delta breeds mosquitoes year round,
the desert breeds none, the mean describes neither -- and because mosquito pressure is
not linear in rainfall or temperature, averaging the *input* is not the same as averaging
the *pressure*.  The mean is unweighted by population and unweighted by area, so four
sample points weight four quarters of a country equally however many people or hectares
each covers.  ``grid_points`` is carried on every row so a consumer can see how thin the
sampling was.  Sub-national region codes, or population-weighted sampling, are the fix;
until then this is a documented approximation, not a measurement of the region.

No geography is invented here
-----------------------------
POWER is a *point* API and ``who_gho.py`` keys on ISO3-style ``region_code``.  Nothing in
this repository maps one to the other, so this module **requires the caller to supply the
sample points per region** and raises on an unknown region code.  Shipping a coordinate
table assembled from memory would be fabricated data wearing a schema.  Region codes are
kept identical to ``who_gho.py`` so the two tables join on ``(region_code, year)``; this
table adds ``month``, which is strictly finer, so a yearly join is an explicit
group-and-reduce over months and never a silent broadcast.

Missing data is never invented
------------------------------
At the edge of its record POWER returns ``-999.0`` fill values *inside* an HTTP 200
response.  Averaging such a month would publish roughly -400 degrees, or worse, something
merely odd-looking.  Fill values become NaN before any arithmetic, a month with no usable
days is emitted with ``value_status == "missing"`` and null measurements, and a month with
some days missing says so through ``days_observed`` versus ``days_in_month``.  Nothing is
interpolated and nothing is forward-filled.
"""

from __future__ import annotations

import calendar
import hashlib
import json
import logging
from collections.abc import Iterable, Mapping, Sequence
from datetime import UTC, date
from enum import StrEnum
from pathlib import Path
from typing import Any, Final, NamedTuple

import numpy as np
import pandas as pd
import pandera.pandas as pa
import requests
from pandera.typing import Series
from tenacity import retry, retry_if_exception_type, stop_after_attempt, wait_exponential

logger = logging.getLogger(__name__)

POWER_DAILY_URL: Final[str] = "https://power.larc.nasa.gov/api/temporal/daily/point"

#: POWER substitutes this for a value it does not have, inside a 200 response.
POWER_FILL_VALUE: Final[float] = -999.0

#: First year of POWER's meteorological record (MERRA-2 starts 1 January 1981).
POWER_FIRST_YEAR: Final[int] = 1981

#: POWER publishes no licence text on its home page, its monthly API page or its docs
#: landing page (checked 23 December 2026), and NASA's formal data-use policy page
#: returned HTTP 403.  Rather than assert a licence we could not read, the provenance
#: string says exactly what is known.  See docs/ENVIRONMENTAL_DATA.md.
POWER_LICENCE: Final[str] = "NASA/POWER; no licence statement located 2026-12-23"

POWER_TIMEOUT: Final[float] = 120.0

#: POWER's documented cap on parameters per point request.
POWER_MAX_PARAMETERS: Final[int] = 20

#: ``community=AG`` is POWER's agroclimatology community, which is the one that carries
#: the soil-wetness and humidity parameters this module needs.
POWER_COMMUNITY: Final[str] = "AG"

_USER_AGENT: Final[str] = "dse-malaria/0.1 (academic research; contact via repository)"

#: POWER parameter code -> the column name this module publishes it under.
#:
#: ``GWETTOP`` is surface soil wetness, dimensionless 0-1.  It is a **proxy for standing
#: water, not a measurement of water bodies**: it says how saturated the top soil layer
#: is, not whether there is a pond a mosquito could breed in.  No open product gives
#: water-body extent by region and month without a GIS pipeline; this is the honest
#: stand-in and is labelled as one.
POWER_PARAMETERS: Final[Mapping[str, str]] = {
    "PRECTOTCORR": "precip_mm_per_day",
    "T2M": "temp_mean_c",
    "T2M_MAX": "_t2m_max",
    "T2M_MIN": "_t2m_min",
    "RH2M": "humidity_pct",
    "GWETTOP": "soil_wetness_top",
}

#: Columns the schema publishes as measurements, in order.
MEASUREMENT_COLUMNS: Final[tuple[str, ...]] = (
    "precip_mm_per_day",
    "temp_mean_c",
    "temp_diurnal_range_c",
    "humidity_pct",
    "soil_wetness_top",
)

#: Matches ``who_gho.py``'s region_code field exactly, so the two tables can be joined.
REGION_CODE_MIN_LEN: Final[int] = 2
REGION_CODE_MAX_LEN: Final[int] = 8

ENV_YEAR_MIN: Final[int] = POWER_FIRST_YEAR
#: Upper bound in the *schema*.  The upper bound on a *request* is the current year, which
#: is checked separately in :func:`build_environment_table` because it moves.
ENV_YEAR_MAX: Final[int] = 2100

LATITUDE_MIN: Final[float] = -90.0
LATITUDE_MAX: Final[float] = 90.0
LONGITUDE_MIN: Final[float] = -180.0
LONGITUDE_MAX: Final[float] = 180.0

#: Physical sanity bounds.  These are boundary values the test suite enumerates, so
#: changing one breaks a test on purpose.
TEMP_MIN_C: Final[float] = -90.0
TEMP_MAX_C: Final[float] = 60.0
DIURNAL_RANGE_MAX_C: Final[float] = 60.0
HUMIDITY_MIN: Final[float] = 0.0
HUMIDITY_MAX: Final[float] = 100.0
WETNESS_MIN: Final[float] = 0.0
WETNESS_MAX: Final[float] = 1.0


class PowerApiError(RuntimeError):
    """Raised when POWER is unreachable or returns a payload we cannot trust.

    Raised rather than returning an empty frame on purpose: an empty frame validates
    against the schema and looks like "this region has no weather", which is never true.
    """


class UnknownRegionError(KeyError):
    """Raised when a caller asks for a region code with no sampling points supplied."""


class ValueStatus(StrEnum):
    """Provenance of every published value, mirroring ``who_gho.py``'s discipline.

    ``MEASURED`` is reserved: POWER publishes no monthly figure this module takes
    verbatim, so nothing here is currently emitted as measured.  It exists so a future
    source that *does* publish a month directly has a truthful label available, instead
    of being squeezed into ``AGGREGATED``.
    """

    #: Taken verbatim from the source at the published resolution.
    MEASURED = "measured"
    #: Reduced from finer source values (days, grid points) by a documented mean.
    AGGREGATED = "aggregated"
    #: Filled in by us.  Never written by this module; present so the vocabulary is
    #: shared with any consumer that does impute, and so a test can assert its absence.
    IMPUTED = "imputed"
    #: The source had no usable value.  Measurements are null and stay null.
    MISSING = "missing"


class GridPoint(NamedTuple):
    """One POWER sample point.  POWER resolves it to its own 0.5 x 0.625 degree cell."""

    latitude: float
    longitude: float


class EnvironmentSchema(pa.DataFrameModel):
    """One row per ``(region_code, year, month)``.

    Defined here rather than in ``dse.contracts.schemas`` so this module owns its own
    contract; promoting it is a deliberate later step, not an accident of import order.
    """

    region_code: Series[str] = pa.Field(
        nullable=False,
        str_length={"min_value": REGION_CODE_MIN_LEN, "max_value": REGION_CODE_MAX_LEN},
    )
    year: Series[int] = pa.Field(ge=ENV_YEAR_MIN, le=ENV_YEAR_MAX, nullable=False)
    month: Series[int] = pa.Field(ge=1, le=12, nullable=False)
    precip_mm_per_day: Series[float] = pa.Field(ge=0.0, nullable=True)
    temp_mean_c: Series[float] = pa.Field(ge=TEMP_MIN_C, le=TEMP_MAX_C, nullable=True)
    temp_diurnal_range_c: Series[float] = pa.Field(ge=0.0, le=DIURNAL_RANGE_MAX_C, nullable=True)
    humidity_pct: Series[float] = pa.Field(ge=HUMIDITY_MIN, le=HUMIDITY_MAX, nullable=True)
    soil_wetness_top: Series[float] = pa.Field(ge=WETNESS_MIN, le=WETNESS_MAX, nullable=True)
    value_status: Series[str] = pa.Field(isin=[s.value for s in ValueStatus], nullable=False)
    days_observed: Series[int] = pa.Field(ge=0, le=31, nullable=False)
    days_in_month: Series[int] = pa.Field(ge=28, le=31, nullable=False)
    grid_points: Series[int] = pa.Field(ge=1, nullable=False)
    source: Series[str] = pa.Field(nullable=False)

    class Config:
        strict = "filter"
        coerce = True
        # pandera's metaclass requires plain mutable literals here and rejects ClassVar
        # annotations, which is why pyproject already grants this exemption to
        # dse/contracts/schemas.py.  Same constraint, same reason.
        unique = ["region_code", "year", "month"]  # noqa: RUF012


# ----------------------------------------------------------------------------------
# Fetching
# ----------------------------------------------------------------------------------


def _validate_point(point: GridPoint) -> None:
    if not LATITUDE_MIN <= point.latitude <= LATITUDE_MAX:
        raise ValueError(
            f"latitude must be in [{LATITUDE_MIN}, {LATITUDE_MAX}], got {point.latitude}"
        )
    if not LONGITUDE_MIN <= point.longitude <= LONGITUDE_MAX:
        raise ValueError(
            f"longitude must be in [{LONGITUDE_MIN}, {LONGITUDE_MAX}], got {point.longitude}"
        )


def _cache_path(cache_dir: Path, point: GridPoint, start_year: int, end_year: int) -> Path:
    """Content-addressed cache file for one point-and-year-range request.

    The key is a hash of the request, so a changed parameter list or year range is a
    different file rather than a stale hit.  Only verbatim upstream payloads are ever
    written here; nothing synthesised goes into this directory, so a file found in it is
    always real POWER output.
    """
    key = json.dumps(
        {
            "lat": round(point.latitude, 4),
            "lon": round(point.longitude, 4),
            "start": start_year,
            "end": end_year,
            "parameters": sorted(POWER_PARAMETERS),
            "community": POWER_COMMUNITY,
        },
        sort_keys=True,
    )
    digest = hashlib.sha256(key.encode("utf-8")).hexdigest()[:20]
    return cache_dir / f"power-daily-{digest}.json"


@retry(
    retry=retry_if_exception_type((requests.Timeout, requests.ConnectionError)),
    wait=wait_exponential(multiplier=2, min=2, max=30),
    stop=stop_after_attempt(4),
    reraise=True,
)
def _get_payload(
    point: GridPoint, start_year: int, end_year: int, session: requests.Session | None
) -> dict[str, Any]:
    """One HTTP call to POWER.  Raises rather than degrading."""
    params = {
        "parameters": ",".join(sorted(POWER_PARAMETERS)),
        "community": POWER_COMMUNITY,
        "latitude": f"{point.latitude}",
        "longitude": f"{point.longitude}",
        "start": f"{start_year}0101",
        "end": f"{end_year}1231",
        "format": "JSON",
    }
    owns = session is None
    session = session or requests.Session()
    session.headers.update({"Accept": "application/json", "User-Agent": _USER_AGENT})
    try:
        response = session.get(POWER_DAILY_URL, params=params, timeout=POWER_TIMEOUT)
    except (requests.Timeout, requests.ConnectionError):
        raise
    except requests.RequestException as exc:
        raise PowerApiError(f"POWER request failed for {point}: {exc}") from exc
    finally:
        if owns:
            session.close()

    if not response.ok:
        raise PowerApiError(
            f"POWER returned HTTP {response.status_code} for {point} "
            f"({start_year}-{end_year}): {response.text[:200]}"
        )
    try:
        payload: dict[str, Any] = response.json()
    except ValueError as exc:
        raise PowerApiError(f"POWER returned non-JSON for {point}: {exc}") from exc
    return payload


def fetch_point_daily(
    point: GridPoint,
    start_year: int,
    end_year: int,
    *,
    cache_dir: Path | str | None = None,
    session: requests.Session | None = None,
) -> pd.DataFrame:
    """Daily series for one point: one row per date, one column per parameter.

    Caches the verbatim POWER payload under ``cache_dir`` so a re-run does not
    re-download.  A cache hit returns the identical frame a fresh fetch would: the cache
    holds the raw response, and every transformation happens after the read, so there is
    no second code path for cached data to drift along.

    Fill values (``-999.0``) are converted to NaN here, before any arithmetic can touch
    them.  Every transport failure -- timeout, refused connection, HTTP error, unparseable
    body -- is raised as :class:`PowerApiError`; this function never returns a short
    frame and never substitutes a value for one it could not fetch.
    """
    _validate_point(point)
    if start_year > end_year:
        raise ValueError(f"start_year {start_year} is after end_year {end_year}")

    payload: dict[str, Any] | None = None
    path: Path | None = None
    if cache_dir is not None:
        path = _cache_path(Path(cache_dir), point, start_year, end_year)
        if path.is_file():
            try:
                payload = json.loads(path.read_text(encoding="utf-8"))
            except (OSError, ValueError) as exc:
                logger.warning("Discarding unreadable POWER cache %s: %s", path, exc)
                payload = None
            else:
                logger.debug("POWER cache hit %s", path)

    if payload is None:
        try:
            payload = _get_payload(point, start_year, end_year, session)
        except (requests.Timeout, requests.ConnectionError) as exc:
            # Retries are already exhausted by the time this is reached.  Converting to
            # PowerApiError is what makes the failure loud *in this project's own
            # vocabulary*: a caller catching PowerApiError catches every way the fetch
            # can fail, so there is no path on which a transport error quietly becomes
            # an empty frame somewhere up the stack.
            raise PowerApiError(
                f"POWER is unreachable for {point} ({start_year}-{end_year}) after "
                f"retries: {exc!r}. No frame is returned: a partial or empty "
                f"environment table would validate and read as 'this region has no "
                f"weather', which is never true."
            ) from exc
        if path is not None:
            _write_cache(path, payload)

    return _payload_to_daily_frame(payload, point)


def _write_cache(path: Path, payload: dict[str, Any]) -> None:
    """Write the payload atomically, so an interrupted run leaves no half file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(payload), encoding="utf-8")
    tmp.replace(path)


def _payload_to_daily_frame(payload: Mapping[str, Any], point: GridPoint) -> pd.DataFrame:
    """Turn one POWER payload into a tidy daily frame, fill values already NaN."""
    try:
        parameters = payload["properties"]["parameter"]
    except (KeyError, TypeError) as exc:
        raise PowerApiError(
            f"POWER payload for {point} has no properties.parameter: {exc}"
        ) from exc
    if not isinstance(parameters, Mapping) or not parameters:
        raise PowerApiError(f"POWER payload for {point} carries no parameters")

    missing = set(POWER_PARAMETERS) - set(parameters)
    if missing:
        raise PowerApiError(f"POWER payload for {point} is missing parameters: {sorted(missing)}")

    # The payload's own fill value wins over our constant: POWER states it per response.
    header = payload.get("header")
    fill = POWER_FILL_VALUE
    if isinstance(header, Mapping):
        fill = float(header.get("fill_value", POWER_FILL_VALUE))

    columns: dict[str, pd.Series] = {}
    for code, column in POWER_PARAMETERS.items():
        series = pd.Series(parameters[code], dtype="float64")
        columns[column] = series.where(series != fill)

    frame = pd.DataFrame(columns)
    frame.index = pd.to_datetime(frame.index, format="%Y%m%d", errors="coerce")
    if frame.index.isna().any():
        raise PowerApiError(f"POWER payload for {point} has unparseable date keys")

    frame["latitude"] = point.latitude
    frame["longitude"] = point.longitude
    frame["source_archive"] = _source_archive(payload)
    return frame.sort_index()


def _source_archive(payload: Mapping[str, Any]) -> str:
    """Which archive answered.  Recent daily data comes from GEOS-IT, not MERRA-2."""
    header = payload.get("header")
    if isinstance(header, Mapping):
        sources = header.get("sources")
        if isinstance(sources, Iterable) and not isinstance(sources, str | bytes):
            names = sorted(str(s) for s in sources)
            if names:
                return "+".join(names)
    return "unknown"


# ----------------------------------------------------------------------------------
# Aggregation
# ----------------------------------------------------------------------------------


def monthly_from_daily(daily: pd.DataFrame) -> pd.DataFrame:
    """Reduce one point's daily series to one row per ``(year, month)``.

    ``temp_diurnal_range_c`` is the mean over the month of each day's
    (``T2M_MAX`` - ``T2M_MIN``), which is the *diurnal* range.  It is deliberately not
    (monthly max - monthly min): POWER's monthly extremes differ from the mean daily
    swing by roughly a factor of two, and the parasite's development inside the mosquito
    responds to the daily swing.

    Days POWER did not report are excluded from the mean rather than treated as zero.
    ``days_observed`` counts days with a usable value for *every* measurement, so a
    consumer can see how complete the month was without re-deriving it.
    """
    if daily.empty:
        return _empty_monthly_frame()

    frame = daily.copy()
    frame["temp_diurnal_range_c"] = frame["_t2m_max"] - frame["_t2m_min"]
    frame["year"] = frame.index.year
    frame["month"] = frame.index.month

    complete = frame[list(MEASUREMENT_COLUMNS)].notna().all(axis=1)
    frame["_complete"] = complete

    grouped = frame.groupby(["year", "month"], as_index=False)
    monthly = grouped[list(MEASUREMENT_COLUMNS)].mean()
    counts = grouped["_complete"].sum().rename(columns={"_complete": "days_observed"})
    monthly = monthly.merge(counts, on=["year", "month"], how="left")
    monthly["days_observed"] = monthly["days_observed"].astype(int)
    monthly["days_in_month"] = [
        calendar.monthrange(int(y), int(m))[1]
        for y, m in zip(monthly["year"], monthly["month"], strict=True)
    ]
    return monthly


def _empty_monthly_frame() -> pd.DataFrame:
    columns = {
        "year": pd.Series(dtype="int64"),
        "month": pd.Series(dtype="int64"),
        **{c: pd.Series(dtype="float64") for c in MEASUREMENT_COLUMNS},
        "days_observed": pd.Series(dtype="int64"),
        "days_in_month": pd.Series(dtype="int64"),
    }
    return pd.DataFrame(columns)


def _expected_months(start_year: int, end_year: int) -> pd.DataFrame:
    """Every ``(year, month)`` the caller asked for, so a gap is a row, not an absence.

    A month POWER never mentioned must still appear, flagged ``missing`` with null
    measurements.  Dropping it would let a consumer read "no row" as "no data requested",
    which is how silent gaps become silent interpolation downstream.
    """
    pairs = [(y, m) for y in range(start_year, end_year + 1) for m in range(1, 13)]
    return pd.DataFrame(pairs, columns=["year", "month"])


def _aggregate_points(
    per_point: Sequence[pd.DataFrame], start_year: int, end_year: int
) -> pd.DataFrame:
    """Unweighted mean across a region's sample points, month by month.

    Unweighted by population and unweighted by area: see this module's docstring for what
    that loses.  ``grid_points`` records how many points contributed, so a region sampled
    at one point cannot be mistaken for one sampled at twenty.
    """
    stacked = pd.concat(per_point, ignore_index=True) if per_point else _empty_monthly_frame()
    if stacked.empty:
        combined = _expected_months(start_year, end_year)
        for column in MEASUREMENT_COLUMNS:
            combined[column] = np.nan
        combined["days_observed"] = 0
        combined["days_in_month"] = [
            calendar.monthrange(int(y), int(m))[1]
            for y, m in zip(combined["year"], combined["month"], strict=True)
        ]
        combined["grid_points"] = len(per_point) or 1
        return combined

    grouped = stacked.groupby(["year", "month"], as_index=False)
    combined = grouped[list(MEASUREMENT_COLUMNS)].mean()
    # The month is only as complete as its *thinnest* point: a region whose second point
    # reported ten days is not a thirty-day month because its first point reported thirty.
    extras = grouped.agg(
        days_observed=("days_observed", "min"),
        days_in_month=("days_in_month", "max"),
        grid_points=("days_observed", "size"),
    )
    combined = combined.merge(extras, on=["year", "month"], how="left")

    combined = _expected_months(start_year, end_year).merge(
        combined, on=["year", "month"], how="left"
    )
    combined["days_observed"] = combined["days_observed"].fillna(0).astype(int)
    combined["days_in_month"] = [
        calendar.monthrange(int(y), int(m))[1]
        for y, m in zip(combined["year"], combined["month"], strict=True)
    ]
    combined["grid_points"] = (
        combined["grid_points"].fillna(len(per_point) or 1).astype(int).clip(lower=1)
    )
    return combined


def _classify(days_observed: int) -> str:
    """A month is aggregated when at least one day was usable, otherwise missing.

    There is no partial-credit status: ``days_observed`` and ``days_in_month`` are both
    published, so a consumer that cares about completeness reads the counts rather than
    trusting a single word.  What this guarantees is the thing that matters -- a month
    with zero usable days never carries a number.
    """
    return ValueStatus.MISSING.value if days_observed <= 0 else ValueStatus.AGGREGATED.value


# ----------------------------------------------------------------------------------
# Public entry point
# ----------------------------------------------------------------------------------


def build_environment_table(
    *,
    regions: Mapping[str, Sequence[GridPoint]],
    start_year: int,
    end_year: int,
    region_codes: Sequence[str] | None = None,
    cache_dir: Path | str | None = None,
    session: requests.Session | None = None,
    today: date | None = None,
) -> pd.DataFrame:
    """Build the environment table under :class:`EnvironmentSchema`.

    Parameters
    ----------
    regions:
        ``region_code -> sample points``.  Required, with no default: POWER is a point
        API, this repository holds no region-to-coordinate mapping, and inventing one
        would be fabricated geography wearing a schema.  Region codes must match
        ``who_gho.py`` (ISO3 country codes, WHO region codes, ``GLOBAL``) so the two
        tables join on ``(region_code, year)``.
    region_codes:
        Subset to build.  ``None`` builds every region in ``regions``.  An unknown code
        raises :class:`UnknownRegionError` rather than returning an empty frame.
    start_year, end_year:
        Inclusive.  Refused outside POWER's record: before 1981, or after the current
        year (``today`` overrides "current" so tests do not depend on the clock).
    cache_dir:
        Where verbatim POWER payloads are kept.  ``None`` disables caching entirely.

    Returns
    -------
    A validated frame with one row per requested ``(region_code, year, month)``.  Every
    month the caller asked for is present even when POWER had nothing for it, flagged
    ``missing`` with null measurements -- never interpolated, never forward-filled.

    Raises
    ------
    PowerApiError
        The network is unavailable, or POWER answered with something untrustworthy.  The
        function raises rather than returning a short or empty frame, because an empty
        frame validates and reads as "this region has no weather", which is never true.
    """
    reference = today if today is not None else pd.Timestamp.now(tz=UTC).date()
    _validate_years(start_year, end_year, reference)

    if not regions:
        raise ValueError("regions is empty: supply at least one region_code -> points entry")

    wanted = list(region_codes) if region_codes is not None else list(regions)
    unknown = [code for code in wanted if code not in regions]
    if unknown:
        raise UnknownRegionError(
            f"no sampling points supplied for region code(s) {sorted(unknown)}; "
            f"known codes are {sorted(regions)}"
        )
    _validate_region_codes(wanted)

    rows: list[pd.DataFrame] = []
    for code in wanted:
        points = list(regions[code])
        if not points:
            raise ValueError(f"region {code!r} has an empty list of sampling points")
        archives: set[str] = set()
        per_point: list[pd.DataFrame] = []
        for point in points:
            daily = fetch_point_daily(
                point, start_year, end_year, cache_dir=cache_dir, session=session
            )
            if "source_archive" in daily.columns and not daily.empty:
                archives.update(str(a) for a in daily["source_archive"].unique())
            per_point.append(monthly_from_daily(daily))

        combined = _aggregate_points(per_point, start_year, end_year)
        combined.insert(0, "region_code", code)
        combined["value_status"] = combined["days_observed"].map(_classify)
        # A month with no usable day carries no number.  Blanking here rather than
        # trusting the mean of an empty set is what keeps "missing" honest.
        blank = combined["value_status"] == ValueStatus.MISSING.value
        combined.loc[blank, list(MEASUREMENT_COLUMNS)] = np.nan
        archive_label = "+".join(sorted(archives)) if archives else "unknown"
        combined["source"] = f"NASA POWER daily:{archive_label} ({POWER_LICENCE})"
        rows.append(combined)

    frame = pd.concat(rows, ignore_index=True)
    frame = frame.sort_values(["region_code", "year", "month"]).reset_index(drop=True)
    validated = EnvironmentSchema.validate(frame)

    observed = int((validated["value_status"] == ValueStatus.AGGREGATED.value).sum())
    logger.info(
        "Environment table: %d rows over %d regions, %d-%d; %d months aggregated, %d missing",
        len(validated),
        validated["region_code"].nunique(),
        start_year,
        end_year,
        observed,
        len(validated) - observed,
    )
    return validated


def _validate_years(start_year: int, end_year: int, reference: date) -> None:
    if start_year > end_year:
        raise ValueError(f"start_year {start_year} is after end_year {end_year}")
    if start_year < POWER_FIRST_YEAR:
        raise ValueError(
            f"start_year {start_year} is before POWER's record, which begins " f"{POWER_FIRST_YEAR}"
        )
    if end_year > reference.year:
        raise ValueError(
            f"end_year {end_year} is in the future; POWER's record ends at " f"{reference.year}"
        )


def _validate_region_codes(codes: Sequence[str]) -> None:
    for code in codes:
        if not REGION_CODE_MIN_LEN <= len(code) <= REGION_CODE_MAX_LEN:
            raise UnknownRegionError(
                f"region code {code!r} must be {REGION_CODE_MIN_LEN}-"
                f"{REGION_CODE_MAX_LEN} characters to match who_gho.py"
            )


def to_annual(environment: pd.DataFrame) -> pd.DataFrame:
    """Collapse months to ``(region_code, year)`` for joining against ``who_gho.py``.

    Explicit on purpose.  The yearly epidemiology table and this monthly table must not
    be merged by letting pandas broadcast a yearly value across twelve months without
    anyone deciding what that means; a caller that wants a yearly join calls this and can
    see that the reduction happened.  Months flagged ``missing`` contribute nothing, and
    ``months_observed`` says how many actually did.
    """
    usable = environment[environment["value_status"] != ValueStatus.MISSING.value]
    grouped = usable.groupby(["region_code", "year"], as_index=False)
    annual = grouped[list(MEASUREMENT_COLUMNS)].mean()
    counts = grouped.agg(months_observed=("month", "nunique"))
    return annual.merge(counts, on=["region_code", "year"], how="left")


__all__ = [
    "ENV_YEAR_MAX",
    "ENV_YEAR_MIN",
    "MEASUREMENT_COLUMNS",
    "POWER_COMMUNITY",
    "POWER_DAILY_URL",
    "POWER_FILL_VALUE",
    "POWER_FIRST_YEAR",
    "POWER_LICENCE",
    "POWER_MAX_PARAMETERS",
    "POWER_PARAMETERS",
    "EnvironmentSchema",
    "GridPoint",
    "PowerApiError",
    "UnknownRegionError",
    "ValueStatus",
    "build_environment_table",
    "fetch_point_daily",
    "monthly_from_daily",
    "to_annual",
]
