"""WHO Global Health Observatory ingestion: the fast-changing half of the join.

The GHO exposes an open OData API at ``ghoapi.azureedge.net`` with no key and no rate
limit worth worrying about.  For malaria the indicator that matters is
``MALARIA_EST_INCIDENCE`` -- estimated incidence per 1000 population at risk -- which
covers 107 countries from 2000 to 2025 and is already in the unit our contract wants.

Why incidence and not prevalence
--------------------------------
The proposal says "prevalence".  WHO does not publish malaria prevalence as a global
time series; it publishes *estimated incidence per 1000 population at risk*, which is
the field every malaria paper actually uses.  We keep the contract's column name
``prevalence_per_1000`` for continuity with the proposal but record the true indicator
code in the manifest, so the report can state plainly what was measured.  Silently
relabelling incidence as prevalence would be a data-provenance failure.

The trend feature
-----------------
``prevalence_delta_3p`` is the change over the last three reporting periods, expressed
as a fraction of the earliest of them.  This is the "prevalence change over the last
three reporting periods" the proposal's feature list asks for.  It is computed per
country, never pooled, because a global average trend hides exactly the regional
divergence the model is meant to exploit.
"""

from __future__ import annotations

import logging
from typing import Any, Final

import numpy as np
import pandas as pd
import requests
from tenacity import retry, retry_if_exception_type, stop_after_attempt, wait_exponential

from dse.contracts.schemas import (
    PREVALENCE_MAX,
    PREVALENCE_MIN,
    EpidemiologySchema,
    PrevalenceTrend,
)

logger = logging.getLogger(__name__)

GHO_BASE: Final[str] = "https://ghoapi.azureedge.net/api"
GHO_LICENCE: Final[str] = "CC BY-NC-SA 3.0 IGO"
GHO_TIMEOUT: Final[float] = 90.0

#: Estimated malaria incidence per 1000 population at risk.
MALARIA_INCIDENCE_INDICATOR: Final[str] = "MALARIA_EST_INCIDENCE"

#: Cases treated with artemisinin-based combination therapy.  Used as a weak,
#: explicitly-flagged proxy for ACT reliance where no resistance marker survey exists.
MALARIA_ACT_INDICATOR: Final[str] = "MALARIA_ACT_TREATED"

#: Number of reporting periods the trend is computed over.
TREND_WINDOW: Final[int] = 3

#: Relative change that separates "stable" from a real move, either way.
TREND_DEADBAND: Final[float] = 0.05

_USER_AGENT: Final[str] = "dse-malaria/0.1 (academic research; contact via repository)"


class GhoError(RuntimeError):
    """Raised when the GHO API is unreachable or returns an unusable payload."""


@retry(
    retry=retry_if_exception_type((requests.Timeout, requests.ConnectionError)),
    wait=wait_exponential(multiplier=2, min=2, max=30),
    stop=stop_after_attempt(4),
    reraise=True,
)
def fetch_indicator(
    indicator_code: str, *, session: requests.Session | None = None
) -> pd.DataFrame:
    """Download one GHO indicator as a dataframe of its raw OData rows."""
    if not indicator_code or not indicator_code.replace("_", "").isalnum():
        raise ValueError(f"indicator_code must be alphanumeric, got {indicator_code!r}")

    owns = session is None
    session = session or requests.Session()
    session.headers.update({"Accept": "application/json", "User-Agent": _USER_AGENT})
    try:
        response = session.get(f"{GHO_BASE}/{indicator_code}", timeout=GHO_TIMEOUT)
        if not response.ok:
            raise GhoError(f"GHO returned {response.status_code} for {indicator_code}")
        payload: dict[str, Any] = response.json()
    finally:
        if owns:
            session.close()

    rows = payload.get("value")
    if rows is None:
        raise GhoError(f"GHO payload for {indicator_code} has no 'value' key")
    if not rows:
        logger.warning("GHO indicator %s returned no rows", indicator_code)
        return pd.DataFrame()

    frame = pd.DataFrame(rows)
    logger.info(
        "GHO %s: %d rows, %d spatial units",
        indicator_code,
        len(frame),
        frame["SpatialDim"].nunique(),
    )
    return frame


def _classify_trend(delta: float) -> str:
    """Map a relative change onto the trend enum, with a deadband around zero.

    Without the deadband, a 0.3% wobble in an estimate with a ±40% confidence interval
    would be reported as a rising epidemic.
    """
    if pd.isna(delta):
        return PrevalenceTrend.UNKNOWN.value
    if delta > TREND_DEADBAND:
        return PrevalenceTrend.RISING.value
    if delta < -TREND_DEADBAND:
        return PrevalenceTrend.FALLING.value
    return PrevalenceTrend.STABLE.value


def _relative_change(series: pd.Series, window: int = TREND_WINDOW) -> pd.Series:
    """Relative change over ``window`` periods, as a fraction of the earliest value.

    A country that went from zero cases to some cases has an undefined relative change,
    not an infinite one; those become NaN and are classified ``unknown``.
    """
    earlier = series.shift(window - 1)
    # A zero baseline makes the relative change undefined, not infinite: "cases went
    # from none to some" is a categorical event, not a percentage. Both the division by
    # zero and any inf that survives it become NaN, which _classify_trend reads as
    # "unknown". (pandas' use_inf_as_na option did this implicitly and is deprecated.)
    change = (series - earlier) / earlier.replace(0.0, np.nan)
    change = pd.to_numeric(change, errors="coerce")
    return change.replace([np.inf, -np.inf], np.nan)


def build_epidemiology_table(
    *,
    disease_key: str = "malaria_pf",
    indicator_code: str = MALARIA_INCIDENCE_INDICATOR,
    include_regions: bool = True,
    session: requests.Session | None = None,
    raw: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Build the epidemiology table under :class:`EpidemiologySchema`.

    Parameters
    ----------
    include_regions:
        Keep WHO region aggregates (``SpatialDimType == 'REGION'``) alongside
        countries, and synthesise a ``GLOBAL`` row from the population-unweighted
        median.  The ``GLOBAL`` row exists so a prediction request that names no
        region still has an epidemiological context to join against, rather than
        silently dropping to a chemistry-only prediction.
    raw:
        Pre-fetched GHO rows.  Present so the function can be exercised offline.
    """
    source = raw if raw is not None else fetch_indicator(indicator_code, session=session)
    if source.empty:
        return _empty_epi_frame()

    wanted_types = {"COUNTRY", "REGION"} if include_regions else {"COUNTRY"}
    frame = source[source["SpatialDimType"].isin(wanted_types)].copy()
    frame = frame[frame["NumericValue"].notna()]
    frame = frame.rename(
        columns={
            "SpatialDim": "region_code",
            "TimeDim": "year",
            "NumericValue": "prevalence_per_1000",
        }
    )
    frame["year"] = pd.to_numeric(frame["year"], errors="coerce").astype("Int64")
    frame = frame[frame["year"].notna()]
    frame["year"] = frame["year"].astype(int)
    frame["prevalence_per_1000"] = pd.to_numeric(
        frame["prevalence_per_1000"], errors="coerce"
    ).clip(lower=PREVALENCE_MIN, upper=PREVALENCE_MAX)
    frame = frame[frame["prevalence_per_1000"].notna()]

    frame = (
        frame[["region_code", "year", "prevalence_per_1000"]]
        .groupby(["region_code", "year"], as_index=False)["prevalence_per_1000"]
        .median()
    )

    if include_regions:
        global_rows = (
            frame.groupby("year", as_index=False)["prevalence_per_1000"]
            .median()
            .assign(region_code="GLOBAL")
        )
        frame = pd.concat([frame, global_rows], ignore_index=True)

    frame = frame.sort_values(["region_code", "year"]).reset_index(drop=True)
    frame["prevalence_delta_3p"] = (
        frame.groupby("region_code")["prevalence_per_1000"]
        .transform(_relative_change)
        .astype(float)
    )
    frame["trend"] = frame["prevalence_delta_3p"].map(_classify_trend)
    frame["prevalence_delta_3p"] = frame["prevalence_delta_3p"].fillna(0.0)

    # Resistance is not published by GHO as a usable time series.  It is imputed here
    # and the flag says so on every row, so no downstream consumer can mistake it for
    # a measurement.  Replacing this with WWARN or MalariaGEN K13 marker data is the
    # highest-value upgrade to the epidemiological side of the model.
    frame["resistance_fraction"] = 0.0
    frame["resistance_is_imputed"] = True
    frame["disease_key"] = disease_key
    frame["source"] = f"WHO GHO:{indicator_code}"

    validated = EpidemiologySchema.validate(frame.reset_index(drop=True))
    logger.info(
        "Epidemiology table: %d rows, %d regions, years %d-%d",
        len(validated),
        validated["region_code"].nunique(),
        int(validated["year"].min()),
        int(validated["year"].max()),
    )
    return validated


def attach_resistance(
    epi: pd.DataFrame,
    resistance: pd.DataFrame,
    *,
    on: tuple[str, ...] = ("region_code", "year"),
) -> pd.DataFrame:
    """Overlay measured resistance onto the imputed column, flipping the flag.

    Left-joins so regions with no survey keep their imputed zero and keep saying so.
    """
    required = {*on, "resistance_fraction"}
    missing = required - set(resistance.columns)
    if missing:
        raise ValueError(f"resistance frame is missing columns: {sorted(missing)}")

    merged = epi.merge(
        resistance[[*on, "resistance_fraction"]].rename(
            columns={"resistance_fraction": "_measured"}
        ),
        on=list(on),
        how="left",
    )
    measured = merged["_measured"].notna()
    merged["resistance_fraction"] = merged["_measured"].where(
        measured, merged["resistance_fraction"]
    )
    merged["resistance_is_imputed"] = ~measured
    merged = merged.drop(columns=["_measured"])
    logger.info(
        "Attached measured resistance to %d of %d epidemiology rows",
        int(measured.sum()),
        len(merged),
    )
    return EpidemiologySchema.validate(merged)


def latest_year(epi: pd.DataFrame, region_code: str) -> int | None:
    """Latest year on record for a region, or ``None`` when it is absent."""
    rows = epi[epi["region_code"] == region_code]
    return None if rows.empty else int(rows["year"].max())


def _empty_epi_frame() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "disease_key": pd.Series(dtype="object"),
            "region_code": pd.Series(dtype="object"),
            "year": pd.Series(dtype="int64"),
            "prevalence_per_1000": pd.Series(dtype="float64"),
            "prevalence_delta_3p": pd.Series(dtype="float64"),
            "trend": pd.Series(dtype="object"),
            "resistance_fraction": pd.Series(dtype="float64"),
            "resistance_is_imputed": pd.Series(dtype="bool"),
            "source": pd.Series(dtype="object"),
        }
    )


__all__ = [
    "GHO_BASE",
    "GHO_LICENCE",
    "MALARIA_ACT_INDICATOR",
    "MALARIA_INCIDENCE_INDICATOR",
    "TREND_DEADBAND",
    "TREND_WINDOW",
    "GhoError",
    "attach_resistance",
    "build_epidemiology_table",
    "fetch_indicator",
    "latest_year",
]
