"""ChEMBL bioactivity ingestion.

Pulls organism-level activity records straight from the EBI ChEMBL web services.  No
API key is needed and the licence is CC BY-SA 3.0, which is why this is the primary
source in the proposal (Table 4.2).

Design notes
------------
*   The ``activity`` endpoint is paged.  We follow ``page_meta.next`` rather than
    computing offsets, because ChEMBL's result set can shift between requests and
    offset paging silently drops or duplicates rows when it does.
*   Requests are retried with exponential backoff.  EBI rate-limits aggressively and a
    naive loop will get a 429 a few thousand rows in.
*   Nothing is cleaned here.  Ingestion's only job is to land the source faithfully and
    record where it came from; judgement belongs in :mod:`dse.ingest.clean`, where it
    can be counted and audited.

.. warning::

   **ChEMBL silently ignores filters it does not recognise.**  Asking for
   ``assay_organism=Plasmodium falciparum`` returns 4.9 million rows of mostly human
   data with a 200 status and no warning of any kind, because ``assay_organism`` is
   not a filterable field on the ``activity`` endpoint -- only ``target_organism`` is.
   A pipeline that trusted the status code would have trained on the wrong species and
   produced a plausible-looking, meaningless model.  Every fetch here therefore
   verifies after the fact that the returned rows actually satisfy the filter that was
   requested, and :class:`FilterNotAppliedError` is raised when they do not.  This
   check is cheap and it is not optional.
"""

from __future__ import annotations

import logging
import time
from collections.abc import Iterator
from datetime import UTC, datetime
from typing import Any, Final

import pandas as pd
import requests
from tenacity import (
    retry,
    retry_if_exception_type,
    stop_after_attempt,
    wait_exponential,
)

from dse.contracts.schemas import RawBioactivitySchema

logger = logging.getLogger(__name__)

CHEMBL_BASE: Final[str] = "https://www.ebi.ac.uk/chembl/api/data"
CHEMBL_LICENCE: Final[str] = "CC BY-SA 3.0"
DEFAULT_PAGE_SIZE: Final[int] = 1000
MAX_PAGE_SIZE: Final[int] = 1000
DEFAULT_TIMEOUT: Final[float] = 60.0

#: Potency endpoints that convert cleanly to pChEMBL.  Excludes percent-inhibition and
#: other unitless readouts, which cannot be placed on the same scale.
POTENCY_TYPES: Final[tuple[str, ...]] = ("IC50", "EC50", "XC50", "Ki", "Kd", "Potency")

#: Relations we accept.  Censored values ("greater than 10 uM") carry real information
#: about inactivity but not a usable number, so they are dropped during cleaning and
#: counted there rather than discarded invisibly here.
EXACT_RELATIONS: Final[tuple[str, ...]] = ("=",)

_USER_AGENT: Final[str] = "dse-malaria/0.1 (academic research; contact via repository)"


#: Fraction of returned rows that must genuinely match the requested organism before
#: we trust the response.  Not 1.0: ChEMBL leaves ``target_organism`` null on a small
#: number of legitimate records, and those are tolerated.
FILTER_MATCH_THRESHOLD: Final[float] = 0.95


class ChemblError(RuntimeError):
    """Raised when ChEMBL cannot be reached or returns an unusable payload."""


class FilterNotAppliedError(ChemblError):
    """Raised when ChEMBL ignored a filter and returned unrelated records.

    See the module warning.  This is a correctness guard, not a transport error, so it
    is deliberately *not* retryable: retrying an ignored filter just wastes the quota
    and returns the same wrong data.
    """


class _RetryableHTTPError(Exception):
    """Internal marker for a response worth retrying."""


def _session() -> requests.Session:
    session = requests.Session()
    session.headers.update({"Accept": "application/json", "User-Agent": _USER_AGENT})
    return session


@retry(
    # ChunkedEncodingError is a RequestException but NOT a ConnectionError, so it has to
    # be named explicitly or a body that stops arriving mid-stream fails the whole pull
    # instead of being retried. A GET is idempotent, so retrying a truncated read is
    # safe. Found by the tuberculosis study, whose larger pull makes it likely; the
    # malaria pull was simply small enough to get away with it.
    retry=retry_if_exception_type(
        (
            _RetryableHTTPError,
            requests.Timeout,
            requests.ConnectionError,
            requests.exceptions.ChunkedEncodingError,
        )
    ),
    wait=wait_exponential(multiplier=1.5, min=2, max=60),
    stop=stop_after_attempt(6),
    reraise=True,
)
def _get(session: requests.Session, url: str, params: dict[str, Any] | None = None) -> Any:
    """GET with backoff on the status codes that are worth retrying."""
    response = session.get(url, params=params, timeout=DEFAULT_TIMEOUT)
    if response.status_code in (429, 500, 502, 503, 504):
        retry_after = response.headers.get("Retry-After")
        if retry_after and retry_after.isdigit():
            time.sleep(min(int(retry_after), 60))
        raise _RetryableHTTPError(f"{response.status_code} from {response.url}")
    if not response.ok:
        raise ChemblError(f"ChEMBL returned {response.status_code} for {response.url}")
    try:
        return response.json()
    except ValueError as exc:  # pragma: no cover - depends on upstream
        raise ChemblError(f"ChEMBL returned non-JSON for {response.url}") from exc


def iter_activities(
    *,
    target_organism: str,
    standard_types: tuple[str, ...] = POTENCY_TYPES,
    page_size: int = DEFAULT_PAGE_SIZE,
    max_records: int | None = None,
    session: requests.Session | None = None,
    require_pchembl: bool = False,
) -> Iterator[dict[str, Any]]:
    """Yield raw ChEMBL activity records for one organism.

    Parameters
    ----------
    target_organism:
        Exact organism string as ChEMBL records it, e.g. ``"Plasmodium falciparum"``.
        This is the only organism field the ``activity`` endpoint actually filters on;
        ``assay_organism`` is accepted and then ignored (see the module warning).
        Whole-cell antimalarial screens appear under the organism-level target
        ``CHEMBL364``, so this one filter captures both protein-target and phenotypic
        assays.
    max_records:
        Stop after this many records.  Present so tests and smoke runs can take a
        small, deterministic slice without hammering EBI.
    require_pchembl:
        When true, ask ChEMBL only for records that already carry a ``pchembl_value``.

        **This defaults to false, and the default changed in phase 2.**  Requiring a
        pChEMBL value looks like a harmless quality filter and is in fact the single
        largest source of bias in this dataset: ChEMBL computes ``pchembl_value`` only
        for exact measurements, so the filter silently removes every censored result
        ("IC50 > 10 uM"), and censored results are overwhelmingly the *inactive*
        compounds.  Phase 1 ran with this filter on and measured a dataset that was
        65% active, with ``standard_relation`` 100% ``=`` -- not because screening
        finds that many hits, but because the filter had deleted the misses.

        Leave it false and let :mod:`dse.ingest.censoring` recover the labels.  Set it
        true only to reproduce the phase-1 pull for comparison.
    """
    if page_size < 1 or page_size > MAX_PAGE_SIZE:
        raise ValueError(f"page_size must be in [1, {MAX_PAGE_SIZE}], got {page_size}")
    if max_records is not None and max_records < 1:
        raise ValueError(f"max_records must be positive when given, got {max_records}")

    owns_session = session is None
    session = session or _session()
    # Set to None after the first request: every later page carries its own query
    # string inside page_meta.next, and re-sending params would double-apply them.
    query: dict[str, Any] = {
        "target_organism": target_organism,
        "standard_type__in": ",".join(standard_types),
        "limit": page_size,
        "offset": 0,
        "format": "json",
    }
    if require_pchembl:
        query["pchembl_value__isnull"] = "false"
    params: dict[str, Any] | None = query
    url = f"{CHEMBL_BASE}/activity.json"
    yielded = 0
    try:
        while url:
            payload = _get(session, url, params=params)
            params = None
            records = payload.get("activities", [])
            if not records:
                return
            for record in records:
                yield record
                yielded += 1
                if max_records is not None and yielded >= max_records:
                    logger.info("Stopped at max_records=%d for %s", max_records, target_organism)
                    return
            next_path = (payload.get("page_meta") or {}).get("next")
            url = f"https://www.ebi.ac.uk{next_path}" if next_path else ""
            logger.debug("ChEMBL page done; yielded=%d next=%s", yielded, bool(next_path))
    finally:
        if owns_session:
            session.close()


def assert_filter_applied(frame: pd.DataFrame, *, target_organism: str) -> None:
    """Fail loudly when ChEMBL ignored the organism filter.

    Raises
    ------
    FilterNotAppliedError
        When fewer than :data:`FILTER_MATCH_THRESHOLD` of the non-null organism values
        match what was asked for.  The message names the organisms that actually came
        back, because the usual cause is a misspelt or unsupported filter name and the
        contamination tells you immediately which it was.
    """
    if frame.empty:
        return
    observed = frame["target_organism"].dropna()
    if observed.empty:
        raise FilterNotAppliedError(
            f"ChEMBL returned {len(frame)} rows for target_organism={target_organism!r} "
            "but every target_organism value is null, so the filter cannot be verified."
        )
    wanted = target_organism.strip().casefold()
    matching = observed.str.strip().str.casefold().eq(wanted).sum()
    ratio = matching / len(observed)
    if ratio < FILTER_MATCH_THRESHOLD:
        contaminants = (
            observed[observed.str.strip().str.casefold() != wanted].value_counts().head(5).to_dict()
        )
        raise FilterNotAppliedError(
            f"ChEMBL ignored the organism filter: only {ratio:.1%} of {len(observed)} "
            f"returned rows match {target_organism!r} (threshold "
            f"{FILTER_MATCH_THRESHOLD:.0%}). Most common other organisms: {contaminants}. "
            "The requested field is probably not filterable on this endpoint."
        )


def _normalise_record(record: dict[str, Any], retrieved_at: datetime) -> dict[str, Any]:
    """Flatten one ChEMBL activity into the raw contract's column set."""
    return {
        "source": "chembl",
        "source_record_id": str(record.get("activity_id", "")),
        "molecule_id": str(record.get("molecule_chembl_id") or ""),
        "smiles": record.get("canonical_smiles"),
        # Prefer the field the query actually filtered on.  The order matters and used
        # to be the other way round, which worked only by accident: on the activity
        # endpoint ``assay_organism`` is null on every record (verified over 1,000 live
        # records and all 410,250 in the phase-2 pull), so the ``or`` always fell
        # through to the right field.  Should ChEMBL ever start populating it -- it is
        # a real field, just not expanded in this endpoint's response, and it carries
        # strain-level values like "Plasmodium falciparum 3D7" -- the old order would
        # have written those here, and assert_filter_applied would then have aborted a
        # perfectly good pull on a false alarm.  Verify the field that was filtered.
        "target_organism": record.get("target_organism") or record.get("assay_organism"),
        "assay_id": record.get("assay_chembl_id"),
        "standard_type": record.get("standard_type"),
        "standard_relation": record.get("standard_relation"),
        "standard_value": _as_float(record.get("standard_value")),
        "standard_units": record.get("standard_units"),
        "pchembl_value": _as_float(record.get("pchembl_value")),
        "retrieved_at": retrieved_at,
    }


def _as_float(value: Any) -> float | None:
    """Coerce to float, returning ``None`` rather than raising on junk.

    ChEMBL occasionally carries empty strings where a number is expected; a crash here
    would lose the whole page for one bad cell.
    """
    if value is None or value == "":
        return None
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def empty_raw_frame() -> pd.DataFrame:
    """An empty frame carrying the raw contract's columns and dtypes.

    Returned instead of ``None`` so downstream stages never branch on emptiness.
    """
    columns = RawBioactivitySchema.to_schema().columns
    frame = pd.DataFrame({name: pd.Series(dtype=col.dtype.type) for name, col in columns.items()})
    return frame


def fetch_bioactivity(
    *,
    target_organism: str,
    standard_types: tuple[str, ...] = POTENCY_TYPES,
    max_records: int | None = None,
    page_size: int = DEFAULT_PAGE_SIZE,
    session: requests.Session | None = None,
    verify_filter: bool = True,
    require_pchembl: bool = False,
) -> pd.DataFrame:
    """Fetch activity records for an organism and return them under the raw contract.

    Rows missing a molecule identifier are dropped here and only here, because a record
    with no molecule cannot be joined to anything and is not a data-quality decision.
    Everything else survives to the cleaning stage so it can be counted.

    The organism filter is verified against the returned data unless ``verify_filter``
    is switched off, which only the unit tests do.
    """
    retrieved_at = datetime.now(UTC)
    rows = [
        _normalise_record(rec, retrieved_at)
        for rec in iter_activities(
            target_organism=target_organism,
            standard_types=standard_types,
            page_size=page_size,
            max_records=max_records,
            session=session,
            require_pchembl=require_pchembl,
        )
    ]
    if not rows:
        logger.warning("ChEMBL returned no activities for organism %r", target_organism)
        return empty_raw_frame()

    frame = pd.DataFrame(rows)
    if verify_filter:
        assert_filter_applied(frame, target_organism=target_organism)

    before = len(frame)
    frame = frame[frame["molecule_id"].astype(bool) & frame["source_record_id"].astype(bool)]
    frame = frame.drop_duplicates(subset=["source", "source_record_id"], keep="first")
    logger.info(
        "ChEMBL %s: %d records fetched, %d retained after identifier check",
        target_organism,
        before,
        len(frame),
    )
    return RawBioactivitySchema.validate(frame.reset_index(drop=True))


def fetch_many_organisms(
    organisms: list[str],
    *,
    max_records_each: int | None = None,
    **kwargs: Any,
) -> pd.DataFrame:
    """Fetch several organisms and concatenate under one contract.

    Used when a disease is caused by more than one species.  For malaria this is
    ``P. falciparum`` (≈81k pChEMBL records) and ``P. vivax`` (≈150), so falciparum
    carries the modelling weight and vivax is kept for an external sanity check.
    """
    if not organisms:
        raise ValueError("organisms must not be empty")
    session = _session()
    try:
        frames = [
            fetch_bioactivity(
                target_organism=organism,
                max_records=max_records_each,
                session=session,
                **kwargs,
            )
            for organism in organisms
        ]
    finally:
        session.close()
    non_empty = [f for f in frames if not f.empty]
    if not non_empty:
        return empty_raw_frame()
    combined = pd.concat(non_empty, ignore_index=True)
    combined = combined.drop_duplicates(subset=["source", "source_record_id"], keep="first")
    return RawBioactivitySchema.validate(combined.reset_index(drop=True))


__all__ = [
    "CHEMBL_BASE",
    "CHEMBL_LICENCE",
    "EXACT_RELATIONS",
    "FILTER_MATCH_THRESHOLD",
    "POTENCY_TYPES",
    "ChemblError",
    "FilterNotAppliedError",
    "assert_filter_applied",
    "empty_raw_frame",
    "fetch_bioactivity",
    "fetch_many_organisms",
    "iter_activities",
]
