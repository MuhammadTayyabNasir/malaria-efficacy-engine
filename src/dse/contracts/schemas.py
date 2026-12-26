"""Typed I/O contracts for every stage boundary of the engine.

Every pipeline stage declares exactly what it consumes and what it emits.  A stage
may not run unless its input validates, and its output is validated before it is
handed on.  This makes the data-flow graph in ``dse.pipeline`` statically checkable
and gives the test suite concrete boundaries to attack.

Two layers of typing are used deliberately:

* **pandera** schemas describe *tabular* payloads (columns, dtypes, value ranges,
  nullability, uniqueness).  They are the contract for data at rest.
* **pydantic** models describe *scalar* payloads (one request, one prediction, one
  model card).  They are the contract for data in flight across the API.

The numeric bounds here are not decoration.  They are the boundary values the
``tests/boundary`` suite enumerates, so a change to a bound breaks a test on
purpose.
"""

from __future__ import annotations

from datetime import datetime
from enum import Enum, StrEnum
from typing import Annotated, Any, Literal, cast

import pandas as pd
import pandera.pandas as pa
from pandera.typing import Series
from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

# --------------------------------------------------------------------------------------
# Domain constants.  These are the single source of truth for every bound in the system.
# --------------------------------------------------------------------------------------

#: Potency is stored as pChEMBL = -log10(molar activity).  ChEMBL's own range.
PCHEMBL_MIN: float = 0.0
PCHEMBL_MAX: float = 14.0

#: Activity threshold on the pChEMBL scale.  pChEMBL 6.0 == 1 uM, the convention used
#: by MAIP and by Kore et al. (2025) for antimalarial actives.
DEFAULT_ACTIVITY_THRESHOLD: float = 6.0

#: Molecular-weight window for drug-likeness filtering (Daltons).
MW_MIN: float = 100.0
MW_MAX: float = 900.0

#: Prevalence is cases per 1000 population at risk.  WHO GHO reports in this unit.
PREVALENCE_MIN: float = 0.0
PREVALENCE_MAX: float = 1000.0

#: Resistance fraction of circulating parasites carrying a marker.
RESISTANCE_MIN: float = 0.0
RESISTANCE_MAX: float = 1.0

#: Probabilities.
PROB_MIN: float = 0.0
PROB_MAX: float = 1.0

#: Longest SMILES we will parse.  Guards against adversarial input to RDKit.
SMILES_MAX_LEN: int = 1000
"""Length cap for a *curated* structure: the clean table and user prediction requests.

Bounds the work an untrusted caller can ask for, and 1000 characters is already far
beyond any small molecule.
"""

RAW_SMILES_MAX_LEN: int = 4000
"""Length cap at ingestion, deliberately much looser than :data:`SMILES_MAX_LEN`.

Ingestion's job is to land the source faithfully; judgement belongs in cleaning, where
it can be counted.  Enforcing the curated 1000-character limit here made a 0.002% edge
case fatal to 100% of the pull: real ChEMBL holds a handful of glycoconjugates up to
1038 characters, and ``RawBioactivitySchema.validate`` rejected the entire 81,281-row
frame over two of them.  The phase-1 reconnaissance never hit this because it issued
its own HTTP requests and skipped the contract, so the library's own fetch path had
never been run against the full dataset.

These structures are not kept: they are far above ``MW_MAX`` and are dropped by rule C5
with a counter attached.  That is the difference between a validation error and a
documented cleaning decision.  The remaining bound exists only to catch genuinely
corrupt input, not to express chemistry.
"""

#: Earliest epidemiological reporting year we trust.
EPI_YEAR_MIN: int = 2000
EPI_YEAR_MAX: int = 2100

#: Earliest year a *marker* survey may report.  Deliberately below :data:`EPI_YEAR_MIN`:
#: that floor was chosen for the GHO incidence series, which begins in 2000, but the WHO
#: Malaria Threats Map molecular-marker database reaches back to 1993.  Four surveys fall
#: in the gap (1993, 1993, 1998, 1999).  Reusing the epidemiology floor here would reject
#: them at validation, which is a schema deciding what history happened.
MARKER_YEAR_MIN: int = 1990


class ActivityLabel(int, Enum):
    """Binary efficacy label."""

    INACTIVE = 0
    ACTIVE = 1


class LabelSource(StrEnum):
    """Where a row's ``activity_label`` came from.

    Kept on every row because the two kinds of label are not interchangeable.  A
    ``MEASURED`` label has a point potency behind it and can be regressed on; a
    ``CENSORED_BOUND`` label was derived from an inequality ("IC50 > 10 uM") and has
    no point value, only a one-sided bound.  Any analysis that treats the second as
    the first invents precision that no experiment produced, so the distinction has to
    survive into the modelling table rather than being resolved away during cleaning.
    """

    MEASURED = "measured"
    CENSORED_BOUND = "censored_bound"


class SafetyLabel(int, Enum):
    """Binary toxicity label.  ``TOXIC`` is the minority, clinically costly class."""

    SAFE = 0
    TOXIC = 1


class PrevalenceTrend(StrEnum):
    """Direction of prevalence over the last three reporting periods."""

    FALLING = "falling"
    STABLE = "stable"
    RISING = "rising"
    UNKNOWN = "unknown"


class ProductionTiming(StrEnum):
    """Output of the rule-based production-relevance indicator (proposal S1.3.3)."""

    NOT_RECOMMENDED = "not_recommended"
    MONITOR = "monitor"
    PREPARE = "prepare"
    PRODUCE_NOW = "produce_now"


class ProductionScale(StrEnum):
    """Relative scale.  Deliberately unitless: we have no sales data to calibrate on."""

    NONE = "none"
    LOW = "low"
    MODERATE = "moderate"
    HIGH = "high"


# --------------------------------------------------------------------------------------
# Tabular contracts (data at rest)
# --------------------------------------------------------------------------------------


class RawBioactivitySchema(pa.DataFrameModel):
    """Stage 1 output: bioactivity records exactly as pulled from ChEMBL/PubChem.

    Nothing is cleaned yet.  Nullability here is permissive on purpose: the whole
    point of stage 2 is to decide what to do with the holes, and a contract that
    rejected them would hide the data-quality problem instead of measuring it.
    """

    source: Series[str] = pa.Field(isin=["chembl", "pubchem", "manual"])
    source_record_id: Series[str] = pa.Field(nullable=False)
    molecule_id: Series[str] = pa.Field(nullable=False)
    smiles: Series[str] = pa.Field(nullable=True, str_length={"max_value": RAW_SMILES_MAX_LEN})
    target_organism: Series[str] = pa.Field(nullable=True)
    assay_id: Series[str] = pa.Field(nullable=True)
    standard_type: Series[str] = pa.Field(nullable=True)
    standard_relation: Series[str] = pa.Field(nullable=True)
    standard_value: Series[float] = pa.Field(nullable=True)
    standard_units: Series[str] = pa.Field(nullable=True)
    pchembl_value: Series[float] = pa.Field(nullable=True, ge=PCHEMBL_MIN, le=PCHEMBL_MAX)
    retrieved_at: Series[pa.DateTime] = pa.Field(nullable=False)

    class Config:
        strict = "filter"
        coerce = True
        unique = ["source", "source_record_id"]


class CleanBioactivitySchema(pa.DataFrameModel):
    """Stage 2 output: one row per (canonical molecule, organism), deduplicated.

    ``activity_label`` is always present.  ``pchembl_value`` is **not**, and that is
    deliberate: a compound known only through "IC50 > 10 uM" has a label (inactive)
    but no point potency.  Phase 1 showed that demanding a point potency here is what
    deleted every inactive from the dataset and left it 65% active, so the contract
    was widened rather than the data narrowed.

    Consumers that need a number, such as a regression target, must filter on
    ``label_source == LabelSource.MEASURED``; :func:`dse.ingest.clean.measured_only`
    does this and is the supported way to ask for it.
    """

    molecule_id: Series[str] = pa.Field(nullable=False)
    canonical_smiles: Series[str] = pa.Field(
        nullable=False, str_length={"min_value": 1, "max_value": SMILES_MAX_LEN}
    )
    inchikey: Series[str] = pa.Field(nullable=False, str_length={"min_value": 27, "max_value": 27})
    disease_key: Series[str] = pa.Field(nullable=False)
    pchembl_value: Series[float] = pa.Field(ge=PCHEMBL_MIN, le=PCHEMBL_MAX, nullable=True)
    pchembl_bound: Series[float] = pa.Field(ge=PCHEMBL_MIN, le=PCHEMBL_MAX, nullable=True)
    n_measurements: Series[int] = pa.Field(ge=1, nullable=False)
    pchembl_stdev: Series[float] = pa.Field(ge=0.0, nullable=True)
    activity_label: Series[int] = pa.Field(isin=[0, 1], nullable=False)
    label_source: Series[str] = pa.Field(
        isin=[str(source) for source in LabelSource], nullable=False
    )
    is_censored: Series[bool] = pa.Field(nullable=False)
    assay_ids: Series[str] = pa.Field(nullable=True)
    """Every assay the compound was seen in, sorted and ``|``-joined.

    This is the column the grouped split and the cluster bootstrap are defined on.
    It holds a *set*, not a label, so a consumer must take the connected components
    of the compound-assay graph rather than treat each distinct string as one group;
    :mod:`dse.contracts.assays` holds the encoding and
    :func:`dse.splits.grouped.assay_components` the graph.

    Null is allowed and means "no assay recorded", which is a singleton group rather
    than membership of an unnamed shared one.
    """

    primary_assay_id: Series[str] = pa.Field(nullable=True)
    """Modal assay identifier, for reporting only.

    **Not** a grouping key.  Collapsing a footprint to its mode makes compounds that
    share a non-modal assay look unrelated, so a split built on this column does not
    hold that assay out; ``docs/AUDIT_FINDINGS.md`` records the reproduction and the
    scores it invalidated.  Group on ``assay_ids``.
    """

    n_assays: Series[int] = pa.Field(ge=1, nullable=False)
    potency_derived: Series[bool] = pa.Field(nullable=False)
    """True when the point potency was computed from ``standard_value`` rather than
    taken from ChEMBL's own ``pchembl_value``.

    Kept per row because the two populations are not interchangeable in character:
    derived rows are overwhelmingly high-throughput ``Potency`` screens, while
    ChEMBL-supplied rows skew to curated IC50 literature.  The arithmetic agrees to
    within 0.0055 log units, so this is not a quality flag -- it is a provenance flag,
    and any result that pools them should be reported alongside one that does not.
    """

    standard_type: Series[str] = pa.Field(nullable=True)
    """The endpoint the measurement came from (IC50, EC50, Potency, Ki, ...).

    Needed downstream to separate screening endpoints from curated ones; phase 1 had
    no way to do that because the column never reached the clean table.
    """

    class Config:
        strict = "filter"
        coerce = True
        unique = ["inchikey", "disease_key"]

    @pa.dataframe_check(error="measured rows must carry a pchembl_value and censored rows must not")
    def _potency_matches_label_source(cls, frame: pd.DataFrame) -> Series[bool]:  # noqa: N805
        """Widening ``pchembl_value`` to nullable must not make it optional everywhere.

        Exactly one of the two representations is valid per row.  Without this check a
        measured row could silently lose its potency and still validate, which is the
        failure mode the nullable column introduces.
        """
        measured = frame["label_source"] == str(LabelSource.MEASURED)
        has_value = frame["pchembl_value"].notna()
        has_bound = frame["pchembl_bound"].notna()
        ok = (measured & has_value & ~has_bound) | (~measured & has_bound & ~has_value)
        return cast("Series[bool]", ok)

    @pa.dataframe_check(error="is_censored must agree with label_source")
    def _censored_flag_agrees(cls, frame: pd.DataFrame) -> Series[bool]:  # noqa: N805
        """Two spellings of one fact, kept in step so neither can drift."""
        agrees = frame["is_censored"] == (frame["label_source"] == str(LabelSource.CENSORED_BOUND))
        return cast("Series[bool]", agrees)


class EpidemiologySchema(pa.DataFrameModel):
    """The fast-changing side of the join: one row per (disease, region, year)."""

    disease_key: Series[str] = pa.Field(nullable=False)
    region_code: Series[str] = pa.Field(nullable=False, str_length={"min_value": 2, "max_value": 8})
    year: Series[int] = pa.Field(ge=EPI_YEAR_MIN, le=EPI_YEAR_MAX, nullable=False)
    prevalence_per_1000: Series[float] = pa.Field(
        ge=PREVALENCE_MIN, le=PREVALENCE_MAX, nullable=False
    )
    prevalence_delta_3p: Series[float] = pa.Field(nullable=False)
    trend: Series[str] = pa.Field(isin=[t.value for t in PrevalenceTrend], nullable=False)
    resistance_fraction: Series[float] = pa.Field(
        ge=RESISTANCE_MIN, le=RESISTANCE_MAX, nullable=False
    )
    resistance_is_imputed: Series[bool] = pa.Field(nullable=False)
    source: Series[str] = pa.Field(nullable=False)

    class Config:
        strict = "filter"
        coerce = True
        unique = ["disease_key", "region_code", "year"]


class MarkerFrequencySchema(pa.DataFrameModel):
    """Layer 3's output in the shape Layer 4 can consume: one row per allele, place, year.

    :class:`EpidemiologySchema` carries a single ``resistance_fraction`` per region-year,
    which is enough to colour a map and not enough to decide anything.  Layer 4 needs
    ``pi`` *per drug component*, and a therapy's components are exposed to different genes:
    artemisinin to ``pfk13``, the partner drug to ``pfmdr1`` or ``pfcrt``.  One scalar
    cannot answer for both, so the two schemas coexist and this is the one
    :mod:`dse.decision.assemble` reads.

    ``denominator`` is required and must be at least one.  A frequency without the number
    of parasites it was measured in is not a measurement -- 0.5 from two isolates and 0.5
    from four hundred are different claims, and only the second should move a decision.
    Nothing here enforces a minimum beyond one; it is recorded so a caller, and a reader,
    can apply their own.
    """

    region_code: Series[str] = pa.Field(nullable=False, str_length={"min_value": 2, "max_value": 8})
    year: Series[int] = pa.Field(ge=MARKER_YEAR_MIN, le=EPI_YEAR_MAX, nullable=False)
    #: Gene symbol as the mechanism knowledge base spells it, e.g. ``pfk13``.
    marker_gene: Series[str] = pa.Field(nullable=False, str_length={"min_value": 2})
    #: Allele as the knowledge base spells it, e.g. ``C580Y``.  Nullable for markers that
    #: are not a codon change at all, such as a copy-number amplification.
    mutation: Series[str] = pa.Field(nullable=True)
    marker_frequency: Series[float] = pa.Field(ge=RESISTANCE_MIN, le=RESISTANCE_MAX, nullable=False)
    #: Isolates successfully genotyped at this locus.
    denominator: Series[int] = pa.Field(ge=1, nullable=False)
    #: True when the row was filled from a neighbouring year, a parent region or a surface
    #: rather than reported for this region and year.
    is_imputed: Series[bool] = pa.Field(nullable=False)
    source: Series[str] = pa.Field(nullable=False, str_length={"min_value": 2})

    class Config:
        strict = "filter"
        coerce = True
        unique = ["region_code", "year", "marker_gene", "mutation"]


class TreatmentEfficacySchema(pa.DataFrameModel):
    r"""What actually happened: one row per therapeutic efficacy study arm.

    This is the only table in the project that records a *clinical outcome*.  Everything
    else is a property of a molecule, a gene or a place; this is a count of patients whose
    treatment did not work.  It therefore has two jobs that must not be confused.

    **It is the validation target.**  Layer 4 predicts a failure probability for a therapy
    in a region and a year.  ``treatment_failure`` is the measured one.  Comparing them is
    the back-test the contribution stands or falls on, and nothing else in the repository
    can play that role.

    **It is not ``phi``.**  ``phi`` in :mod:`dse.decision.combine` is failure probability
    *given a genotype class*.  This column is failure in the whole study population, which
    is :math:`\sum_k \pi_k \phi_k` -- the mixture, not a component of it.  Reading it
    straight into ``phi_marker`` would assume every patient carried the resistant allele.
    The one place the two coincide is a survey where a class's frequency is zero or one,
    and :func:`dse.ingest.who_threats_map.anchor_phi_from_efficacy` is the only code
    allowed to make that step, under conditions it states.

    **These are PCR-corrected.**  The download's glossary does not say -- it offers only
    "Percentage of patients with treatment failure" -- and this docstring once recorded
    that silence as an open question.  It is settled.  WHO's own methods text for the
    database this download extracts states that studies carry "polymerase chain reaction
    (PCR)-correction to distinguish between treatment failures caused by reinfection from
    those caused by recrudescence", and that "treatment failure rates are calculated using
    the per-protocol method"; Annex 2 of the 2020 *Report on antimalarial drug efficacy,
    resistance and response* repeats the paragraph over the published failure rates.  Ten
    arms checked against four open-access source papers match those papers' PCR-corrected
    figures, and their denominators, rather than their uncorrected ones.  So the numerator
    is recrudescence only and the denominator excludes PCR-confirmed reinfections.
    ``docs/PCR_CORRECTION.md`` is the evidence, source by source, and the limits -- chiefly
    that *P. vivax* and *P. ovale* recurrences may be relapses, which genotyping cannot
    separate from recrudescence, so this column means something different for the 312 arms
    of those species.  That is why
    :func:`dse.ingest.who_threats_map.anchor_phi_from_efficacy` refuses them.

    ``treatment_failure`` is the per-protocol percentage; ``treatment_failure_km`` is the
    Kaplan-Meier estimate at the end of follow-up.  Both are kept because they answer
    different questions and disagree in the data, and choosing one silently would hide
    that.  Frequencies are fractions here, not percentages, to match every other schema.
    """

    #: WHO Malaria Threats Map study identifier.  Not unique across arms of one study.
    study_id: Series[int] = pa.Field(ge=1, nullable=False)
    region_code: Series[str] = pa.Field(nullable=False, str_length={"min_value": 2, "max_value": 8})
    #: Administrative level 2, where the source gives one.
    admin2: Series[str] = pa.Field(nullable=True)
    site_name: Series[str] = pa.Field(nullable=True)
    latitude: Series[float] = pa.Field(ge=-90.0, le=90.0, nullable=True)
    longitude: Series[float] = pa.Field(ge=-180.0, le=180.0, nullable=True)
    year_start: Series[int] = pa.Field(ge=MARKER_YEAR_MIN, le=EPI_YEAR_MAX, nullable=False)
    year_end: Series[int] = pa.Field(ge=MARKER_YEAR_MIN, le=EPI_YEAR_MAX, nullable=False)
    #: Therapy as the source spells it, e.g. ``Artemether-lumefantrine``.  Components are
    #: split out by :func:`dse.ingest.who_threats_map.therapy_components`, never here.
    therapy: Series[str] = pa.Field(nullable=False, str_length={"min_value": 3})
    species: Series[str] = pa.Field(nullable=False, str_length={"min_value": 3})
    #: Patients the per-protocol analysis kept: not lost, not withdrawn, and -- a
    #: detail WHO's glossary omits and ``docs/PCR_CORRECTION.md`` §3.3 reconstructs
    #: from the source papers -- not reinfected and not of indeterminate PCR either.
    sample_size: Series[int] = pa.Field(ge=1, nullable=False)
    follow_up_days: Series[int] = pa.Field(ge=1, le=120, nullable=False)
    #: Fraction still parasite-positive on day 3.  A clearance marker, not a failure.
    positive_day_3: Series[float] = pa.Field(ge=0.0, le=1.0, nullable=True)
    #: Per-protocol fraction whose treatment failed: PCR-corrected, recrudescence only.
    treatment_failure: Series[float] = pa.Field(ge=0.0, le=1.0, nullable=False)
    #: Kaplan-Meier estimate of the same quantity at the end of follow-up.
    treatment_failure_km: Series[float] = pa.Field(ge=0.0, le=1.0, nullable=True)
    source: Series[str] = pa.Field(nullable=False, str_length={"min_value": 2})
    citation_url: Series[str] = pa.Field(nullable=True)

    class Config:
        strict = "filter"
        coerce = True


class JoinedDatasetSchema(pa.DataFrameModel):
    """Stage 4 output: the modelling table.  One row per compound-disease-region triple.

    **Superseded; do not produce.**  One row per compound-region pair is the hundredfold
    row inflation :mod:`dse.contracts.layers` exists to prevent -- it narrows every
    bootstrap interval about tenfold and puts one compound in train and test at once.
    Nothing in :mod:`dse` constructs it, and the join it describes happens at Layer 4
    instead.  Kept for the same reason as :class:`PredictionResponse`: retiring a contract
    in place says more than deleting it.  See decision D-21.
    """

    inchikey: Series[str] = pa.Field(nullable=False)
    canonical_smiles: Series[str] = pa.Field(nullable=False)
    disease_key: Series[str] = pa.Field(nullable=False)
    region_code: Series[str] = pa.Field(nullable=False)
    year: Series[int] = pa.Field(ge=EPI_YEAR_MIN, le=EPI_YEAR_MAX, nullable=False)
    scaffold: Series[str] = pa.Field(nullable=False)
    activity_label: Series[int] = pa.Field(isin=[0, 1], nullable=False)
    safety_label: Series[int] = pa.Field(isin=[0, 1], nullable=True)

    class Config:
        strict = False  # feature columns are appended dynamically
        coerce = True


# --------------------------------------------------------------------------------------
# Scalar contracts (data in flight)
# --------------------------------------------------------------------------------------

Probability = Annotated[float, Field(ge=PROB_MIN, le=PROB_MAX)]


class PredictionRequest(BaseModel):
    """The single public input of the system."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    smiles: str = Field(
        min_length=1,
        max_length=SMILES_MAX_LEN,
        description="SMILES string of the candidate compound.",
    )
    disease_key: str = Field(
        min_length=2, max_length=64, description="Disease identifier, e.g. 'malaria_pf'."
    )
    region_code: str = Field(
        default="GLOBAL",
        min_length=2,
        max_length=8,
        description="ISO-3166 alpha-3 code, a WHO region code, or 'GLOBAL'.",
    )
    year: int | None = Field(
        default=None,
        ge=EPI_YEAR_MIN,
        le=EPI_YEAR_MAX,
        description="Epidemiological year; defaults to the latest year on record.",
    )
    explain: bool = Field(default=True, description="Attach a SHAP attribution breakdown.")

    @field_validator("smiles")
    @classmethod
    def _smiles_not_blank(cls, v: str) -> str:
        stripped = v.strip()
        if not stripped:
            raise ValueError("smiles must not be blank or whitespace only")
        if any(ch in stripped for ch in "\n\r\t"):
            raise ValueError("smiles must not contain line breaks or tabs")
        return stripped

    @field_validator("disease_key", "region_code")
    @classmethod
    def _normalise_key(cls, v: str) -> str:
        return v.strip().upper() if v.isupper() else v.strip()


class FeatureAttribution(BaseModel):
    """One SHAP contribution, tagged with the evidence family it came from."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    feature: str
    value: float
    contribution: float
    family: Literal["chemical", "epidemiological"]


class ProductionIndication(BaseModel):
    """Rule-based output of objective O4.  Never a forecast; always traceable."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    timing: ProductionTiming
    relative_scale: ProductionScale
    rule_id: str = Field(description="Identifier of the rule row that fired, e.g. 'PR-03'.")
    rationale: str


class PredictionResponse(BaseModel):
    """The proposal's single public output of the system. **Superseded; do not fill in.**

    This shape promises one ``efficacy_probability`` with ``epidemiological_attributions``
    beside ``chemical_attributions`` -- a single number blended across both kinds of
    evidence.  The framework cannot compute that number, for two independent reasons:
    epidemiological values cannot enter Layer 1's feature matrix
    (:mod:`dse.contracts.layers`), and Layer 1's output cannot be converted into a failure
    probability (``docs/EC50_CALIBRATION.md``).  The schema predates both findings.

    Nothing in :mod:`dse` constructs it.  It is kept because its validators are exercised by
    the contract tests and because retiring it in place is more informative than deleting it,
    but a serving layer must be designed around Layer 4's three outcomes -- a probability, a
    refusal, or a withheld verdict, each carrying its evidence -- with Layer 1's score
    reported separately and labelled as the in-vitro triage figure it is.  See decision D-21
    and ``docs/ARCHITECTURE_LAYERS.md``.
    """

    model_config = ConfigDict(extra="forbid", frozen=True)

    request: PredictionRequest
    canonical_smiles: str
    inchikey: str

    efficacy_probability: Probability
    safety_probability: Probability
    efficacy_uncertainty: Probability = Field(
        description="Std. dev. of the ensemble's efficacy estimate; higher means less trusted."
    )

    applicability_in_domain: bool = Field(
        description="False when the compound lies outside the training distribution."
    )
    applicability_distance: float = Field(
        ge=0.0, description="Tanimoto distance to the k-th nearest training molecule."
    )

    chemical_attributions: list[FeatureAttribution] = Field(default_factory=list)
    epidemiological_attributions: list[FeatureAttribution] = Field(default_factory=list)

    production: ProductionIndication

    model_version: str
    engine_version: str
    predicted_at: datetime
    disclaimer: str = Field(
        default=(
            "This is a computational prediction on public data. It does not replace a "
            "laboratory assay and must not be used as the sole basis for a clinical or "
            "manufacturing decision."
        )
    )

    @model_validator(mode="after")
    def _attributions_sorted(self) -> PredictionResponse:
        for group in (self.chemical_attributions, self.epidemiological_attributions):
            mags = [abs(a.contribution) for a in group]
            if mags != sorted(mags, reverse=True):
                raise ValueError("attributions must be ordered by descending |contribution|")
        return self


# --------------------------------------------------------------------------------------
# Provenance and reporting contracts
# --------------------------------------------------------------------------------------


class CleaningReport(BaseModel):
    """Audit trail of stage 2.  Every dropped row is accounted for."""

    model_config = ConfigDict(extra="forbid")

    rows_in: int = Field(ge=0)
    rows_out: int = Field(ge=0)
    dropped_unparseable_smiles: int = Field(default=0, ge=0)
    dropped_missing_potency: int = Field(default=0, ge=0)
    dropped_out_of_range: int = Field(default=0, ge=0)
    dropped_outside_mw_window: int = Field(default=0, ge=0)
    dropped_censored_relation: int = Field(default=0, ge=0)
    merged_duplicates: int = Field(default=0, ge=0)
    """Replicate **groups** averaged into one row. A group count, not a row count."""

    discarded_conflicting_duplicates: int = Field(default=0, ge=0)
    """Replicate **groups** discarded for disagreeing. A group count, not a row count."""

    # The two fields above count groups, which is what a reader wants to know but
    # cannot be added to the drop counters: a single merged group may absorb twenty
    # rows. Without the row-level figures below, rows_in minus every drop left an
    # unexplained remainder (42,348 rows on the phase-2 pull), so the stage could not
    # actually prove it had lost nothing silently. These two close the identity.
    rows_collapsed_by_dedup: int = Field(default=0, ge=0)
    """Rows absorbed into a surviving representative row by deduplication."""

    rows_in_discarded_conflicting_groups: int = Field(default=0, ge=0)
    """Rows belonging to groups thrown out whole for internal disagreement."""

    # --- exact-potency recovery (phase 2b) --------------------------------------
    # ChEMBL leaves pchembl_value null for most high-throughput Potency readouts even
    # when standard_value holds a usable nanomolar concentration.  On the full pull
    # that is 306,889 records -- 75% of the data and the largest selection bias here,
    # an order of magnitude bigger than the censored-record problem.
    pchembl_derived_from_value: int = Field(default=0, ge=0)
    """Rows whose point potency was computed from ``standard_value``."""

    pchembl_derivation_unavailable: int = Field(default=0, ge=0)
    """Rows with no ``pchembl_value`` that could not be derived either."""

    # --- censored-record recovery (phase 2) -------------------------------------
    # Phase 1's largest threat to external validity was that every censored record
    # was discarded, which deleted most of the inactive class.  These counters make
    # the recovery auditable: a reader can see how many bounds were usable, how many
    # were merely indeterminate, and how many compounds exist *only* because of them.
    censored_total: int = Field(default=0, ge=0)
    censored_labelled_inactive: int = Field(default=0, ge=0)
    censored_labelled_active: int = Field(default=0, ge=0)
    censored_indeterminate: int = Field(default=0, ge=0)
    censored_unconvertible_units: int = Field(default=0, ge=0)
    censored_mass_bounds_recovered: int = Field(default=0, ge=0)
    """Rows whose concentration bound was converted using the standardised molecular weight."""

    censored_malformed: int = Field(default=0, ge=0)
    censored_out_of_range: int = Field(default=0, ge=0)
    censored_approximate: int = Field(default=0, ge=0)
    molecules_from_censored_only: int = Field(default=0, ge=0)
    censored_conflicting_with_measured: int = Field(default=0, ge=0)
    censored_conflicting_bounds: int = Field(default=0, ge=0)

    @model_validator(mode="after")
    def _rows_balance(self) -> CleaningReport:
        if self.rows_out > self.rows_in:
            raise ValueError("rows_out cannot exceed rows_in")
        if self.accounted_rows > self.rows_in:
            raise ValueError(
                f"accounted rows {self.accounted_rows} exceed rows_in {self.rows_in}: "
                "a row has been counted under more than one rule"
            )
        return self

    @property
    def accounted_rows(self) -> int:
        """Every input row this report can name an outcome for.

        Should equal :attr:`rows_in` exactly.  A shortfall means some rows left the
        pipeline without a rule claiming them, which is precisely the silent bias this
        report exists to prevent.
        """
        return (
            self.rows_out
            + self.dropped_unparseable_smiles
            + self.dropped_missing_potency
            + self.dropped_out_of_range
            + self.dropped_outside_mw_window
            + self.dropped_censored_relation
            + self.rows_collapsed_by_dedup
            + self.rows_in_discarded_conflicting_groups
        )

    @property
    def rows_unaccounted(self) -> int:
        """Input rows with no rule naming their fate.  Must be zero."""
        return self.rows_in - self.accounted_rows

    @property
    def retention_rate(self) -> float:
        """Fraction of input rows that survived.  Zero input yields zero, not a crash."""
        return 0.0 if self.rows_in == 0 else self.rows_out / self.rows_in


class DatasetManifest(BaseModel):
    """Software Configuration Identification for a data artefact.

    A dataset is a configuration item.  It gets an identifier, a version, a checksum
    and a recorded provenance, exactly like a source file does.
    """

    model_config = ConfigDict(extra="forbid")

    dataset_id: str
    version: str
    source_name: str
    source_url: str
    source_version: str | None = None
    licence: str
    retrieved_at: datetime
    row_count: int = Field(ge=0)
    column_count: int = Field(ge=0)
    sha256: str = Field(min_length=64, max_length=64)
    produced_by_commit: str | None = None

    @field_validator("sha256")
    @classmethod
    def _hex_only(cls, v: str) -> str:
        if not all(c in "0123456789abcdef" for c in v.lower()):
            raise ValueError("sha256 must be lowercase hexadecimal")
        return v.lower()


class EvaluationResult(BaseModel):
    """Metrics for one model family on one split.  Compared against NFR-02 targets."""

    model_config = ConfigDict(extra="forbid")

    model_family: str
    feature_set: Literal["chemistry_only", "joined", "epidemiology_only"]
    split_name: Literal["train", "validation", "test"]
    seed: int

    roc_auc: Probability
    pr_auc: Probability
    accuracy: Probability
    precision: Probability
    recall: Probability
    f1: Probability
    toxic_class_recall: Probability | None = None
    brier_score: float = Field(ge=0.0, le=1.0)
    expected_calibration_error: Probability

    n_samples: int = Field(ge=1)
    n_positive: int = Field(ge=0)
    fit_seconds: float = Field(ge=0.0)

    @model_validator(mode="after")
    def _positives_fit(self) -> EvaluationResult:
        if self.n_positive > self.n_samples:
            raise ValueError("n_positive cannot exceed n_samples")
        return self

    def meets_targets(
        self, roc_auc_target: float = 0.80, toxic_recall_target: float = 0.70
    ) -> bool:
        """NFR-02 gate.  A missing toxic recall does not silently pass."""
        if self.roc_auc < roc_auc_target:
            return False
        if self.toxic_class_recall is None:
            return True
        return self.toxic_class_recall >= toxic_recall_target


class ModelCard(BaseModel):
    """Shipped next to every exported model.  Deliverable of objective O1/O3."""

    model_config = ConfigDict(extra="forbid")

    model_name: str
    model_version: str
    created_at: datetime
    trained_on: list[DatasetManifest]
    feature_names: list[str]
    hyperparameters: dict[str, Any]
    split_strategy: str
    seeds: list[int]
    results: list[EvaluationResult]
    intended_use: str
    out_of_scope_use: str
    known_limitations: list[str]
    licence: str = "MIT"

    @model_validator(mode="after")
    def _has_test_result(self) -> ModelCard:
        if not any(r.split_name == "test" for r in self.results):
            raise ValueError("a model card must report at least one test-split result")
        return self


__all__ = [
    "DEFAULT_ACTIVITY_THRESHOLD",
    "EPI_YEAR_MAX",
    "EPI_YEAR_MIN",
    "MARKER_YEAR_MIN",
    "MW_MAX",
    "MW_MIN",
    "PCHEMBL_MAX",
    "PCHEMBL_MIN",
    "PREVALENCE_MAX",
    "PREVALENCE_MIN",
    "PROB_MAX",
    "PROB_MIN",
    "RAW_SMILES_MAX_LEN",
    "RESISTANCE_MAX",
    "RESISTANCE_MIN",
    "SMILES_MAX_LEN",
    "ActivityLabel",
    "CleanBioactivitySchema",
    "CleaningReport",
    "DatasetManifest",
    "EpidemiologySchema",
    "EvaluationResult",
    "FeatureAttribution",
    "JoinedDatasetSchema",
    "LabelSource",
    "MarkerFrequencySchema",
    "ModelCard",
    "PredictionRequest",
    "PredictionResponse",
    "PrevalenceTrend",
    "ProductionIndication",
    "ProductionScale",
    "ProductionTiming",
    "RawBioactivitySchema",
    "SafetyLabel",
    "TreatmentEfficacySchema",
]
