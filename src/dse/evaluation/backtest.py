"""Back-test Layer 3: does knowing what circulates here improve the answer, or not?

Everything else in this repository measures whether the pipeline is internally consistent.
This measures whether it is **right**, and it is the only test that can.  The design was
settled by measurement before any of it was written; `docs/BACKTEST_DESIGN.md` records the
commands and what they returned.

The question is deliberately narrow and falsifiable: **does a prediction that uses Layer 3
beat one that ignores it?**  The comparison is against the pooled failure rate -- the
answer a clinician already has without this project.  If Layer 3 does not beat it, that is
the finding, and it is the finding the whole contribution rests on.

What this module does **not** do is run :func:`dse.decision.combine.decide`.  It cannot:
``phi`` is measured at the wild-type end only (D-25), and ``require_clinical_phi`` refuses
to assemble a therapy with an invented resistant end rather than guessing one.  So the
resistant end is **estimated from training regions and tested on held-out ones**, which is
a stronger claim anyway.  A fitted parameter that does not transfer is a result; an assumed
one is an opinion.

Three commitments, each of which exists because its opposite is the easy mistake:

* **Split by region, never at random.**  The same country on both sides lets a model
  memorise a place instead of learning a mechanism.  That is the Layer 3 form of the leak
  group-aware splitting already prevents in Layer 1, and it would make every number here
  look better than it is.
* **Report calibration, not accuracy.**  The output is a probability.  A single score
  hides exactly the failure that matters: confident predictions that are wrong.
* **Report the baseline beside it, always.**  A number with no baseline cannot be judged.

Identifiability, which decides the parameterisation
---------------------------------------------------
An artemisinin-based combination fails only if **both** halves fail, so for components
indexed by ``c``::

    F = prod_c q_c      and      q_c = (1 - pi_c) * phi_c,wt + pi_c * phi_c,mut

Write ``a_c = phi_c,wt`` and ``r_c = phi_c,mut / phi_c,wt``.  Then::

    F = (prod_c a_c) * prod_c (1 + (r_c - 1) * pi_c)

and the consequence matters more than the algebra: ``F`` depends on the individual
``a_c`` **only** through their product, at every value of ``pi``, not merely where ``pi``
is zero.  No amount of this evidence can separate ``phi_artemisinin,wt`` from
``phi_partner,wt`` -- an arm reports one outcome, not one per component.  A fit that
returned both separately would be reporting the optimiser's starting point as a
measurement.

So the parameters here are the ones the data identify: ``product_wild_type`` for the whole
therapy and one ``ratio`` per component.  The factors are left unseparated and said to be
unseparated.  Monotherapy arms would break the degeneracy -- there are 9 of them, 488
patients -- which is noted as a route, not used as one.

One further degeneracy follows from the same algebra and is **not** a property of the data,
which matters because a review of PR #8 found it being read as one.  Substituting
``pi_c -> 1 - pi_c`` gives::

    P * (1 + (r - 1)(1 - pi)) = (P * r) * (1 + (1/r - 1) * pi)

so reading a component in the opposite direction is an exact reparameterisation of the same
model: ``P -> P * r`` and ``r -> 1/r``, with the likelihood, every prediction and every
score unchanged.  The ``inverted`` argument of :func:`assemble_arms` therefore cannot make
a single-therapy fit better or worse.  What it does change is which parameter is well
conditioned -- where ``pi`` sits near one, ``P`` and ``r`` are nearly aliased and the
reported ratio wanders -- and whether :data:`RATIO_CEILING` binds, since a ratio of 50
in one direction is a ratio of 0.02 in the other.  Orientation still matters for the
*meaning* of the number, and across pooled therapies it matters for the fit; within one
therapy it is a change of coordinates and must not be reported as a correction to a score.
"""

from __future__ import annotations

import logging
import math
from collections.abc import Collection, Iterator, Mapping, Sequence
from dataclasses import dataclass
from itertools import pairwise
from typing import Final, Literal

import numpy as np
import numpy.typing as npt
import pandas as pd
from scipy.optimize import minimize

from dse.decision.assemble import ComponentMarker, resolve_component_marker

logger = logging.getLogger(__name__)

FloatArray = npt.NDArray[np.float64]

__all__ = [
    "DEFAULT_LOOK_BACK_YEARS",
    "SURVEY_WINDOWS",
    "ArmTable",
    "BacktestResult",
    "CalibrationBin",
    "PhiFit",
    "ScoreDifference",
    "SurveyWindow",
    "assemble_arms",
    "calibration_table",
    "fit_failure_model",
    "predict_failure",
    "readable_components",
    "region_folds",
    "run_backtest",
    "score_difference",
    "survey_years",
]

MINIMUM_TRAIN_REGIONS: Final[int] = 5
"""Floor for a training fold, matching :func:`dse.eval.metrics.minimum_clusters` at the
default alpha: below five clusters a percentile interval is not merely wide, it does not
exist."""

SurveyWindow = Literal["contemporaneous", "prospective"]
"""Which surveys an arm is allowed to be scored against.

``"contemporaneous"`` reads every surveyed year inside the arm's own span.  That measures
**association**: whether local genotype mixture and observed failure move together.  It is
not what deployment looks like, because at deployment the arm's own years have not happened
yet.

``"prospective"`` reads only surveys that closed **strictly before** the arm began, inside
a bounded look-back.  That is the question `docs/BACKTEST_DESIGN.md` section 1 actually
poses -- "give the framework only what was knowable before it" -- and it is the only one of
the two whose score can be called a prediction.
"""

SURVEY_WINDOWS: Final[tuple[SurveyWindow, ...]] = ("contemporaneous", "prospective")

DEFAULT_LOOK_BACK_YEARS: Final[int] = 5
"""How far back a prospective survey may be drawn from, in years.

Measured, not chosen.  Across the 417 region-years of ``pfk13`` in the committed download,
the mean absolute change in a region's isolate-weighted mutant mass between two surveys
grows with the gap between them: 0.070 at one year, 0.074 at two, 0.102 at three, 0.101 at
four, 0.101 at five, then 0.120 at six, 0.145 at seven, 0.195 at nine and 0.236 at ten.
Two region-years drawn from *different countries at random* differ by 0.211 on average --
so by about a decade a prior survey of the same place carries no more information about it
than a survey of somewhere else entirely.

Five years is the last gap whose drift stays under half of that no-information level
(0.101 against 0.211; six years is 0.120, or 57% of it).  The bound is therefore where a
prior survey stops being mostly signal, and the back-test reports the answer at three years
and unbounded beside it so the choice can be seen rather than trusted.

A bound is needed at all because the alternative is unbounded: the download's oldest usable
``pfk13`` survey is from 1993, and an arm that began in 2025 would otherwise be scored
against it.
"""

RATIO_CEILING: Final[float] = 50.0
"""Upper bound on ``phi_mut / phi_wt``.  Not a belief about biology -- a guard against an
optimiser running to infinity on a cell with no resistant arms.

It is a bound, so a fit may rest on it, and a fit resting on a bound is not an estimate of
anything: the likelihood is still rising where the bound stops it.  :attr:`PhiFit.at_bound`
names every parameter in that state, because the alternative -- which PR #8 shipped -- is a
boundary solution printed beside interior ones with nothing to tell them apart.  The bound
was reached in one of five artemether-lumefantrine folds, so it is load-bearing rather than
decorative."""


# --------------------------------------------------------------------------------------
# Assembling the evidence
# --------------------------------------------------------------------------------------


def readable_components(
    drug_names: Sequence[str],
    *,
    markers: pd.DataFrame,
    measured_kinds: Mapping[str, str],
) -> tuple[dict[str, str], tuple[str, ...]]:
    """Which gene stands for each component, and which of them read the wild type as risk.

    The back-test used to take both of those as arguments and the runner wrote them down by
    hand.  That is how ``pfmdr1`` **copy number** came to stand for lumefantrine: the
    knowledge base grades copy number for *mefloquine*, and grades lumefantrine against
    ``pfmdr1`` N86, a point mutation the WHO download does not carry.  The gene symbol
    matched, the join succeeded, and one drug's marker answered for another's -- the same
    class of error as applying ``pfk13`` to atovaquone-proguanil, which
    ``docs/BACKTEST_DESIGN.md`` section 4 records, one layer further in.

    So the pairing is resolved through :func:`dse.decision.assemble.resolve_component_marker`
    instead, against the same accepted strengths ``assemble_component`` uses, and the
    measured kind is checked too.  A drug it refuses is refused here: WHO grades no marker
    for lumefantrine or amodiaquine above ``yet_to_be_validated`` and restated that in 2022,
    so those components cannot be read at all, and saying so is the correct output rather
    than a limitation to work around.

    Raises
    ------
    dse.decision.assemble.AssemblyError
        Naming the drug and why its marker cannot stand for it.
    """
    genes: dict[str, str] = {}
    inverted: list[str] = []
    for drug_name in drug_names:
        resolved: ComponentMarker = resolve_component_marker(
            drug_name, markers=markers, measured_kinds=measured_kinds
        )
        genes[drug_name] = resolved.gene
        if resolved.inverted:
            inverted.append(drug_name)
    return genes, tuple(inverted)


@dataclass(frozen=True)
class ArmTable:
    """One row per treatment arm, with each component's local mutant fraction.

    ``dropped`` is not bookkeeping.  An arm leaves this table only for a stated reason, and
    the reasons are reported beside the result, because "we tested 202 arms" and "we tested
    202 of 868 arms" are different claims.
    """

    frame: pd.DataFrame
    components: tuple[str, ...]
    dropped: Mapping[str, int]
    window: SurveyWindow = "contemporaneous"
    """Which surveys the ``pi_*`` columns were drawn from.

    Carried on the table rather than left to the caller's memory because the two windows
    answer different questions and the number they produce is reported the same way.  A
    result labelled with the wrong one is the defect this field exists to make impossible.
    """

    look_back: int | None = None
    """The look-back in years for a prospective table, or ``None`` when contemporaneous."""

    def __post_init__(self) -> None:
        required = {"region_code", "year", "therapy", "patients", "failures", "failure_rate"}
        missing = sorted(required - set(self.frame.columns))
        if missing:
            raise ValueError(f"the arm table is missing {missing}")
        for component in self.components:
            if f"pi_{component}" not in self.frame.columns:
                raise ValueError(f"no local frequency column for component {component!r}")

    @property
    def regions(self) -> tuple[str, ...]:
        return tuple(sorted(self.frame["region_code"].unique()))

    def describe_window(self) -> str:
        """How the ``pi_*`` columns were obtained, in words a result can be labelled with."""
        if self.window == "contemporaneous":
            return "contemporaneous surveys (the arm's own span) -- ASSOCIATION, not prediction"
        return (
            "prospective surveys (strictly before the arm began, "
            f"{self.look_back}-year look-back)"
        )


def survey_years(
    window: SurveyWindow,
    year_start: int,
    year_end: int,
    *,
    look_back: int = DEFAULT_LOOK_BACK_YEARS,
) -> range:
    """The years an arm beginning in ``year_start`` may be scored against.

    This is the whole of the difference between measuring association and claiming
    prediction, and it is one function so that it can be tested on its own and so that no
    caller can half-implement it.

    * ``"contemporaneous"`` -> ``year_start .. year_end`` inclusive.  785 of the download's
      1 714 arms run over more than one calendar year, and matching on the start year alone
      reads a study that began before resistance arrived as though it had been conducted
      before resistance arrived.  Sound for association; it reads the arm's own years,
      which at deployment do not exist yet.
    * ``"prospective"`` -> ``year_start - look_back .. year_start - 1`` inclusive, and
      **never** ``year_start`` itself.  ``year_end`` is accepted and deliberately unused:
      an arm's own span is exactly what this window exists to keep out.

    ``look_back`` of 0 or less is refused rather than quietly returning an empty window,
    which would drop every arm and report it as missing data.
    """
    if window == "contemporaneous":
        return range(year_start, year_end + 1)
    if window == "prospective":
        if look_back < 1:
            raise ValueError(
                f"a look-back of {look_back} years admits no survey at all; "
                "a window that drops every arm is a bug, not a result"
            )
        # ``stop`` is ``year_start``, so ``year_start`` is excluded: the strictness of the
        # inequality is this line, and ``test_the_prospective_window_stops_before_the_arm
        # _begins`` fails if it becomes ``year_start + 1``.
        return range(year_start - look_back, year_start)
    raise ValueError(f"unknown survey window {window!r}; expected one of {SURVEY_WINDOWS}")


def _mutant_mass(
    table: pd.DataFrame | None,
    region: str,
    year_start: int,
    year_end: int,
    *,
    window: SurveyWindow = "contemporaneous",
    look_back: int = DEFAULT_LOOK_BACK_YEARS,
) -> float | None:
    """Isolate-weighted mutant fraction over the years :func:`survey_years` admits.

    An arm with no admitted surveyed year is dropped: there is nothing to check it against,
    and a default stood in for a measurement is the error this whole module is arranged
    against.
    """
    if table is None:
        return None
    seen = [
        (region, year)
        for year in survey_years(window, year_start, year_end, look_back=look_back)
        if (region, year) in table.index
    ]
    if not seen:
        return None
    rows = table.loc[seen]
    isolates = float(rows["denominator"].sum())
    if isolates <= 0:
        return None
    mass = 1.0 - float((rows["wild_type_fraction"] * rows["denominator"]).sum() / isolates)
    return min(max(mass, 0.0), 1.0)


def assemble_arms(
    efficacy: pd.DataFrame,
    wild_type: pd.DataFrame,
    *,
    component_genes: Mapping[str, str],
    therapies: Sequence[str],
    inverted: Collection[str] = (),
    follow_up_days: int = 28,
    species: str = "P. falciparum",
    minimum_patients: int = 20,
    window: SurveyWindow = "contemporaneous",
    look_back: int = DEFAULT_LOOK_BACK_YEARS,
) -> ArmTable:
    """Join treatment arms to each component's local genotype mixture.

    ``component_genes`` maps a component to the gene whose frequency stands for it, and
    ``inverted`` names the components whose risk-carrying class is the **wild type**, not
    the mutant.  Both must come from the mechanism knowledge base rather than from
    intuition.

    ``inverted`` is not a refinement.  The knowledge base grades lumefantrine against
    ``pfmdr1`` **N86** -- the wild-type allele, ``mutation_kind`` of
    ``wild_type_allele_selection`` -- while amodiaquine is graded against **N86Y**, the
    mutant.  The same gene points opposite ways for the two partner drugs, which is why
    :func:`dse.decision.assemble._direction_is_inverted` exists and why
    ``assemble_component`` refuses to put both in one pair of classes.  A first run of this
    back-test pooled artemether-lumefantrine with artesunate-amodiaquine and read "mutant
    fraction" as risk for both; the partner signal cancelled between them and one fold
    returned a protective ratio of 0.20, which was the inversion showing through the error.

    After orientation, ``pi_<component>`` is the fraction of local parasites in the class
    that **carries the risk**, whichever class that is.

    ``window`` chooses **which surveys an arm may be scored against**, and it decides what
    the resulting number is allowed to be called.  ``"contemporaneous"`` reads the arm's own
    span and measures association; ``"prospective"`` reads only surveys that closed before
    the arm began and is the one that answers section 1 of `docs/BACKTEST_DESIGN.md`.  The
    default is the contemporaneous one because that is what every number published from this
    module so far was produced by; a result from either must be labelled with
    :meth:`ArmTable.describe_window` rather than described generically.

    Applying one gene to every therapy is how a first pass of this analysis
    found treatment failure *collapsing* where resistance was near fixation: the arms were
    atovaquone-proguanil, which does not act through the artemisinin pathway at all.  The
    anomaly was in the question.  See `docs/BACKTEST_DESIGN.md` section 4.
    """
    components = tuple(component_genes)
    if not components:
        raise ValueError("a therapy with no readable component cannot be back-tested")

    usable = wild_type[wild_type["denominator"] > 0]
    by_gene = {
        gene: frame.set_index(["region_code", "year"])
        for gene, frame in usable.groupby("marker_gene")
    }

    arms = efficacy[
        (efficacy["species"] == species)
        & (efficacy["follow_up_days"] == follow_up_days)
        & (efficacy["therapy"].isin(list(therapies)))
    ]
    no_survey_reason = (
        "no survey in the arm's own span"
        if window == "contemporaneous"
        else f"no survey in the {look_back} years before the arm began"
    )
    too_thin_reason = "below the patient floor"
    dropped = {no_survey_reason: 0, too_thin_reason: 0}
    rows: list[dict[str, object]] = []
    for arm in arms.itertuples(index=False):
        patients = int(arm.sample_size)
        if patients < minimum_patients:
            dropped[too_thin_reason] += 1
            continue
        masses: dict[str, float] = {}
        for component, gene in component_genes.items():
            mass = _mutant_mass(
                by_gene.get(gene),
                str(arm.region_code),
                int(arm.year_start),
                int(arm.year_end),
                window=window,
                look_back=look_back,
            )
            if mass is None:
                break
            masses[component] = (1.0 - mass) if component in inverted else mass
        if len(masses) != len(components):
            dropped[no_survey_reason] += 1
            continue
        rate = float(arm.treatment_failure)
        rows.append(
            {
                "region_code": str(arm.region_code),
                "year": int(arm.year_start),
                "therapy": str(arm.therapy),
                "patients": patients,
                # Rounded to a count because the likelihood below is binomial. The rate is
                # kept beside it so the rounding is visible rather than implied.
                "failures": round(rate * patients),
                "failure_rate": rate,
                **{f"pi_{component}": mass for component, mass in masses.items()},
            }
        )
    frame = pd.DataFrame(rows)
    if frame.empty:
        no_survey, too_thin = dropped[no_survey_reason], dropped[too_thin_reason]
        raise ValueError(
            f"no arm survived the join: {no_survey} had {no_survey_reason} "
            f"and {too_thin} fell below the patient floor, so there is nothing to back-test"
        )
    return ArmTable(
        frame=frame.reset_index(drop=True),
        components=components,
        dropped=dropped,
        window=window,
        look_back=look_back if window == "prospective" else None,
    )


# --------------------------------------------------------------------------------------
# The failure model
# --------------------------------------------------------------------------------------


@dataclass(frozen=True)
class PhiFit:
    """What the training regions say, in the parameters they can actually identify.

    ``product_wild_type`` is ``prod_c phi_c,wt`` for the whole therapy, **not** any single
    component's wild-type failure probability.  The factors are not separable from this
    evidence: an arm reports one outcome, not one per component, so where every mutant
    fraction is zero the likelihood is flat along every path that holds the product fixed.
    Reporting a factor would be reporting the optimiser's starting point.

    ``ratios`` is ``phi_c,mut / phi_c,wt`` per component, which the slopes do identify.  A
    ratio of 1 means the marker made no difference; above 1 means resistance costs; below 1
    means the marker tracked something protective, which would be a finding, not an error,
    and is therefore not forbidden by the fit.
    """

    product_wild_type: float
    ratios: Mapping[str, float]
    log_likelihood: float
    regions: tuple[str, ...]
    converged: bool
    at_bound: tuple[str, ...] = ()
    """Parameters resting on a bound, which are not estimates.

    L-BFGS-B reports success at a boundary optimum, so ``converged`` alone cannot tell a
    fitted ratio from one the bound stopped.  Named rather than counted so a reader knows
    *which* number to disbelieve.
    """

    def describe(self) -> str:
        parts = ", ".join(f"{name} x{ratio:.2f}" for name, ratio in sorted(self.ratios.items()))
        state = "" if self.converged else " [DID NOT CONVERGE]"
        if self.at_bound:
            state += f" [AT BOUND: {', '.join(self.at_bound)}]"
        return (
            f"wild-type product {self.product_wild_type:.4f} ({parts}) "
            f"from {len(self.regions)} regions{state}"
        )


def _failure(product: float, ratios: Sequence[float], pis: Sequence[FloatArray]) -> FloatArray:
    out = np.full(len(pis[0]), product, dtype=np.float64)
    for ratio, pi in zip(ratios, pis, strict=True):
        out = out * (1.0 + (ratio - 1.0) * pi)
    return np.clip(out, 1e-9, 1.0 - 1e-9)


def predict_failure(fit: PhiFit, arms: pd.DataFrame, components: Sequence[str]) -> FloatArray:
    """The model's probability that the therapy fails, per arm."""
    pis = [np.asarray(arms[f"pi_{name}"], dtype=np.float64) for name in components]
    ratios = [float(fit.ratios[name]) for name in components]
    return _failure(fit.product_wild_type, ratios, pis)


def fit_failure_model(arms: pd.DataFrame, components: Sequence[str]) -> PhiFit:
    """Maximum-likelihood fit of the identified parameters to the observed counts.

    No ``seed``: L-BFGS-B from a fixed start is deterministic, and a seed parameter it
    never reads would promise a reproducibility guarantee that came from somewhere else.

    Binomial, not least squares: the observation is ``failures`` out of ``patients``, and a
    40-patient arm and a 400-patient arm are not equal evidence.  Least squares on the
    *rate* would weight them the same and let a handful of small arms set the answer.
    """
    if arms.empty:
        raise ValueError("cannot fit a failure model to no arms")
    pis = [np.asarray(arms[f"pi_{name}"], dtype=np.float64) for name in components]
    failures = np.asarray(arms["failures"], dtype=np.float64)
    patients = np.asarray(arms["patients"], dtype=np.float64)

    def negative_log_likelihood(theta: FloatArray) -> float:
        product = float(np.exp(theta[0]))
        if not 0.0 < product < 1.0:
            return float("inf")
        ratios = [float(value) for value in theta[1:]]
        if any(not 0.0 <= value <= RATIO_CEILING for value in ratios):
            return float("inf")
        p = _failure(product, ratios, pis)
        value = -float(np.sum(failures * np.log(p) + (patients - failures) * np.log1p(-p)))
        return value if math.isfinite(value) else float("inf")

    pooled = max(float(failures.sum() / patients.sum()), 1e-6)
    start = np.array([math.log(pooled)] + [1.0] * len(components), dtype=np.float64)
    bounds = [(math.log(1e-6), math.log(0.999))] + [(0.0, RATIO_CEILING)] * len(components)
    result = minimize(negative_log_likelihood, start, method="L-BFGS-B", bounds=bounds)
    names = ["product_wild_type", *components]
    at_bound = tuple(
        name
        for name, value, (low, high) in zip(names, result.x, bounds, strict=True)
        if math.isclose(value, low, abs_tol=1e-8) or math.isclose(value, high, abs_tol=1e-8)
    )
    if at_bound:
        # A boundary optimum is where the likelihood was still rising when the bound
        # stopped it, so the number is the bound and not a measurement. Said out loud
        # because L-BFGS-B calls it a success and nothing else would distinguish it.
        logger.warning("the failure-model fit rests on a bound for %s", ", ".join(at_bound))
    if not result.success:
        # Reported, never hidden. A fit that did not converge is a result about the data,
        # and silently returning its last iterate is how that gets lost.
        logger.warning("the failure-model fit did not converge: %s", result.message)
    return PhiFit(
        product_wild_type=float(np.exp(result.x[0])),
        ratios={name: float(value) for name, value in zip(components, result.x[1:], strict=True)},
        log_likelihood=-float(result.fun),
        regions=tuple(sorted(arms["region_code"].unique())),
        converged=bool(result.success),
        at_bound=at_bound,
    )


# --------------------------------------------------------------------------------------
# Splitting, which is where a back-test is usually quietly ruined
# --------------------------------------------------------------------------------------


def region_folds(
    arms: pd.DataFrame, *, folds: int = 5, seed: int = 42
) -> Iterator[tuple[pd.DataFrame, pd.DataFrame, tuple[str, ...]]]:
    """Leave-regions-out folds: every arm of a held-out country is held out together.

    A random split over arms would put Uganda 2019 in training and Uganda 2020 in test, and
    the model would score well by recognising Uganda.  Resistance, treatment policy, the
    season and the surveillance effort are all shared within a country, so a country is the
    unit of independence here -- the Layer 3 form of the group-aware splitting Layer 1
    already uses for compound scaffolds.

    Yields ``(train, test, held_out_regions)``.  A fold whose training side falls below
    :data:`MINIMUM_TRAIN_REGIONS` is skipped rather than reported on thin evidence.
    """
    regions = np.array(sorted(arms["region_code"].unique()))
    if len(regions) < folds:
        raise ValueError(
            f"{len(regions)} regions cannot make {folds} folds; "
            "a fold with no held-out country tests nothing"
        )
    rng = np.random.default_rng(seed)
    order = rng.permutation(len(regions))
    for chunk in np.array_split(order, folds):
        held = tuple(sorted(regions[chunk]))
        test = arms[arms["region_code"].isin(held)]
        train = arms[~arms["region_code"].isin(held)]
        if train["region_code"].nunique() < MINIMUM_TRAIN_REGIONS or test.empty:
            logger.warning(
                "skipping a fold: %d training regions is too few", train["region_code"].nunique()
            )
            continue
        yield train, test, held


# --------------------------------------------------------------------------------------
# What the answer is judged by
# --------------------------------------------------------------------------------------


@dataclass(frozen=True)
class CalibrationBin:
    """One band of predicted risk, with what actually happened inside it."""

    low: float
    high: float
    arms: int
    patients: int
    predicted: float
    observed: float

    @property
    def gap(self) -> float:
        return self.observed - self.predicted


def calibration_table(
    predicted: FloatArray,
    arms: pd.DataFrame,
    *,
    edges: Sequence[float] = (0.0, 0.02, 0.05, 0.10, 1.01),
) -> tuple[CalibrationBin, ...]:
    """Predicted against observed, by band of predicted risk, patient-weighted.

    Calibration rather than a single score because the output is a probability, and the
    failure that matters in a health setting is a confident prediction that is wrong -- a
    summary statistic averages that away with the cases where confidence was earned.
    """
    patients = np.asarray(arms["patients"], dtype=np.float64)
    failures = _observed_failures(arms)
    out: list[CalibrationBin] = []
    for low, high in pairwise(edges):
        mask = (predicted >= low) & (predicted < high)
        if not mask.any():
            continue
        weight = patients[mask].sum()
        out.append(
            CalibrationBin(
                low=float(low),
                high=float(high),
                arms=int(mask.sum()),
                patients=int(weight),
                predicted=float((predicted[mask] * patients[mask]).sum() / weight),
                observed=float(failures[mask].sum() / weight),
            )
        )
    return tuple(out)


def _observed_failures(arms: pd.DataFrame) -> FloatArray:
    """What actually happened, from the **published rate** rather than the rounded count.

    ``assemble_arms`` rounds the rate to a whole number of cases because the likelihood it
    is fitted with is binomial and a binomial wants a count.  Scoring does not: the log
    score and the Brier score are both well defined on the rate, the binomial coefficient
    is constant across the models being compared and cancels, and the rate is the datum
    WHO published.  Using the rounded count here instead left
    :func:`calibration_table` reporting a different observation from :func:`_brier` -- a
    0.3% disagreement on this download, below any reported precision, but two numbers
    answering one question with different answers.
    """
    patients = np.asarray(arms["patients"], dtype=np.float64)
    return np.asarray(arms["failure_rate"], dtype=np.float64) * patients


def _per_patient_log_likelihood(predicted: FloatArray, arms: pd.DataFrame) -> FloatArray:
    """Per-arm log-likelihood, not yet divided by anything.  Kept separable so the
    region-clustered interval can resample arms without recomputing the model."""
    p = np.clip(predicted, 1e-9, 1.0 - 1e-9)
    failures = _observed_failures(arms)
    patients = np.asarray(arms["patients"], dtype=np.float64)
    out: FloatArray = failures * np.log(p) + (patients - failures) * np.log1p(-p)
    return out


def _log_score(predicted: FloatArray, arms: pd.DataFrame) -> float:
    """Mean per-patient log-likelihood. Higher is better; it is comparable across models."""
    patients = np.asarray(arms["patients"], dtype=np.float64)
    return float(_per_patient_log_likelihood(predicted, arms).sum()) / float(patients.sum())


def _brier(predicted: FloatArray, arms: pd.DataFrame) -> float:
    patients = np.asarray(arms["patients"], dtype=np.float64)
    observed = np.asarray(arms["failure_rate"], dtype=np.float64)
    return float(np.sum(patients * (predicted - observed) ** 2) / patients.sum())


@dataclass(frozen=True)
class ScoreDifference:
    """Model minus baseline in per-patient log score, with how far that could be luck.

    A difference in the fifth decimal place reported without an interval is the shape of a
    result rather than one.  The interval resamples **countries**, not arms, because arms
    of one country share its resistance, its treatment policy, its season and its
    surveillance effort: resampling arms would treat 152 arms as 152 independent facts and
    narrow this about as much as the leak the region split exists to prevent.
    """

    difference: float
    low: float
    high: float
    model_better: float
    """Share of resamples in which the model scored better.  Not a p-value."""

    resamples: int

    @property
    def decided(self) -> bool:
        """Whether the interval excludes zero at all -- whether either side won."""
        return self.low > 0.0 or self.high < 0.0

    def describe(self) -> str:
        verdict = (
            ("model" if self.difference > 0 else "baseline") + " wins"
            if self.decided
            else "undecided"
        )
        return (
            f"difference {self.difference:+.5f} "
            f"[{self.low:+.5f}, {self.high:+.5f}] over {self.resamples} "
            f"country resamples -- {verdict}"
        )


def score_difference(
    model: FloatArray,
    baseline: FloatArray,
    arms: pd.DataFrame,
    *,
    seed: int = 7,
    resamples: int = 4000,
) -> ScoreDifference:
    """Paired model-minus-baseline log score with a country-clustered bootstrap interval."""
    if resamples < 1:
        raise ValueError("an interval needs at least one resample")
    model_ll = _per_patient_log_likelihood(model, arms)
    baseline_ll = _per_patient_log_likelihood(baseline, arms)
    patients = np.asarray(arms["patients"], dtype=np.float64)
    codes = np.asarray(arms["region_code"], dtype=object)
    difference = float(model_ll.sum() - baseline_ll.sum()) / float(patients.sum())

    where = {code: np.flatnonzero(codes == code) for code in np.unique(codes)}
    keys = np.array(sorted(where), dtype=object)
    rng = np.random.default_rng(seed)
    draws = np.empty(resamples, dtype=np.float64)
    for index in range(resamples):
        picked = rng.choice(len(keys), size=len(keys), replace=True)
        rows = np.concatenate([where[keys[item]] for item in picked])
        draws[index] = float(model_ll[rows].sum() - baseline_ll[rows].sum()) / float(
            patients[rows].sum()
        )
    low, high = (float(value) for value in np.percentile(draws, [2.5, 97.5]))
    return ScoreDifference(
        difference=difference,
        low=low,
        high=high,
        model_better=float(np.mean(draws > 0.0)),
        resamples=resamples,
    )


@dataclass(frozen=True)
class BacktestResult:
    """Held-out performance, and the baseline it has to beat to mean anything."""

    arms: int
    patients: int
    regions: int
    folds: int
    window: SurveyWindow
    """Which survey window the arms were joined on -- whether this is a prediction or not."""

    look_back: int | None
    """Look-back in years for a prospective run, ``None`` for a contemporaneous one."""

    model_log_score: float
    baseline_log_score: float
    model_brier: float
    baseline_brier: float
    difference: ScoreDifference
    calibration: tuple[CalibrationBin, ...]
    fits: tuple[PhiFit, ...]
    held_out_by_fold: tuple[tuple[str, ...], ...]
    """Which countries each fold was tested on.

    Recorded so the split can be audited rather than trusted: with this and
    :attr:`PhiFit.regions` a reader can check for themselves that no country sat on both
    sides of any fold, which is the one error that would make every number here flattering.
    """

    dropped: Mapping[str, int]

    @property
    def beats_baseline(self) -> bool:
        """Whether the point estimate came out ahead -- which is **not** whether it won.

        Read :attr:`difference` instead wherever the answer is going to be stated.  The
        sign of a difference in the fifth decimal place turns over between random fold
        assignments; ``difference.decided`` is the question of whether anything was shown.
        """
        return self.model_log_score > self.baseline_log_score

    def describe(self) -> str:
        if not self.difference.decided:
            verdict = "IS INDISTINGUISHABLE FROM"
        else:
            verdict = "BEATS" if self.beats_baseline else "DOES NOT BEAT"
        if self.window == "prospective":
            frame = f"PROSPECTIVE ({self.look_back}-year look-back, surveys before each arm)"
        else:
            frame = "CONTEMPORANEOUS (the arm's own span) -- association, not prediction"
        return (
            f"{frame}: {self.arms} held-out arms, {self.patients} patients, "
            f"{self.regions} regions, {self.folds} folds: log score "
            f"{self.model_log_score:.5f} vs baseline {self.baseline_log_score:.5f} -- "
            f"Layer 3 {verdict} the pooled rate ({self.difference.describe()})"
        )


def run_backtest(
    table: ArmTable, *, folds: int = 5, seed: int = 42, resamples: int = 4000
) -> BacktestResult:
    """Fit on training regions, predict held-out ones, and compare against ignoring Layer 3.

    The baseline is the pooled failure rate **of the training regions** -- what someone
    would say without this project, computed without touching the test side either.  Any
    other baseline would be unfair in one direction or the other.
    """
    frame = table.frame
    predictions: list[FloatArray] = []
    baselines: list[FloatArray] = []
    tested: list[pd.DataFrame] = []
    fits: list[PhiFit] = []
    held_by_fold: list[tuple[str, ...]] = []
    for train, test, held in region_folds(frame, folds=folds, seed=seed):
        held_by_fold.append(held)
        fit = fit_failure_model(train, table.components)
        fits.append(fit)
        predictions.append(predict_failure(fit, test, table.components))
        pooled = float(train["failures"].sum() / train["patients"].sum())
        baselines.append(np.full(len(test), pooled, dtype=np.float64))
        tested.append(test)
    if not tested:
        raise ValueError("every fold was skipped; there is not enough evidence to back-test")

    held_out = pd.concat(tested, ignore_index=True)
    model = np.concatenate(predictions)
    baseline = np.concatenate(baselines)
    return BacktestResult(
        arms=len(held_out),
        patients=int(held_out["patients"].sum()),
        regions=int(held_out["region_code"].nunique()),
        folds=len(fits),
        window=table.window,
        look_back=table.look_back,
        model_log_score=_log_score(model, held_out),
        baseline_log_score=_log_score(baseline, held_out),
        model_brier=_brier(model, held_out),
        baseline_brier=_brier(baseline, held_out),
        difference=score_difference(model, baseline, held_out, seed=seed, resamples=resamples),
        calibration=calibration_table(model, held_out),
        fits=tuple(fits),
        held_out_by_fold=tuple(held_by_fold),
        dropped=table.dropped,
    )
