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

and the consequence matters more than the algebra: where every ``pi_c`` is zero, the data
constrain only the **product** of the wild-type failure probabilities.  No amount of this
evidence can separate ``phi_artemisinin,wt`` from ``phi_partner,wt`` -- an arm reports one
outcome, not one per component.  A fit that returned both separately would be reporting the
optimiser's starting point as a measurement.

So the parameters here are the ones the data identify: ``product_wild_type`` for the whole
therapy and one ``ratio`` per component.  The factors are left unseparated and said to be
unseparated.  Monotherapy arms would break the degeneracy -- there are 9 of them, 488
patients -- which is noted as a route, not used as one.
"""

from __future__ import annotations

import logging
import math
from collections.abc import Collection, Iterator, Mapping, Sequence
from dataclasses import dataclass
from itertools import pairwise
from typing import Final

import numpy as np
import numpy.typing as npt
import pandas as pd
from scipy.optimize import minimize

logger = logging.getLogger(__name__)

FloatArray = npt.NDArray[np.float64]

__all__ = [
    "ArmTable",
    "BacktestResult",
    "CalibrationBin",
    "PhiFit",
    "assemble_arms",
    "calibration_table",
    "fit_failure_model",
    "predict_failure",
    "region_folds",
    "run_backtest",
]

MINIMUM_TRAIN_REGIONS: Final[int] = 5
"""Floor for a training fold, matching :func:`dse.eval.metrics.minimum_clusters` at the
default alpha: below five clusters a percentile interval is not merely wide, it does not
exist."""

RATIO_CEILING: Final[float] = 50.0
"""Upper bound on ``phi_mut / phi_wt``.  Not a belief about biology -- a guard against an
optimiser running to infinity on a cell with no resistant arms, which would be reported as
a finding if left unbounded."""


# --------------------------------------------------------------------------------------
# Assembling the evidence
# --------------------------------------------------------------------------------------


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


def _mutant_mass(
    table: pd.DataFrame | None, region: str, year_start: int, year_end: int
) -> float | None:
    """Isolate-weighted mutant fraction over the surveyed years inside an arm's own span.

    The span, not the start year.  785 of the download's 1 714 arms run over more than one
    calendar year, and matching on the start year alone reads a study that began before
    resistance arrived as though it had been conducted before resistance arrived.  An arm
    whose span contains no surveyed year is dropped: there is nothing to check it against.
    """
    if table is None:
        return None
    seen = [
        (region, year) for year in range(year_start, year_end + 1) if (region, year) in table.index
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
    no_survey_reason = "no survey in the arm's own span"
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
                by_gene.get(gene), str(arm.region_code), int(arm.year_start), int(arm.year_end)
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
            f"no arm survived the join: {no_survey} had no survey inside their own span "
            f"and {too_thin} fell below the patient floor, so there is nothing to back-test"
        )
    return ArmTable(frame=frame.reset_index(drop=True), components=components, dropped=dropped)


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

    def describe(self) -> str:
        parts = ", ".join(f"{name} x{ratio:.2f}" for name, ratio in sorted(self.ratios.items()))
        state = "" if self.converged else " [DID NOT CONVERGE]"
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
    failures = np.asarray(arms["failures"], dtype=np.float64)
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


def _log_score(predicted: FloatArray, arms: pd.DataFrame) -> float:
    """Mean per-patient log-likelihood. Higher is better; it is comparable across models."""
    p = np.clip(predicted, 1e-9, 1.0 - 1e-9)
    failures = np.asarray(arms["failures"], dtype=np.float64)
    patients = np.asarray(arms["patients"], dtype=np.float64)
    total = float(np.sum(failures * np.log(p) + (patients - failures) * np.log1p(-p)))
    return total / float(patients.sum())


def _brier(predicted: FloatArray, arms: pd.DataFrame) -> float:
    patients = np.asarray(arms["patients"], dtype=np.float64)
    observed = np.asarray(arms["failure_rate"], dtype=np.float64)
    return float(np.sum(patients * (predicted - observed) ** 2) / patients.sum())


@dataclass(frozen=True)
class BacktestResult:
    """Held-out performance, and the baseline it has to beat to mean anything."""

    arms: int
    patients: int
    regions: int
    folds: int
    model_log_score: float
    baseline_log_score: float
    model_brier: float
    baseline_brier: float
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
        """Whether knowing what circulates here helped at all, on held-out countries."""
        return self.model_log_score > self.baseline_log_score

    def describe(self) -> str:
        verdict = "BEATS" if self.beats_baseline else "DOES NOT BEAT"
        return (
            f"{self.arms} held-out arms, {self.patients} patients, {self.regions} regions, "
            f"{self.folds} folds: log score {self.model_log_score:.5f} vs baseline "
            f"{self.baseline_log_score:.5f} -- Layer 3 {verdict} the pooled rate"
        )


def run_backtest(table: ArmTable, *, folds: int = 5, seed: int = 42) -> BacktestResult:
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
        model_log_score=_log_score(model, held_out),
        baseline_log_score=_log_score(baseline, held_out),
        model_brier=_brier(model, held_out),
        baseline_brier=_brier(baseline, held_out),
        calibration=calibration_table(model, held_out),
        fits=tuple(fits),
        held_out_by_fold=tuple(held_by_fold),
        dropped=table.dropped,
    )
