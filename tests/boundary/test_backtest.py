"""Boundary tests for the Layer 3 back-test.

What is tested here is what can be *silently* wrong: a split that leaks a country across
the divide, a marker read in the wrong direction, a baseline computed from the test side.
Each of those makes the result look better than it is and none of them raises.
"""

from __future__ import annotations

import math
from importlib.util import find_spec

import numpy as np
import pandas as pd
import pytest

from dse.evaluation.backtest import (
    DEFAULT_LOOK_BACK_YEARS,
    assemble_arms,
    calibration_table,
    fit_failure_model,
    predict_failure,
    region_folds,
    run_backtest,
    survey_years,
)

pytestmark = pytest.mark.boundary

#: Two tests here read the *real* mechanism knowledge base, and loading it re-derives every
#: SMILES' InChIKey, which needs RDKit.  The CI job that exercises the core with the optional
#: engines absent uninstalls RDKit and re-runs the suite, so those two must skip there the way
#: ``test_decision_assembly.py`` and ``test_mechanism_kb.py`` do.
#:
#: Applied to the two rather than to the module, which is what those files do: the other 22
#: tests need no chemistry stack, and the leakage tests are precisely what a run proving the
#: core works without one should keep alive.  Reading the real knowledge base in those two is
#: the deliberate trade -- a fixture would let it drift away from the drug grades this module
#: now depends on without anything noticing, which is the error PR #8 made.
requires_knowledge_base = pytest.mark.skipif(
    find_spec("rdkit") is None,
    reason="the mechanism knowledge base verifies structures",
)


def _efficacy(rows: tuple[tuple[str, int, int, int, float], ...]) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "study_id": index + 1,
                "region_code": region,
                "year_start": start,
                "year_end": end,
                "therapy": "AL",
                "species": "P. falciparum",
                "sample_size": size,
                "follow_up_days": 28,
                "treatment_failure": failure,
            }
            for index, (region, start, end, size, failure) in enumerate(rows)
        ]
    )


def _wild_type(rows: tuple[tuple[str, int, float, int], ...]) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "region_code": region,
                "year": year,
                "marker_gene": "pfk13",
                "wild_type_fraction": fraction,
                "denominator": denominator,
            }
            for region, year, fraction, denominator in rows
        ]
    )


def _arms(n_regions: int = 10) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "region_code": f"R{index:02d}",
                "year": 2015 + (index % 5),
                "therapy": "AL",
                "patients": 100,
                "failures": 3,
                "failure_rate": 0.03,
                "pi_a": 0.1 * (index % 10),
            }
            for index in range(n_regions * 2)
        ]
    )


# ------------------------------------------------------------------- the split leaks or not


def test_no_country_appears_on_both_sides_of_any_fold() -> None:
    """The failure this whole module is arranged to prevent.

    A random split over arms would put Uganda 2019 in training and Uganda 2020 in test,
    and the model would score by recognising Uganda. Resistance, treatment policy, season
    and surveillance effort are shared within a country, so the country is the unit.
    """
    arms = _arms(10)
    seen_any = False
    for train, test, held in region_folds(arms, folds=5):
        seen_any = True
        assert set(train["region_code"]).isdisjoint(set(test["region_code"]))
        assert set(test["region_code"]) == set(held)
    assert seen_any, "no fold was produced, so nothing was checked"


def test_every_arm_of_a_held_out_country_is_held_out_together() -> None:
    """Holding out one arm of a country while training on another is the same leak."""
    arms = _arms(10)
    for train, test, held in region_folds(arms, folds=5):
        for region in held:
            assert (train["region_code"] == region).sum() == 0
            assert (test["region_code"] == region).sum() == (arms["region_code"] == region).sum()


def test_folds_cover_every_region_exactly_once() -> None:
    arms = _arms(10)
    covered: list[str] = []
    for _train, _test, held in region_folds(arms, folds=5):
        covered.extend(held)
    assert sorted(covered) == sorted(arms["region_code"].unique())


def test_too_few_regions_to_make_folds_is_refused() -> None:
    """Three countries cannot make five folds, and a fold with nothing held out tests nothing."""
    arms = _arms(10).head(3).assign(region_code=["A", "B", "C"])
    with pytest.raises(ValueError, match="cannot make"):
        list(region_folds(arms, folds=5))


def test_the_split_is_reproducible_for_a_given_seed() -> None:
    arms = _arms(10)
    first = [held for _, _, held in region_folds(arms, folds=5, seed=7)]
    second = [held for _, _, held in region_folds(arms, folds=5, seed=7)]
    assert first == second


# --------------------------------------------------------- the marker points the right way


def test_an_inverted_component_reads_the_wild_type_as_the_risk() -> None:
    """The knowledge base grades lumefantrine against pfmdr1 **N86**, the wild type.

    Reading "mutant fraction" as risk for lumefantrine inverts the predictor. Pooled with
    amodiaquine, which is graded against the mutant N86Y, the two signals cancel.
    """
    efficacy = _efficacy((("UG", 2020, 2020, 100, 0.05),))
    wild = _wild_type((("UG", 2020, 0.70, 200),))
    upright = assemble_arms(efficacy, wild, component_genes={"a": "pfk13"}, therapies=("AL",))
    flipped = assemble_arms(
        efficacy, wild, component_genes={"a": "pfk13"}, therapies=("AL",), inverted=("a",)
    )
    assert math.isclose(float(upright.frame["pi_a"].iloc[0]), 0.30)
    assert math.isclose(float(flipped.frame["pi_a"].iloc[0]), 0.70)


def test_an_arm_is_matched_across_its_whole_span_not_its_first_year() -> None:
    """785 of the download's arms span more than one year. Matching the start year reads a
    study that began before resistance arrived as conducted before resistance arrived."""
    efficacy = _efficacy((("UG", 2018, 2020, 100, 0.05),))
    wild = _wild_type((("UG", 2019, 0.50, 100), ("UG", 2020, 0.10, 100)))
    table = assemble_arms(efficacy, wild, component_genes={"a": "pfk13"}, therapies=("AL",))
    # (0.50*100 + 0.10*100)/200 = 0.30 wild type, so 0.70 mutant
    assert math.isclose(float(table.frame["pi_a"].iloc[0]), 0.70)


def test_an_arm_with_no_survey_in_its_span_is_dropped_and_counted() -> None:
    """Dropped silently is how "we tested 202 arms" hides "of 868"."""
    efficacy = _efficacy((("UG", 2020, 2020, 100, 0.05), ("KE", 1999, 1999, 100, 0.05)))
    wild = _wild_type((("UG", 2020, 0.90, 100),))
    table = assemble_arms(efficacy, wild, component_genes={"a": "pfk13"}, therapies=("AL",))
    assert len(table.frame) == 1
    assert table.dropped["no survey in the arm's own span"] == 1


# ------------------------------------------------- the prospective window cannot see ahead
#
# These are the tests for the examiner's rank-one finding: ``_mutant_mass`` averaged surveys
# over the clinical arm's own span, so an arm beginning in 2020 was scored against surveys
# *from* 2020.  At deployment those surveys do not exist.  Every test below is written so
# that it fails if the strictness of ``year < year_start`` is weakened, and each one was run
# against a deliberately broken selector before being committed; `docs/BACKTEST_DESIGN.md`
# section 8.6 records which failed and how many.


def test_the_prospective_window_stops_before_the_arm_begins() -> None:
    """The whole finding, at the one line that decides it.

    If ``survey_years`` ever returns ``year_start`` for the prospective window -- the
    one-character change from ``range(..., year_start)`` to ``range(..., year_start + 1)``
    -- then an arm is scored against a survey that had not closed when the question was
    asked, and every number downstream becomes an association presented as a prediction.
    """
    window = survey_years("prospective", 2020, 2024, look_back=5)
    assert max(window) == 2019, "the arm's own start year is visible to the prospective window"
    assert 2020 not in window
    for year in range(2020, 2030):
        assert year not in window, f"{year} is at or after the arm's start and must be invisible"


def test_the_prospective_window_ignores_the_arms_whole_span() -> None:
    """``year_end`` is accepted and must stay unused: the span is what the window excludes."""
    assert survey_years("prospective", 2020, 2020) == survey_years("prospective", 2020, 2029)


def test_the_prospective_window_is_bounded_at_the_look_back() -> None:
    window = survey_years("prospective", 2020, 2020, look_back=5)
    assert min(window) == 2015
    assert 2014 not in window
    assert len(window) == 5


def test_a_look_back_that_admits_nothing_is_refused_rather_than_dropping_every_arm() -> None:
    """A window of zero years drops every arm and reports it as missing data."""
    with pytest.raises(ValueError, match="admits no survey at all"):
        survey_years("prospective", 2020, 2020, look_back=0)


def test_an_unknown_survey_window_is_refused() -> None:
    with pytest.raises(ValueError, match="unknown survey window"):
        survey_years("retrospective", 2020, 2020)  # type: ignore[arg-type]


def test_a_prospective_arm_cannot_be_scored_against_a_survey_from_its_own_start_year() -> None:
    """The same guarantee through ``assemble_arms``, which is where it has to hold.

    The only survey in range is the arm's own start year.  Contemporaneously that arm is
    assembled; prospectively it must be dropped, because a 2020 survey is not knowable to
    someone asking in 2020 about a trial that begins in 2020.
    """
    efficacy = _efficacy((("UG", 2020, 2022, 100, 0.05),))
    wild = _wild_type((("UG", 2020, 0.30, 100),))
    contemporaneous = assemble_arms(
        efficacy, wild, component_genes={"a": "pfk13"}, therapies=("AL",)
    )
    assert len(contemporaneous.frame) == 1
    with pytest.raises(ValueError, match="nothing to back-test"):
        assemble_arms(
            efficacy,
            wild,
            component_genes={"a": "pfk13"},
            therapies=("AL",),
            window="prospective",
        )


def test_a_prospective_arm_reads_the_year_before_and_not_the_year_itself() -> None:
    """The boundary, with a survey on each side of it and different answers.

    2019 says 0.90 mutant, 2020 says 0.10.  A prospective join must return 0.90 exactly: if
    it returns 0.50 it averaged both, and if it returns 0.10 it read only the forbidden one.
    """
    efficacy = _efficacy((("UG", 2020, 2021, 100, 0.05),))
    wild = _wild_type((("UG", 2019, 0.10, 100), ("UG", 2020, 0.90, 100)))
    table = assemble_arms(
        efficacy, wild, component_genes={"a": "pfk13"}, therapies=("AL",), window="prospective"
    )
    assert math.isclose(float(table.frame["pi_a"].iloc[0]), 0.90)


def test_a_prospective_arm_with_no_earlier_survey_is_dropped_with_a_named_reason() -> None:
    """Dropped for a stated reason, never handed a default.

    The arm that keeps the table from being empty is the point: a bare "it raised" would
    also pass if the window dropped everything, so one arm must survive and the other must
    be counted under a reason naming the look-back.
    """
    efficacy = _efficacy((("UG", 2020, 2020, 100, 0.05), ("KE", 2020, 2020, 100, 0.05)))
    wild = _wild_type((("UG", 2018, 0.30, 100), ("KE", 2020, 0.30, 100)))
    table = assemble_arms(
        efficacy, wild, component_genes={"a": "pfk13"}, therapies=("AL",), window="prospective"
    )
    assert list(table.frame["region_code"]) == ["UG"]
    reason = f"no survey in the {DEFAULT_LOOK_BACK_YEARS} years before the arm began"
    assert table.dropped[reason] == 1, table.dropped
    assert "pi_a" in table.frame.columns
    assert not table.frame["pi_a"].isna().any(), "a dropped arm must not reappear as a default"


def test_a_survey_older_than_the_look_back_cannot_be_reached() -> None:
    """Unbounded look-back would score a 2025 arm against the download's 1993 surveys."""
    efficacy = _efficacy((("UG", 2020, 2020, 100, 0.05),))
    wild = _wild_type((("UG", 2010, 0.30, 100),))
    with pytest.raises(ValueError, match="nothing to back-test"):
        assemble_arms(
            efficacy,
            wild,
            component_genes={"a": "pfk13"},
            therapies=("AL",),
            window="prospective",
            look_back=5,
        )
    widened = assemble_arms(
        efficacy,
        wild,
        component_genes={"a": "pfk13"},
        therapies=("AL",),
        window="prospective",
        look_back=10,
    )
    assert len(widened.frame) == 1


def test_a_table_carries_the_window_that_produced_it() -> None:
    """A result labelled with the wrong window is the defect this field exists to prevent."""
    efficacy = _efficacy((("UG", 2020, 2020, 100, 0.05),))
    wild = _wild_type((("UG", 2018, 0.30, 100), ("UG", 2020, 0.30, 100)))
    contemporaneous = assemble_arms(
        efficacy, wild, component_genes={"a": "pfk13"}, therapies=("AL",)
    )
    prospective = assemble_arms(
        efficacy, wild, component_genes={"a": "pfk13"}, therapies=("AL",), window="prospective"
    )
    assert contemporaneous.window == "contemporaneous"
    assert contemporaneous.look_back is None
    assert "ASSOCIATION, not prediction" in contemporaneous.describe_window()
    assert prospective.window == "prospective"
    assert prospective.look_back == DEFAULT_LOOK_BACK_YEARS
    assert "prospective" in prospective.describe_window()


def test_a_backtest_result_says_which_window_it_came_from() -> None:
    """``describe()`` is what gets pasted into a document, so it carries the label."""
    from dse.evaluation.backtest import ArmTable

    arms = _arms(10)
    contemporaneous = run_backtest(ArmTable(frame=arms, components=("a",), dropped={}), folds=5)
    prospective = run_backtest(
        ArmTable(frame=arms, components=("a",), dropped={}, window="prospective", look_back=5),
        folds=5,
    )
    assert contemporaneous.window == "contemporaneous"
    assert "association, not prediction" in contemporaneous.describe()
    assert prospective.window == "prospective"
    assert "PROSPECTIVE" in prospective.describe()
    assert "5-year look-back" in prospective.describe()


def test_a_zero_denominator_survey_cannot_stand_in_for_a_measurement() -> None:
    """One real cell -- ET 2017 pfk13 -- has a zero denominator. It is not 'fully wild type'."""
    efficacy = _efficacy((("ET", 2017, 2017, 100, 0.05),))
    wild = _wild_type((("ET", 2017, 1.0, 0),))
    with pytest.raises(ValueError, match="nothing to back-test"):
        assemble_arms(efficacy, wild, component_genes={"a": "pfk13"}, therapies=("AL",))


# ------------------------------------------------------------------------ the model itself


def test_the_fit_recovers_a_mixture_it_was_given() -> None:
    """Synthetic truth: product 0.04, ratio 5. If the fit cannot find that, nothing it says
    about real data is worth reading."""
    rng = np.random.default_rng(0)
    pis = np.linspace(0.0, 1.0, 60)
    truth = 0.04 * (1.0 + 4.0 * pis)
    rows = [
        {
            "region_code": f"R{index:02d}",
            "year": 2020,
            "therapy": "AL",
            "patients": 5000,
            "failures": int(rng.binomial(5000, p)),
            "failure_rate": p,
            "pi_a": pi,
        }
        for index, (pi, p) in enumerate(zip(pis, truth, strict=True))
    ]
    fit = fit_failure_model(pd.DataFrame(rows), ("a",))
    assert fit.converged
    assert math.isclose(fit.product_wild_type, 0.04, rel_tol=0.08)
    assert math.isclose(fit.ratios["a"], 5.0, rel_tol=0.08)


def test_a_ratio_below_one_is_reported_rather_than_forbidden() -> None:
    """A marker that tracked something protective is a finding, not an error. Clamping it
    at 1 would hide the inversion that a wrongly-oriented predictor produces."""
    pis = np.linspace(0.0, 1.0, 40)
    rows = [
        {
            "region_code": f"R{i:02d}",
            "year": 2020,
            "therapy": "AL",
            "patients": 4000,
            "failures": int(4000 * 0.08 * (1.0 - 0.75 * pi)),
            "failure_rate": 0.08 * (1.0 - 0.75 * pi),
            "pi_a": pi,
        }
        for i, pi in enumerate(pis)
    ]
    fit = fit_failure_model(pd.DataFrame(rows), ("a",))
    assert fit.ratios["a"] < 1.0


def test_the_prediction_never_leaves_the_unit_interval() -> None:
    arms = _arms(6)
    fit = fit_failure_model(arms, ("a",))
    predicted = predict_failure(fit, arms, ("a",))
    assert np.all((predicted > 0.0) & (predicted < 1.0))


def test_fitting_nothing_is_refused() -> None:
    with pytest.raises(ValueError, match="no arms"):
        fit_failure_model(_arms(1).head(0), ("a",))


# ----------------------------------------------------------------- how the answer is judged


def test_calibration_is_patient_weighted_not_arm_weighted() -> None:
    """A 40-patient arm and a 4000-patient arm are not equal evidence about a probability."""
    arms = pd.DataFrame(
        [
            {
                "region_code": "A",
                "year": 2020,
                "therapy": "AL",
                "patients": 4000,
                "failures": 40,
                "failure_rate": 0.01,
                "pi_a": 0.0,
            },
            {
                "region_code": "B",
                "year": 2020,
                "therapy": "AL",
                "patients": 40,
                "failures": 20,
                "failure_rate": 0.50,
                "pi_a": 0.0,
            },
        ]
    )
    predicted = np.array([0.01, 0.01])
    (single,) = calibration_table(predicted, arms, edges=(0.0, 1.01))
    assert single.patients == 4040
    assert math.isclose(single.observed, 60 / 4040)
    assert single.observed < 0.05, "arm-weighting would have put this near 0.255"


def test_the_baseline_never_sees_the_test_side() -> None:
    """A baseline computed over everything would be told the answer, and would beat a model
    that was not. Then a real improvement and a leak look identical."""
    rng = np.random.default_rng(3)
    rows = []
    for index in range(40):
        region = f"R{index % 20:02d}"
        # one group of countries fails far more often than the other
        rate = 0.30 if index % 20 < 10 else 0.01
        rows.append(
            {
                "region_code": region,
                "year": 2020,
                "therapy": "AL",
                "patients": 200,
                "failures": int(rng.binomial(200, rate)),
                "failure_rate": rate,
                "pi_a": 0.0,
            }
        )
    arms = pd.DataFrame(rows)
    seen = 0
    for train, test, _held in region_folds(arms, folds=5, seed=1):
        pooled = float(train["failures"].sum() / train["patients"].sum())
        whole = float(arms["failures"].sum() / arms["patients"].sum())
        seen += 1
        # The two differ precisely because the training side excludes the held-out
        # countries. If they ever coincided, the baseline would be reading the test set.
        assert not math.isclose(pooled, whole, rel_tol=1e-9)
        assert len(test) > 0
    assert seen >= 4


def test_a_backtest_reports_the_baseline_beside_the_model() -> None:
    """A score with no baseline cannot be judged, so the result type carries both."""
    from dse.evaluation.backtest import ArmTable

    table = ArmTable(frame=_arms(10), components=("a",), dropped={})
    result = run_backtest(table, folds=5)
    assert result.folds >= 4
    assert math.isfinite(result.model_log_score)
    assert math.isfinite(result.baseline_log_score)
    assert isinstance(result.beats_baseline, bool)
    assert math.isfinite(result.difference.difference)
    # The verdict is one of three, because "worse by 0.00179" and "worse by nothing an
    # interval can see" are different findings and used to print the same word.
    assert any(
        phrase in result.describe()
        for phrase in ("BEATS", "DOES NOT BEAT", "IS INDISTINGUISHABLE FROM")
    )


# ------------------------------------------------- the leak tests that actually bite
#
# The four split tests above pass by construction. ``region_folds`` builds ``train`` as
# ``~isin(held)`` and ``test`` as ``isin(held)``, so their disjointness is a property of
# ``pandas.Series.isin`` and no bug in this module could break it. They are kept because
# they pin the contract, but they are not evidence. What they do not touch is the place a
# leak would actually live: ``run_backtest``, which decides which side each fit is trained
# on and which side it is scored on. Swapping ``train`` for ``test`` in either call passed
# the whole suite. These tests fail on that swap.


def _separated_arms() -> pd.DataFrame:
    """Twenty countries, half failing thirty times as often, and a marker that knows it.

    ``pi_a`` tracks the group, so a model that reads it genuinely outscores the pooled
    rate. That matters: with an uninformative marker the two scores coincide and a test
    comparing them proves nothing.
    """
    rng = np.random.default_rng(3)
    return pd.DataFrame(
        [
            {
                "region_code": f"R{index % 20:02d}",
                "year": 2020 + index // 20,
                "therapy": "AL",
                "patients": 200,
                "failures": int(rng.binomial(200, 0.30 if index % 20 < 10 else 0.01)),
                "failure_rate": 0.30 if index % 20 < 10 else 0.01,
                "pi_a": 0.9 if index % 20 < 10 else 0.1,
            }
            for index in range(40)
        ]
    )


def test_each_fold_is_fitted_without_the_countries_it_is_scored_on() -> None:
    """The audit :attr:`BacktestResult.held_out_by_fold` exists for, performed.

    ``PhiFit.regions`` is the countries the fit saw. If ``run_backtest`` ever fitted on the
    held-out side -- the one swapped line that would make every number here flattering --
    these two sets would overlap, and nothing else in this file would notice.
    """
    from dse.evaluation.backtest import ArmTable

    arms = _separated_arms()
    result = run_backtest(ArmTable(frame=arms, components=("a",), dropped={}), folds=5)
    every = set(arms["region_code"])
    assert len(result.fits) == len(result.held_out_by_fold)
    for fit, held in zip(result.fits, result.held_out_by_fold, strict=True):
        assert set(fit.regions).isdisjoint(set(held)), "a fit saw the countries it was scored on"
        assert set(fit.regions) | set(held) == every, "a country vanished from the fold"


def test_the_model_is_scored_on_the_held_out_arms_and_not_the_training_ones() -> None:
    """Predicting on the training side would score a memory, not a prediction."""
    from dse.evaluation.backtest import ArmTable

    arms = _separated_arms()
    result = run_backtest(ArmTable(frame=arms, components=("a",), dropped={}), folds=5)
    expected = sum(int(arms["region_code"].isin(held).sum()) for held in result.held_out_by_fold)
    assert result.arms == expected == len(arms)
    # Training on 16 countries and scoring on 4 would give 160 arms, not 40.
    assert result.arms != sum(
        int((~arms["region_code"].isin(held)).sum()) for held in result.held_out_by_fold
    )


def test_the_baseline_run_backtest_reports_is_the_training_pooled_rate() -> None:
    """Not merely "different from the whole-data rate" -- equal to the train-only one.

    The earlier test of this asserted that a pooled rate it computed itself differed from
    the whole-data rate. That is true of any subset of a split like this one and never
    touched :func:`run_backtest`, so a baseline computed over everything would have passed
    it. This recomputes what ``run_backtest`` must have done and checks the number, and
    checks the whole-data baseline would have given a *different* one.
    """
    from dse.evaluation.backtest import ArmTable, _log_score, region_folds

    arms = _separated_arms()
    table = ArmTable(frame=arms, components=("a",), dropped={})
    result = run_backtest(table, folds=5)

    train_only: list[float] = []
    leaked: list[float] = []
    tested: list[pd.DataFrame] = []
    whole = float(arms["failures"].sum() / arms["patients"].sum())
    for train, test, _held in region_folds(arms, folds=5):
        pooled = float(train["failures"].sum() / train["patients"].sum())
        train_only.extend([pooled] * len(test))
        leaked.extend([whole] * len(test))
        tested.append(test)
    held_out = pd.concat(tested, ignore_index=True)
    honest = _log_score(np.asarray(train_only), held_out)
    assert math.isclose(result.baseline_log_score, honest, rel_tol=1e-12)
    # If the baseline had been pooled over everything it would be a different number, so
    # this assertion is what makes the one above mean something.
    assert not math.isclose(honest, _log_score(np.asarray(leaked), held_out), rel_tol=1e-6)


# --------------------------------------------- the component a knowledge base refuses


@requires_knowledge_base
def test_the_partner_drugs_of_todays_acts_are_refused_rather_than_read() -> None:
    """WHO grades no marker for lumefantrine or amodiaquine above ``yet_to_be_validated``.

    PR #8 read both of them from ``pfmdr1`` anyway, by writing the pairing down by hand in
    the runner. ``assemble_component`` has always refused exactly this; so must the
    back-test, which is why the pairing is resolved rather than supplied.
    """
    from dse.decision.assemble import AssemblyError
    from dse.evaluation.backtest import readable_components
    from dse.ingest.who_threats_map import MEASURED_MUTATION_KIND
    from dse.mechanism.knowledge_base import load_resistance_markers

    markers = load_resistance_markers()
    for drug in ("lumefantrine", "amodiaquine"):
        with pytest.raises(AssemblyError, match="no marker usable as a genotype class"):
            readable_components((drug,), markers=markers, measured_kinds=MEASURED_MUTATION_KIND)

    genes, inverted = readable_components(
        ("artemether",), markers=markers, measured_kinds=MEASURED_MUTATION_KIND
    )
    assert genes == {"artemether": "pfk13"}
    assert inverted == ()


@requires_knowledge_base
def test_one_drugs_marker_cannot_stand_in_for_another_on_a_shared_gene() -> None:
    """``pfmdr1`` copy number is **mefloquine's** marker, and the download measures only it.

    The knowledge base grades lumefantrine and amodiaquine against ``pfmdr1`` *point
    mutations*, which this download does not carry at all. A frequency table keyed by gene
    cannot tell the two apart, so the gene symbol matches and the join succeeds -- which is
    how mefloquine's marker came to answer for lumefantrine's. The kind is checked too.
    """
    from dse.decision.assemble import AssemblyError, resolve_component_marker
    from dse.ingest.who_threats_map import MEASURED_MUTATION_KIND
    from dse.mechanism.knowledge_base import load_resistance_markers

    markers = load_resistance_markers()
    assert MEASURED_MUTATION_KIND["pfmdr1"] == "copy_number_amplification"
    assert MEASURED_MUTATION_KIND["pfk13"] == "point_mutation"

    # Mefloquine is the drug this download's pfmdr1 column actually speaks about.
    mefloquine = resolve_component_marker(
        "mefloquine", markers=markers, measured_kinds=MEASURED_MUTATION_KIND
    )
    assert mefloquine.gene == "pfmdr1"

    # Accepting lumefantrine's grade would still not make copy number its marker.
    widened = frozenset({"validated", "listed_molecular_marker", "yet_to_be_validated"})
    with pytest.raises(AssemblyError, match="measures pfmdr1 as"):
        resolve_component_marker(
            "lumefantrine",
            markers=markers,
            accepted_strengths=widened,
            measured_kinds=MEASURED_MUTATION_KIND,
        )
    # Without the kind check the same call succeeds, which is the hole being closed.
    assert (
        resolve_component_marker("lumefantrine", markers=markers, accepted_strengths=widened).gene
        == "pfmdr1"
    )


# ------------------------------------------- orientation is coordinates, not a correction


def test_reading_a_component_backwards_cannot_change_the_fit() -> None:
    """``pi -> 1 - pi`` is an exact reparameterisation, so no score may move.

    ``P * (1 + (r - 1)(1 - pi)) == (P * r) * (1 + (1/r - 1) * pi)``. PR #8's section 8.4
    reported its negative result as coming "from the corrected run" after flipping
    lumefantrine's orientation; within one therapy that flip cannot change a single number,
    and this test is here so the claim cannot be made again.
    """
    rng = np.random.default_rng(11)
    pis = np.linspace(0.05, 0.95, 50)
    rows = [
        {
            "region_code": f"R{index:02d}",
            "year": 2020,
            "therapy": "AL",
            "patients": 300,
            "failures": int(rng.binomial(300, 0.03 * (1.0 + 3.0 * pi))),
            "failure_rate": 0.03 * (1.0 + 3.0 * pi),
            "pi_a": pi,
        }
        for index, pi in enumerate(pis)
    ]
    upright = pd.DataFrame(rows)
    flipped = upright.assign(pi_a=1.0 - upright["pi_a"])

    one = fit_failure_model(upright, ("a",))
    other = fit_failure_model(flipped, ("a",))
    assert math.isclose(one.log_likelihood, other.log_likelihood, rel_tol=1e-6)
    assert np.allclose(
        predict_failure(one, upright, ("a",)), predict_failure(other, flipped, ("a",)), atol=1e-6
    )
    # And the parameters are the stated transform of each other.
    assert math.isclose(other.ratios["a"], 1.0 / one.ratios["a"], rel_tol=1e-3)
    assert math.isclose(
        other.product_wild_type, one.product_wild_type * one.ratios["a"], rel_tol=1e-3
    )


def test_a_fit_resting_on_a_bound_says_so_instead_of_reporting_the_bound() -> None:
    """L-BFGS-B calls a boundary optimum a success, so ``converged`` cannot be the flag.

    One of PR #8's five artemether-lumefantrine folds returned a ratio of exactly 50.00 --
    :data:`RATIO_CEILING` -- printed beside interior fits with nothing to distinguish it.
    """
    from dse.evaluation.backtest import RATIO_CEILING

    pis = np.linspace(0.0, 1.0, 30)
    rows = [
        {
            "region_code": f"R{index:02d}",
            "year": 2020,
            "therapy": "AL",
            "patients": 2000,
            # A slope far steeper than the ceiling permits: the likelihood is still rising
            # where the bound stops it.
            "failures": int(2000 * min(0.001 * (1.0 + 400.0 * pi), 0.9)),
            "failure_rate": min(0.001 * (1.0 + 400.0 * pi), 0.9),
            "pi_a": pi,
        }
        for index, pi in enumerate(pis)
    ]
    fit = fit_failure_model(pd.DataFrame(rows), ("a",))
    assert math.isclose(fit.ratios["a"], RATIO_CEILING, rel_tol=1e-6)
    assert "a" in fit.at_bound
    assert "AT BOUND" in fit.describe()


def test_the_difference_from_the_baseline_carries_an_interval() -> None:
    """A difference in the fifth decimal place with no interval is not a result.

    The interval resamples countries, so it cannot be narrowed by the same within-country
    correlation the region split exists to keep out.
    """
    from dse.evaluation.backtest import ArmTable

    table = ArmTable(frame=_separated_arms(), components=("a",), dropped={})
    result = run_backtest(table, folds=5, resamples=400)
    difference = result.difference
    assert difference.resamples == 400
    assert difference.low <= difference.difference <= difference.high
    assert 0.0 <= difference.model_better <= 1.0
    assert math.isclose(
        difference.difference,
        result.model_log_score - result.baseline_log_score,
        rel_tol=1e-9,
        abs_tol=1e-12,
    )
    assert difference.decided, "an informative marker on separated countries should decide"
    assert difference.decided == (difference.low > 0.0 or difference.high < 0.0)
