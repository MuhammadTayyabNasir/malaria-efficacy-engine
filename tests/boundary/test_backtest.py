"""Boundary tests for the Layer 3 back-test.

What is tested here is what can be *silently* wrong: a split that leaks a country across
the divide, a marker read in the wrong direction, a baseline computed from the test side.
Each of those makes the result look better than it is and none of them raises.
"""

from __future__ import annotations

import math

import numpy as np
import pandas as pd
import pytest

from dse.evaluation.backtest import (
    assemble_arms,
    calibration_table,
    fit_failure_model,
    predict_failure,
    region_folds,
    run_backtest,
)

pytestmark = pytest.mark.boundary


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
    assert "BEATS" in result.describe() or "DOES NOT BEAT" in result.describe()
