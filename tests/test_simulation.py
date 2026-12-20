"""Independent numerical checks of synthetic populations and paired contrasts."""

import numpy as np
import pytest

from oncopredict.simulation import (
    SCENARIOS,
    calibrate,
    clocks,
    report,
    run,
    sample,
    strict_c,
    summaries,
    trial,
)
from oncopredict.survival import concordance


@pytest.mark.parametrize("n", [18, 64, 65, 131, 2031])
def test_blocked_c_agrees_with_strict_pairs(n):
    rng = np.random.default_rng(n)
    times = rng.exponential(size=n)
    event = rng.random(n) < 0.4
    scores = np.vstack([rng.normal(size=(2, n)), -times, times, np.zeros(n)])
    expected = [concordance(times, event, s) for s in scores]
    np.testing.assert_allclose(strict_c(times, event, scores), expected, rtol=0, atol=1e-15)


def test_strict_c_ties_and_no_pairs():
    times = np.arange(10, dtype=float)
    event = np.ones(10, dtype=bool)
    scores = np.vstack((times, np.floor(times / 2), -times))
    for observed in (times, np.floor(times / 2)):
        np.testing.assert_allclose(
            strict_c(observed, event, scores), [concordance(observed, event, s) for s in scores]
        )
    assert np.isnan(strict_c(times, ~event, scores)).all()


@pytest.mark.parametrize("scenario", SCENARIOS, ids=lambda s: s.name)
def test_calibration_on_independent_population(scenario):
    x, t, d = sample(np.random.default_rng(106), 50_000, scenario, calibrate(scenario))
    assert x.shape == (50_000, 2)
    assert np.all(t > 0)
    assert abs(1 - d.mean() - scenario.censor) < 0.013


def test_crossing_hazard_preserves_early_events():
    scenarios = {s.name: s for s in SCENARIOS}
    x, t, _ = clocks(np.random.default_rng(124), 500, scenarios["linear"])
    _, crossing, _ = clocks(np.random.default_rng(124), 500, scenarios["crossing"])
    np.testing.assert_array_equal(t[t <= 0.5], crossing[t <= 0.5])
    late = t > 0.5
    risk = 0.9 * x[late, 0] - 0.4 * x[late, 1]
    np.testing.assert_allclose(crossing[late] - 0.5, (t[late] - 0.5) * np.exp(2 * risk))


def test_enrichment_and_paired_population_grid():
    scenario = next(s for s in SCENARIOS if s.name == "enrichment")
    rate = calibrate(scenario)
    _, _, d = sample(np.random.default_rng(1), 60_000, scenario, rate, True)
    expected = 0.3 / (0.3 + 0.7 * 51 / 106)
    assert abs(d.mean() - expected) < 0.012
    rows = list(trial(scenario, rate, 60, 5, test_size=500))
    assert [(r["train"], r["test"]) for r in rows] == [
        ("source", "source"),
        ("source", "selected"),
        ("selected", "source"),
        ("selected", "selected"),
    ]
    assert rows[0]["test_censor"] == rows[2]["test_censor"]
    assert rows[0]["train_censor"] == rows[1]["train_censor"]
    assert rows == list(trial(scenario, rate, 60, 5, test_size=500))


def test_extra_policy_keeps_primary_comparison_identical():
    scenario = SCENARIOS[1]
    rate = calibrate(scenario)
    (base,) = trial(scenario, rate, 60, 7, test_size=150)
    (added,) = trial(scenario, rate, 60, 7, test_size=150, order=True)
    assert all(added[key] == value for key, value in base.items())
    assert added["order_increment"] == added["order"] - added["coverage"]
    assert 0 <= added["fallback_reviews"] <= 36
    assert 0 <= added["different_reviews"] <= 12
    assert added["difference"] == base["coverage"] - base["random"]
    for arm in ["coverage", "random", "order"]:
        np.testing.assert_allclose(
            added[arm],
            0.25 * added[f"{arm}_40"] + 0.5 * added[f"{arm}_60"] + 0.25 * added[f"{arm}_80"],
        )


def test_mcse_uses_paired_differences():
    rows = [
        {"scenario": "linear", "n": 60, "train": "source", "test": "source", "difference": d}
        for d in [0.01, 0.03]
    ]
    ((_, _, mean, se),) = summaries(rows)
    assert mean == pytest.approx(0.02)
    assert se == pytest.approx(0.01)


def test_small_run_preserves_population_counts_and_separates_outputs():
    rows = run(reps=2, order_reps=0, test_size=100)
    assert len(rows) == 52
    assert all([row["rep"] for row in group] == [0, 1] for _, group, _, _ in summaries(rows))
    text = report(rows, test_size=100, smoke=True)
    assert "simulation_smoke.csv" in text
    assert "26 train/test settings" in text
    assert "selected → source" in text
    assert "Exploratory order-disagreement rule" not in text
