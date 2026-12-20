"""Independent checks for the matched synthetic pools and Step 15 decision rules."""

import math
import statistics
from itertools import product

import numpy as np
import pytest
from scipy.stats import t as student

from oncopredict.ablation import observations
from oncopredict.adaptivity_data import Pool, make_pool
from oncopredict.blend import pool_for
from oncopredict.blend_stats import area, interval
from oncopredict.synthetic import SPLITS

SEED = 618
THRESHOLDS = {
    "pooled": 0.005,
    "static": 0.005,
    "random": 0.005,
    "full": -0.010,
    "subgroup": -0.010,
    "individual": 0,
    "selective": 0,
    "joint": 0,
    "area": 0,
}


@pytest.mark.parametrize("split", ["target_train", "target_test"])
def test_all_conditions_reuse_profiles_and_truth_with_the_specified_censor_clock(split):
    x, earlier = observations(split, SEED)
    index = list(SPLITS).index(split)
    n = SPLITS[split]
    latent = np.random.default_rng([SEED, index, 0]).normal(size=(n, 8))[:, 0]
    fresh = np.random.default_rng([SEED, index, 20]).normal(size=n)
    base_clock = np.random.default_rng([SEED, index, 5]).exponential(scale=0.45, size=n)
    clocks = {
        "base": base_clock,
        "independent": base_clock / (1 + np.exp(1.6 * fresh)),
        "selective": base_clock / (1 + np.exp(1.6 * latent)),
    }
    for noise, rare in product((0, 1), repeat=2):
        base = make_pool(split, SEED, f"{noise}0{rare}")
        for condition, clock in clocks.items():
            p = pool_for(split, SEED, condition, noise, rare)
            assert isinstance(p, Pool)
            np.testing.assert_array_equal(p.x, base.x)
            np.testing.assert_array_equal(p.truth, base.truth)
            np.testing.assert_array_equal(p.rare, base.rare)
            np.testing.assert_array_equal(p.censor, clock)
            np.testing.assert_array_equal(p.time, np.minimum(base.truth, clock))
            np.testing.assert_array_equal(p.event, base.truth <= clock)
            assert p.event.dtype == p.rare.dtype == np.bool_
            assert np.all(p.time <= base.time) and not np.any(p.event & ~base.event)
            if condition != "independent":
                selective = int(condition == "selective")
                prior = make_pool(split, SEED, f"{noise}{selective}{rare}")
                for field in ("x", "truth", "rare", "time", "event", "censor"):
                    np.testing.assert_array_equal(getattr(p, field), getattr(prior, field))
            if noise == rare == 0:
                np.testing.assert_array_equal(p.x, x)
                np.testing.assert_array_equal(p.time, earlier[condition][0])
                np.testing.assert_array_equal(p.event, earlier[condition][1])


@pytest.mark.parametrize(
    "split,condition,noise,rare",
    [
        ("source_train", "base", 0, 0),
        ("target_test", "unknown", 0, 0),
        ("target_train", "selective", 2, 0),
        ("target_test", "independent", 0, -1),
    ],
)
def test_invalid_design_cells(split, condition, noise, rare):
    with pytest.raises(ValueError):
        pool_for(split, SEED, condition, noise, rare)


def test_area_matches_exact_midpoint_integral_for_every_review():
    # Unit-width midpoints integrate this piecewise linear curve exactly.
    counts = [13, 25, 38, 50, 62]
    midpoints = np.arange(13.5, 62)
    delta = np.random.default_rng(SEED).uniform(-0.1, 0.1, size=(4, 5, 3))
    expected = np.empty((4, 5))
    for idx in np.ndindex(expected.shape):
        expected[idx] = np.interp(midpoints, counts, [0, *delta[idx], 0]).mean()
    np.testing.assert_allclose(area(delta), expected, atol=1e-14, rtol=0)
    np.testing.assert_allclose(area(np.eye(3)), np.array([25, 25, 24]) / 98)
    assert area(delta[0, 0]) == pytest.approx(expected[0, 0])


@pytest.mark.parametrize("bad", [np.ones(2), np.ones((3, 4)), [1, np.nan, 0], [0, 0, np.inf]])
def test_area_rejects_invalid_curves(bad):
    with pytest.raises(ValueError):
        area(np.asarray(bad))


@pytest.mark.parametrize("name,threshold", THRESHOLDS.items())
@pytest.mark.parametrize(
    "offset,verdict", [(-0.003, "below"), (0.0009, "unclear"), (0.003, "above")]
)
def test_adjusted_limits_and_decisions(name, threshold, offset, verdict):
    # The middle offset excludes the threshold at nominal 95%, but includes it
    # in the simultaneous family. This also checks the interval used to decide.
    values = threshold + offset + np.tile([-0.01, 0.01], 400)
    row = interval(name, values)
    mean = statistics.fmean(values)
    sd = statistics.stdev(values.tolist())
    se = sd / math.sqrt(800)
    assert row["contrast"] == name
    assert row["threshold"] == threshold
    assert row["verdict"] == verdict
    assert row["mean"] == pytest.approx(mean)
    assert row["sd"] == pytest.approx(sd)
    assert row["se"] == pytest.approx(se)
    for distance in (mean - row["low"], row["high"] - mean):
        assert student.sf(distance / se, df=799) == pytest.approx(0.05 / 18, rel=1e-8)


def test_interaction_preserves_pairing_and_draw_count():
    rng = np.random.default_rng(SEED)
    shared, policy, condition = rng.uniform(-0.1, 0.1, size=(3, 800))
    effect = rng.normal(0.001, 0.01, 800)
    cells = np.stack(
        [shared + policy + condition + effect, shared + condition, shared + policy, shared],
        axis=1,
    )
    paired = (cells[:, 0] - cells[:, 1]) - (cells[:, 2] - cells[:, 3])
    row = interval("joint", paired)
    assert row["mean"] == pytest.approx(effect.mean())
    assert row["se"] == pytest.approx(effect.std(ddof=1) / math.sqrt(800))
    # Neither the four cells nor a stack of repeated budgets are independent draws.
    for wrong in (cells, cells.ravel(), np.repeat(paired, 3)):
        with pytest.raises(ValueError):
            interval("joint", wrong)


def test_interval_requires_one_finite_difference_per_draw_and_known_contrast():
    values = np.linspace(-0.05, 0.05, 800)
    with pytest.raises(ValueError):
        interval("unknown", values)
    for bad in (values[:-1], values[:, None], np.r_[values[1:], np.inf], np.r_[np.nan, values[1:]]):
        with pytest.raises(ValueError):
            interval("area", bad)
