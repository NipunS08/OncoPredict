"""Independent synthetic checks for matched perturbations and subgroup concordance."""

from itertools import combinations, product

import numpy as np
import pytest

from oncopredict.adaptivity_data import make_pool, subgroup_scores
from oncopredict.synthetic import generate

SEED = 12345


@pytest.mark.parametrize("split,index", [("target_train", 2), ("target_test", 3)])
def test_baseline_and_all_matched_factor_combinations(split, index):
    raw, labels = generate(split, SEED)
    baseline = make_pool(split, SEED, "000")
    np.testing.assert_array_equal(baseline.x, raw.round(7))
    np.testing.assert_array_equal(baseline.time, labels["nonlinear"][0])
    np.testing.assert_array_equal(baseline.event, labels["nonlinear"][1])
    assert not baseline.rare.any()

    n = len(raw)
    first = np.random.default_rng([SEED, index, 0]).standard_normal((n, 8))[:, 0]
    noise = np.random.default_rng([SEED, index, 10]).standard_normal(raw.shape) * 1.5
    rare = np.random.default_rng([SEED, index, 12]).uniform(size=n) < 0.05
    if split == "target_test":
        assert 0.03 < rare.mean() < 0.07
    for noisy, selective, shifted in product((0, 1), repeat=3):
        p = make_pool(split, SEED, f"{noisy}{selective}{shifted}")
        affected = rare & bool(shifted)
        np.testing.assert_array_equal(p.rare, affected)
        # Use the unrounded original features. Noise follows the shift.
        expected = raw.copy()
        expected[affected, 56:] += 1.75
        if noisy:
            expected = (expected + noise) / np.sqrt(3.25)
        np.testing.assert_array_equal(p.x, expected.round(7))
        np.testing.assert_allclose(
            p.truth, baseline.truth * np.where(affected, np.exp(-1.5), 1), rtol=1e-13, atol=0
        )
        scale = 1 / (1 + np.exp(1.6 * first)) if selective else 1
        np.testing.assert_allclose(p.censor, baseline.censor * scale, rtol=1e-13, atol=0)
        assert (p.censor <= baseline.censor).all()
        assert p.event.dtype == p.rare.dtype == np.bool_
        np.testing.assert_array_equal(p.time, np.minimum(p.truth, p.censor))
        np.testing.assert_array_equal(p.event, p.truth <= p.censor)


@pytest.mark.parametrize("split,scenario", [("source_train", "000"), ("target_train", "012")])
def test_invalid_settings(split, scenario):
    with pytest.raises(ValueError):
        make_pool(split, SEED, scenario)


def enumerate_pairs(truth, rare, scores):
    """Count cross-group pairs directly, independently of the within-group totals."""
    credit = np.zeros((3, len(scores)))
    counts = np.zeros(3, dtype=int)
    for i, j in combinations(np.argsort(truth), 2):
        group = 2 if rare[i] != rare[j] else (0 if rare[i] else 1)
        counts[group] += 1
        credit[group] += (scores[:, i] > scores[:, j]) + 0.5 * (scores[:, i] == scores[:, j])
    return credit / counts[:, None], credit.sum(axis=0) / counts.sum()


@pytest.mark.parametrize("n,k", [(7, 2), (7, 5), (137, 19)])
def test_subgroup_concordance_matches_direct_pair_counts(n, k):
    rng = np.random.default_rng(SEED)
    truth = rng.permutation(n).astype(float) + 1
    mask = rng.permutation(n) < k
    scores = np.stack(
        [-truth, truth, np.ones(n), rng.integers(-2, 3, n), rng.normal(size=n), mask.astype(float)]
    )
    expected, overall = enumerate_pairs(truth, mask, scores)
    for cached in (None, overall):
        got = subgroup_scores(truth, mask, scores, overall=cached)
        np.testing.assert_allclose(got, expected, atol=1e-14, rtol=0)
        for group in got:
            np.testing.assert_array_equal(group[:3], [1, 0, 0.5])


@pytest.mark.parametrize("rare_count", [0, 1, 5, 6])
def test_subgroup_requires_pairs_in_both_groups(rare_count):
    with pytest.raises(ValueError):
        subgroup_scores(np.arange(1, 7), np.arange(6) < rare_count, np.ones((2, 6)))


@pytest.mark.parametrize("cached", [None, np.array([0.5, 0.5])])
def test_tied_truth_times_are_invalid_even_across_groups(cached):
    times = np.array([1.0, 2.0, 2.0, 4.0])
    with pytest.raises(ValueError):
        subgroup_scores(
            times, np.array([True, True, False, False]), np.ones((2, 4)), overall=cached
        )
