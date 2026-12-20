import numpy as np
import pytest
from statsmodels.duration.hazard_regression import PHReg

from oncopredict.acquisition import (
    Vault,
    choose,
    cover_sequence,
    disagreement,
    entropy,
    gains,
    kernel,
)
from oncopredict.cohort import aligned_index, horizon, score_ranks
from oncopredict.survival import concordance, fit, standardize


def test_calendar():
    time = np.array([2.0, 1.0, 4.0, 3.0, 3.0])
    events = np.array([True, False, True, True, False])
    assert horizon(time, events).tolist() == [1, -1, 0, 1, 0]
    assert concordance(time[:3], events[:3], np.array([1, 9, 0])) == 1
    assert concordance(time[:3], events[:3], np.array([0, 9, 1])) == 0
    assert concordance(time[:3], events[:3], np.zeros(3)) == 0.5
    assert np.isnan(concordance(time[3:], events[3:], np.zeros(2)))


def test_duplicate_and_join():
    assert aligned_index(["b", "a"], ["a", "b"]) == [1, 0]
    with pytest.raises(ValueError):
        aligned_index(["a", "b"], ["a", "a"])
    with pytest.raises(ValueError):
        aligned_index(["a", "b"], ["b", "c"])
    assert np.allclose(score_ranks(np.array([[0.0, 1.0, 1.0]])), [[-0.5, 0.25, 0.25]])


@pytest.mark.parametrize("weighted", [False, True])
def test_cox_vs_statsmodels(weighted):
    rng = np.random.default_rng(514)
    x = rng.normal(size=(35, 2))
    t = rng.integers(1, 8, 35).astype(float)
    d = rng.random(35) > 0.4
    w = rng.integers(1, 4, 35) if weighted else None
    beta = fit(x, t, d, 1.0, w).beta
    rows = np.arange(len(t)) if w is None else np.repeat(np.arange(len(t)), w)
    ref = PHReg(t[rows], x[rows], status=d[rows].astype(int), ties="efron")
    assert np.linalg.norm(ref.score(beta) / d[rows].sum() - beta) < 1e-7
    assert fit(x, t, d & False).reason == "under_three_events"


def test_no_test_scaling():
    train = np.array([[1.0, 3.0], [2.0, 3.0]])
    train1, _ = standardize(train, np.array([[2.0, 3.0]]))
    train2, _ = standardize(train, np.array([[999.0, -333.0]]))
    assert np.array_equal(train1, train2)


def test_oracle():
    vault = Vault(np.arange(8), np.zeros(8, bool))
    vault.query([1, 4])
    for invalid in [[1], [7, 7], [], [8], [-1]]:
        with pytest.raises(ValueError):
            vault.query(invalid)
    assert vault.paid == [1, 4]


def test_pair_utility():
    a = np.array([0.45, 0.05])[:, None, None]
    assert np.allclose(disagreement(a, a[::-1]), 0.5 * (1 - entropy(0.9)))
    assert np.allclose(disagreement(a, a), 0)
    assert np.allclose(disagreement(0 * a, 0 * a), 0)
    with pytest.raises(ValueError):
        disagreement(a * 10, a)


def test_coverage_and_hidden_record_invariance():
    rng = np.random.default_rng(723)
    x = rng.normal(size=(26, 2))
    k = kernel(x)
    perm = rng.permutation(len(x))
    mass = np.ones(len(k)) / len(k)
    order = cover_sequence(k, perm, 10, mass, len(x))
    assert np.array_equal(order[:10], perm[:10]) and len(set(order)) == len(x)
    assert np.all(gains(k, mass, k[:, 0], perm) >= gains(k, mass, k[:, :2].max(axis=1), perm))
    for p in ["coverage", "entropy", "order"]:
        choices = []
        for altered in [False, True]:
            time = np.arange(1.0, 27.0)
            d = np.ones(26, bool)
            if altered:
                time[perm[10:]] += 999.0
                d[perm[10:]] = False
            paid = perm[:10]
            t, e = Vault(time, d).query(paid)
            choices.append(choose(p, x, k, paid, perm[10:], t, e, 2, np.random.default_rng(7)))
        assert choices[0] == choices[1]
        if p == "coverage":
            assert choices[0][0] == list(order[10:12])
