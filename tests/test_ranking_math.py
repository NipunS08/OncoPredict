"""Independent scalar checks of Step 18 on small fictional risk sets."""

from math import log

import numpy as np
import pytest

from oncopredict.ranking_rank import fit_linear, net_loss, pair_loss, pairs

# The last record is censored before every event. Record 4 is an observed
# event, but no one is still under observation strictly after it.
TIME = np.array([1.0, 2.0, 2.0, 3.0, 4.0, 4.0, 0.5])
EVENT = np.array([True, True, False, True, True, False, False])
LATER = {0: [1, 2, 3, 4, 5], 1: [3, 4, 5], 3: [4, 5]}


def exact_loss(scores, balanced):
    """Use the three manually enumerated risk sets, independently of pairs()."""
    terms = [[np.logaddexp(0, scores[j] - scores[i]) for j in js] for i, js in LATER.items()]
    if balanced:
        return np.mean([np.mean(group) for group in terms])
    return np.mean([v for group in terms for v in group])


def central_gradient(fun, x):
    h = 1e-5
    return np.array([(fun(x + step) - fun(x - step)) / (2 * h) for step in np.eye(x.size) * h])


@pytest.mark.parametrize("balanced", [True, False])
def test_only_strict_comparisons_and_correct_weight_per_anchor(balanced):
    i, j, w = pairs(TIME, EVENT, balanced=balanced)
    assert i.shape == j.shape == w.shape == (10,)
    assert i.dtype.kind in "iu" and j.dtype.kind in "iu"
    assert np.all(w > 0) and sum(w) == pytest.approx(1)
    actual = dict(zip(zip(i, j, strict=True), w, strict=True))
    expected = {
        (k, m): (1 / (3 * len(js)) if balanced else 0.1) for k, js in LATER.items() for m in js
    }
    assert actual == pytest.approx(expected)


def test_tied_events_do_not_acquire_a_fictitious_order():
    i, j, w = pairs(np.array([1.0, 1.0, 1.0, 2.0]), np.array([True, True, False, False]))
    assert sorted(zip(i, j, strict=True)) == [(0, 3), (1, 3)]
    np.testing.assert_allclose(w, [0.5, 0.5])


@pytest.mark.parametrize(
    "balanced,expected",
    [
        (True, np.array([-30, -24, 6, -14, 31, 31, 0]) / 180),
        (False, np.array([-5, -2, 1, 0, 3, 3, 0]) / 20),
    ],
)
def test_tied_scores_have_log_two_loss_and_hand_counted_gradient(balanced, expected):
    loss, grad = pair_loss(np.zeros(7), pairs(TIME, EVENT, balanced=balanced))
    assert loss == pytest.approx(log(2))
    np.testing.assert_allclose(grad, expected, atol=1e-14, rtol=0)


def test_higher_risk_for_an_earlier_event_is_rewarded_even_at_extreme_margins():
    design = pairs(np.array([1.0, 3.0]), np.array([True, False]))
    good = np.array([1000.0, -1000.0])
    with np.errstate(over="raise", invalid="raise"):
        low, g = pair_loss(good, design)
        high, h = pair_loss(-good, design)
    assert low == pytest.approx(0) and high == pytest.approx(2000)
    np.testing.assert_allclose(g, [0, 0], atol=1e-14)
    np.testing.assert_allclose(h, [-1, 1], atol=1e-14)


@pytest.mark.parametrize("balanced", [True, False])
def test_gradient_translation_and_permutation(balanced):
    scores = np.array([0.8, -0.1, 2.1, 0.8, -2.2, 0.3, 7.0])
    loss, grad = pair_loss(scores, pairs(TIME, EVENT, balanced=balanced))
    assert loss == pytest.approx(exact_loss(scores, balanced))
    numeric = central_gradient(lambda s: exact_loss(s, balanced), scores)
    np.testing.assert_allclose(grad, numeric, atol=2e-9, rtol=0)
    assert abs(grad.sum()) < 1e-14 and grad[-1] == 0
    idx = np.array([4, 2, 0, 6, 1, 3, 5])
    sample = pairs(TIME[idx] ** 2, EVENT[idx], balanced=balanced)
    shifted, deriv = pair_loss(scores[idx] + 50, sample)
    assert shifted == pytest.approx(loss)
    np.testing.assert_allclose(deriv, grad[idx], atol=1e-13, rtol=0)


@pytest.mark.parametrize("event", [np.zeros(7, bool), np.ones(7, bool)])
def test_empty_comparisons_cannot_produce_a_measured_loss(event):
    time = np.ones(7)
    pair = pairs(time, event)
    assert all(v.shape == (0,) for v in pair)
    with pytest.raises(ValueError):
        pair_loss(np.zeros(7), pair)
    np.testing.assert_array_equal(fit_linear(np.eye(7), time, event), np.zeros(7))


@pytest.mark.parametrize("events", [0, 1, 2])
def test_insufficient_observed_events_yield_a_constant_score(events):
    time = np.arange(1.0, 9.0)
    x = np.column_stack((time, time**2))
    beta = fit_linear(x, time, time <= events)
    np.testing.assert_array_equal(beta, np.zeros(2))


def test_linear_solution_at_the_three_event_boundary():
    # Every usable pair has feature difference 1. At beta=log(2) the
    # derivative of the logistic term is -1/3 and ridge contributes +1/3.
    time = np.array([1.0, 1.0, 1.0, 2.0])
    event = np.array([True, True, True, False])
    x = event.astype(float)[:, None]
    beta = fit_linear(x, time, event, penalty=1 / (3 * log(2)))
    np.testing.assert_allclose(beta, [log(2)], atol=2e-6)
    assert 0 < fit_linear(x, time, event, penalty=5.0)[0] < beta[0]


@pytest.mark.parametrize("balanced", [True, False])
def test_ridge_optimum_and_independence_from_noncomparable_record(balanced):
    x = np.random.default_rng(26).normal(size=(7, 5))
    beta = fit_linear(x, TIME, EVENT, balanced=balanced)
    assert beta.shape == (5,)

    def objective(b):
        return exact_loss(x @ b, balanced) + 0.5 * (b @ b)

    assert objective(beta) < objective(np.zeros_like(beta))
    np.testing.assert_allclose(central_gradient(objective, beta), 0, atol=1e-5)
    # The early censor contributes to no comparisons. Drop it completely,
    # permute the remaining rows and translate all features.
    idx = np.array([3, 4, 2, 0, 5, 1])
    other = fit_linear(x[idx] + 4, TIME[idx], EVENT[idx], balanced=balanced)
    np.testing.assert_allclose(other, beta, atol=1e-6)


@pytest.mark.parametrize("balanced", [True, False])
def test_all_neural_derivatives_against_independent_forward_pass(balanced):
    rng = np.random.default_rng(360)
    x = rng.normal(size=(7, 8))
    theta = rng.normal(scale=0.25, size=80)
    penalty = 0.17

    def objective(v):
        w, b, out = v[:64].reshape(8, 8), v[64:72], v[72:]
        scores = np.tanh(x @ w + b) @ out
        return exact_loss(scores, balanced) + penalty / 2 * (np.sum(w**2) + out @ out)

    design = pairs(TIME, EVENT, balanced=balanced)
    loss, grad = net_loss(theta, x, design, penalty)
    assert loss == pytest.approx(objective(theta), abs=1e-12)
    np.testing.assert_allclose(grad, central_gradient(objective, theta), atol=2e-9, rtol=0)
    _, second = net_loss(theta, x, design, penalty * 2)
    regularized = theta.copy()
    regularized[64:72] = 0
    np.testing.assert_allclose(second - grad, penalty * regularized, atol=1e-13, rtol=0)
