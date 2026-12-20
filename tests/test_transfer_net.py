"""Direct risk-set and finite-difference checks for the synthetic survival network."""

import math

import numpy as np
import pytest

from oncopredict.transfer_net import cox_loss, initialize, objective, predict


def direct_cox(score, time, event):
    """Enumerate each event's risk set separately in the original row order."""
    loss = 0.0
    grad = np.zeros(len(score))
    for i in np.flatnonzero(event):
        risk = np.flatnonzero(time >= time[i])
        high = max(score[risk])
        weights = [math.exp(score[k] - high) for k in risk]
        total = math.fsum(weights)
        loss += (high - score[i]) + math.log(total)
        grad[i] -= 1
        for k, weight in zip(risk, weights, strict=True):
            grad[k] += weight / total
    return loss / sum(event), grad / sum(event)


@pytest.fixture
def rows():
    score = np.array([0.5, -1.5, 0.9, 0.5, 1.0, 0.4, -0.6])
    time = np.array([4.6, 2.1, 6.0, 0.7, 3.2, 1.8, 5.9])
    event = np.array([True, False, True, False, True, True, False])
    return score, time, event


@pytest.mark.parametrize("offset", [-1000.0, 0.0, 1000.0])
def test_cox_risk_sets_are_shift_and_order_invariant(rows, offset):
    s, t, e = rows
    truth, derivative = direct_cox(s, t, e)
    for order in (np.arange(len(t)), np.argsort(t), np.argsort(t)[::-1]):
        value, grad = cox_loss(s[order] + offset, t[order], e[order])
        assert value == pytest.approx(truth, abs=1e-12)
        np.testing.assert_allclose(grad, derivative[order], atol=1e-12, rtol=0)
        assert abs(grad.sum()) < 1e-12


def test_cox_score_gradient_and_censoring(rows):
    s, t, e = rows
    _, grad = cox_loss(s, t, e)
    # A censoring before the earliest event contributes to no risk set.
    assert grad[t.argmin()] == pytest.approx(0, abs=1e-14)
    assert (grad[(~e) & (t > t[e].min())] > 0).all()
    for i, direction in enumerate(np.eye(len(s))):
        step = 1e-5
        plus = direct_cox(s + direction * step, t, e)[0]
        minus = direct_cox(s - direction * step, t, e)[0]
        assert grad[i] == pytest.approx((plus - minus) / (2 * step), abs=1e-9)


@pytest.mark.parametrize(
    "index, replacement",
    [
        (0, [1.0, np.inf, 0.0]),
        (0, [0.1, 0.2]),
        (0, [[0.1], [0.2], [0.3]]),
        (1, [1, 1, 2]),
        (1, [3, np.nan, 2]),
        (1, [0, 1, 2]),
        (1, [-1, 1, 2]),
        (1, [3, 1]),
        (2, [0, 0, 0]),
        (2, [1, 2, 1]),
        (2, [1, 0.5, 1]),
        (2, [1, np.nan, 1]),
        (2, [1, 0]),
    ],
)
def test_invalid_cox_data_are_rejected(index, replacement):
    args = [np.array([0.1, 0.2, 0.3]), np.array([3.0, 1.0, 2.0]), np.array([True, False, True])]
    args[index] = np.asarray(replacement)
    with pytest.raises(ValueError):
        cox_loss(*args)


def test_seeded_two_hidden_layer_network_is_nonlinear():
    params = initialize(20771)
    assert tuple(p.shape for p in params) == ((64, 32), (32,), (32, 8), (8,), (8,))
    for p, q in zip(params, initialize(20771), strict=True):
        np.testing.assert_array_equal(p, q)
    assert not np.array_equal(params[0], initialize(20772)[0])
    rng = np.random.default_rng(415)
    x, y = rng.normal(size=(2, 11, 64))
    scores = predict(params, x)
    assert scores.shape == (len(x),)
    half = predict(params, (x + y) / 2)
    assert not np.allclose(half, (scores + predict(params, y)) / 2)
    np.testing.assert_allclose(predict(params, x[::-1]), scores[::-1], atol=1e-12)


@pytest.mark.parametrize("l2", [0.0, 0.047])
def test_backpropagation_by_layer_against_independent_loss(rows, l2):
    _, t, e = rows
    rng = np.random.default_rng(1582)
    x = rng.normal(size=(len(t), 64))
    # Nonzero biases catch unintended bias regularization.
    params = tuple(p + rng.normal(scale=0.04, size=p.shape) for p in initialize(32))

    def reference(weights):
        penalty = sum(np.sum(weights[i] ** 2) for i in (0, 2, 4))
        return direct_cox(predict(weights, x), t, e)[0] + 0.5 * l2 * penalty

    loss, gradients = objective(params, x, t, e, l2)
    assert loss == pytest.approx(reference(params), abs=1e-11)
    for i, (w, grad) in enumerate(zip(params, gradients, strict=True)):
        assert grad.shape == w.shape
        for _ in range(3):
            d = rng.normal(size=w.shape)
            d /= np.linalg.norm(d)
            step = 1e-5
            plus = reference((*params[:i], w + step * d, *params[i + 1 :]))
            minus = reference((*params[:i], w - step * d, *params[i + 1 :]))
            actual = np.vdot(grad, d)
            assert actual == pytest.approx((plus - minus) / (2 * step), abs=2e-8, rel=1e-6)
