"""Independent checks of masked reconstruction and its parameter gradients."""

import numpy as np
import pytest

from oncopredict.pretraining_net import encode, initialize_auto, objective, reconstruct


@pytest.fixture
def example():
    rng = np.random.default_rng(7014)
    # Perturb biases as well so accidental bias regularization is visible.
    params = tuple(p + rng.normal(0, 0.08, p.shape) for p in initialize_auto(120))
    x = rng.normal(size=(11, 64))
    mask = rng.random(x.shape) < 0.3
    return params, x, mask


def reference(params, x):
    h = x
    for w, b in (params[:2], params[2:4]):
        z = h @ w + b
        h = z * (1 + np.tanh(z / 2)) / 2
    return h, h @ params[4] + params[5]


def test_forward_and_hidden_values(example):
    params, x, mask = example
    assert tuple(p.shape for p in params) == ((64, 32), (32,), (32, 8), (8,), (8, 64), (64,))
    latent, _ = reference(params, x)
    np.testing.assert_allclose(encode(params, x), latent, atol=1e-12, rtol=0)
    _, expected = reference(params, np.where(mask, 0, x))
    changed = x.copy()
    changed[mask] += 100
    for values in (x, changed):
        np.testing.assert_allclose(reconstruct(params, values, mask), expected, atol=1e-12, rtol=0)


@pytest.mark.parametrize("l2", [0.0, 0.037])
def test_masked_loss_and_gradient_for_each_parameter(example, l2):
    params, x, mask = example

    def loss(weights):
        _, y = reference(weights, np.where(mask, 0, x))
        penalty = sum(np.square(w).sum() for w in weights[::2])
        return np.mean((y[mask] - x[mask]) ** 2) + l2 * penalty / 2

    value, grads = objective(params, x, mask, l2)
    assert value == pytest.approx(loss(params), abs=1e-12)
    rng = np.random.default_rng(187)
    for i, (p, grad) in enumerate(zip(params, grads, strict=True)):
        assert grad.shape == p.shape
        for _ in range(3):
            d = rng.normal(size=p.shape)
            d /= np.linalg.norm(d)
            step = 1e-5
            plus = loss((*params[:i], p + step * d, *params[i + 1 :]))
            minus = loss((*params[:i], p - step * d, *params[i + 1 :]))
            assert np.vdot(grad, d) == pytest.approx((plus - minus) / (2 * step), abs=1e-8)


def test_invalid_mask_or_data(example):
    params, x, mask = example
    for bad in (mask[:, :-1], mask.astype(float), np.zeros_like(mask)):
        with pytest.raises(ValueError):
            objective(params, x, bad, 0.0)
    for value in (np.nan, np.inf):
        with pytest.raises(ValueError):
            objective(params, np.where(mask, value, x), mask, 0.0)
