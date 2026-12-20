"""Check the fast joint Adam update against independent, unpadded scalar fits."""

import numpy as np
import pytest

from oncopredict import ranking_rank as net


def scalar_gradient(theta, x, t, d, rank):
    if rank:
        return net.net_loss(theta, x, net.pairs(t, d), 0.02)[1]
    w, b, v = theta[:64].reshape(8, 8), theta[64:72], theta[72:]
    h = np.tanh(x @ w + b)
    risk = (t[None, :] >= t[d, None]) * np.exp(h @ v)
    ds = (risk / risk.sum(axis=1, keepdims=True)).mean(axis=0) - d / d.sum()
    dz = ds[:, None] * v * (1 - h**2)
    return np.r_[(x.T @ dz + 0.02 * w).ravel(), dz.sum(axis=0), h.T @ ds + 0.02 * v]


def example(n):
    rng = np.random.default_rng(n)
    return rng.normal(size=(n, 8)), rng.permutation(n) + 0.5, np.arange(n) % 3 != 0


@pytest.mark.parametrize("rank", [False, True])
def test_joint_matches_single_adam_for_every_weight(rank):
    a, b = example(7), example(49)
    theta = net.init(156)
    plan = {"steps": 48, "lr": 0.02, "penalty": 0.02}
    together = net.train_networks([a, b], theta, **plan)
    separate = net.train_networks([a], theta, **plan)
    swapped = net.train_networks([b, a], theta, **plan)
    np.testing.assert_allclose(together[:, 0], separate[:, 0], atol=2e-12, rtol=0)
    np.testing.assert_allclose(together, swapped[:, ::-1], atol=2e-12, rtol=0)
    m = v = 0
    for step in range(1, 49):
        g = scalar_gradient(theta, *a, rank)
        m, v = 0.9 * m + 0.1 * g, 0.999 * v + 0.001 * g**2
        theta = theta - 0.02 * m / (1 - 0.9**step) / (np.sqrt(v / (1 - 0.999**step)) + 1e-8)
    np.testing.assert_allclose(together[int(rank), 0], theta, atol=2e-12, rtol=0)
    actual = net.predict(together, a[0])
    assert actual.shape == (2, 2, 7)
    np.testing.assert_allclose(actual[int(rank), 0], net.predict(theta, a[0]), atol=2e-12, rtol=0)


def test_tied_times_block_cox_and_empty_network_batch_has_no_fits():
    x, t, d = example(9)
    t[1] = t[0]
    plan = {"steps": 48, "lr": 0.02, "penalty": 0.02}
    with pytest.raises(ValueError, match="distinct times"):
        net.train_networks([(x, t, d)], net.init(1), **plan)
    assert net.train_networks([], net.init(1), **plan).shape == (2, 0, 80)
