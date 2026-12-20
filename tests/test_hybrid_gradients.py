"""Independent score and derivative checks on tiny fictional risk sets."""

import numpy as np
import pytest

from oncopredict import hybrid_net as net
from oncopredict import ranking_rank as previous

SHAPES = [(4, 1, 40), (4, 2, 60), (8, 1, 80), (8, 2, 152)]


def reference(theta, x, width, depth, mask=None):
    """Evaluate a single model and sum squared weights while skipping both biases."""
    h = x
    start = 0
    squared = 0.0
    for _ in range(depth):
        end = start + h.shape[1] * width
        w = theta[start:end].reshape(h.shape[1], width)
        b = theta[end : end + width]
        squared += np.sum(w**2)
        h = np.tanh(h @ w + b)
        start = end + width
    if mask is not None:
        h = h * mask
    v = theta[start:]
    return h @ v, squared + v @ v


def test_first_member_reproduces_ranking_initialization():
    np.testing.assert_array_equal(net.initial(71, 8, 1), previous.init(71))


@pytest.mark.parametrize("width,depth,size", SHAPES)
def test_score_shape_and_fixed_offset(width, depth, size):
    rng = np.random.default_rng(63)
    x = rng.normal(size=(6, 8))
    offset = rng.normal(size=6)
    theta = net.initial(15, width, depth, member=1)
    assert theta.shape == (size,)
    # Perturb every parameter to exercise hidden biases even when initialized to zero.
    theta = theta + rng.normal(scale=0.1, size=size)
    expected, _ = reference(theta, x, width, depth)
    raw = net.predict(theta, x)
    assert raw.shape == (6,)
    np.testing.assert_allclose(raw, expected, rtol=0, atol=1e-13)
    np.testing.assert_allclose(net.predict(theta, x, 0.0), expected, rtol=0, atol=1e-13)
    np.testing.assert_allclose(net.predict(theta, x, offset), expected + offset, rtol=0, atol=1e-13)


def scalar_loss(v, x, event, width, depth, offset, scale, penalty):
    scores, squared = reference(v, x, width, depth, scale)
    scores = scores + offset
    terms = [np.logaddexp(0, scores[:i] - scores[i]).mean() for i in range(1, len(x)) if event[i]]
    return np.mean(terms) + 0.5 * penalty * squared


def central_gradient(theta, *args):
    step = 1e-5
    return np.array(
        [
            (scalar_loss(theta + d, *args) - scalar_loss(theta - d, *args)) / (2 * step)
            for d in step * np.eye(len(theta))
        ]
    )


@pytest.mark.parametrize("width,depth,size", SHAPES)
@pytest.mark.parametrize("dropout", [False, True])
def test_padded_gradients_against_scalar_losses(width, depth, size, dropout):
    rng = np.random.default_rng(74)
    # Descending follow-up makes the later controls for event i exactly rows 0 to i-1.
    # The event in row zero of the short example has no control of its own.
    records = [
        (rng.normal(size=(5, 8)), np.arange(5, 0, -1), np.array([1, 0, 1, 1, 0], bool)),
        (rng.normal(size=(8, 8)), np.arange(8, 0, -1), np.array([0, 1, 0, 1, 0, 1, 1, 1], bool)),
    ]
    batch = previous._batch(records)
    theta = rng.normal(scale=0.24, size=(2, size))
    offset = rng.normal(size=(2, 8))
    offset[0, 5:] = 0
    penalty = 0.13
    mask = (rng.random((2, 8, width)) < 0.8) / 0.8 if dropout else None
    actual = net.gradient(theta, batch, penalty, offset, mask=mask)
    assert actual.shape == theta.shape
    for k, (x, _, event) in enumerate(records):
        scale = None if mask is None else mask[k, : len(x)]
        expected = central_gradient(
            theta[k], x, event, width, depth, offset[k, : len(x)], scale, penalty
        )
        np.testing.assert_allclose(actual[k], expected, atol=2e-9, rtol=0)
