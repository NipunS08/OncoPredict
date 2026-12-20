"""Direct survival ranking with strictly comparable pairs and matched neural controls."""

import numpy as np
from scipy.special import expit

from .pretraining import require
from .transfer_net import _order


def pairs(time, event, balanced=True):
    """Compare each observed event only to later records, including later censors."""
    t, d = np.asarray(time, float), np.asarray(event)
    require(
        t.ndim == 1
        and d.shape == t.shape
        and np.all(np.isfinite(t))
        and np.all(t > 0)
        and np.isin(d, [0, 1]).all(),
        "Invalid follow-up",
    )
    i, j = np.nonzero(d[:, None].astype(bool) & (t[:, None] < t[None, :]))
    if not len(i):
        return i, j, np.empty(0)
    count = np.bincount(i)
    w = 1.0 / (np.count_nonzero(count) * count[i]) if balanced else np.full(len(i), 1.0 / len(i))
    return i, j, w


def _gradient(score, i, j, w):
    diff = w * expit(score[j] - score[i])
    return np.bincount(j, diff, minlength=score.size) - np.bincount(i, diff, minlength=score.size)


def pair_loss(scores, pair):
    s = np.asarray(scores, float)
    i, j, w = pair
    require(
        s.ndim == 1
        and len(w) > 0
        and i.shape == j.shape == w.shape
        and np.isfinite(s).all()
        and np.all((i >= 0) & (j >= 0) & (i < len(s)) & (j < len(s)))
        and np.isfinite(w).all()
        and np.all(w > 0),
        "Invalid score or empty pair set",
    )
    return float(w @ np.logaddexp(0, s[j] - s[i])), _gradient(s, i, j, w)


def fit_linear(x, time, event, balanced=True, penalty=1.0):
    """Damped Newton for the strictly convex penalized logistic surrogate."""
    x = np.asarray(x, float)
    i, j, w = pairs(time, event, balanced)
    require(
        x.ndim == 2
        and x.shape[0] == len(time)
        and x.shape[1] > 0
        and np.isfinite(x).all()
        and np.isfinite(penalty)
        and penalty > 0,
        "Invalid design or penalty",
    )
    beta = np.zeros(x.shape[1])
    if not len(i) or np.sum(event) < 3:
        return beta
    dif = x[j] - x[i]
    ridge = penalty * np.eye(len(beta))

    def value(b):
        return w @ np.logaddexp(0, dif @ b) + penalty / 2 * (b @ b)

    for _ in range(50):
        prob = expit(dif @ beta)
        grad = dif.T @ (w * prob) + penalty * beta
        if np.max(np.abs(grad)) < 1e-9:
            return beta
        hess = dif.T @ ((w * prob * (1 - prob))[:, None] * dif) + ridge
        direction = np.linalg.solve(hess, grad)
        # Avoid rejecting a small Newton update at machine precision.
        if np.max(np.abs(direction)) < 1e-6:
            beta -= direction
            continue
        base, slope = value(beta), grad @ direction
        step = 1.0
        for _ in range(50):
            trial = beta - step * direction
            if value(trial) <= base - 1e-4 * step * slope:
                beta = trial
                break
            step *= 0.5
        else:
            raise ArithmeticError("Pairwise line search failed")
    raise ArithmeticError("Pairwise optimization did not converge")


def init(seed):
    rng = np.random.default_rng([seed, 180])
    theta = rng.normal(0, 8**-0.5, 80)
    theta[64:72] = 0
    return theta


def predict(theta, x):
    """Accept a single 80-vector or a stack of models on the same feature matrix."""
    w = theta[..., :64].reshape((*theta.shape[:-1], 8, 8))
    hidden = np.tanh(x @ w + theta[..., None, 64:72])
    return (hidden @ theta[..., 72:, None])[..., 0]


def net_loss(theta, x, pair, penalty):
    """Reference one-network loss for independent numerical and gradient checks."""
    w, b, v = theta[:64].reshape(8, 8), theta[64:72], theta[72:]
    h = np.tanh(x @ w + b)
    val, ds = pair_loss(h @ v, pair)
    dz = ds[:, None] * v * (1 - h * h)
    grad = np.r_[(x.T @ dz + penalty * w).ravel(), dz.sum(axis=0), h.T @ ds + penalty * v]
    return val + 0.5 * penalty * ((w * w).sum() + v @ v), grad


def _batch(datasets):
    """Pad already-reviewed records. Keep every fit's risk sets and weights separate."""
    width = max(len(t) for _, t, _ in datasets)
    x = np.zeros((len(datasets), width, 8))
    event = np.zeros(x.shape[:2])
    comparisons = []
    for k, (features, t, d) in enumerate(datasets):
        order, observed = _order(t, d)
        n = len(t)
        x[k, :n] = features[order]
        event[k, :n] = observed
        i, j, w = pairs(t[order], observed)
        require(len(i) > 0 and observed.sum() >= 3, "Neural batch requires supported data")
        comparisons.append((i + k * width, j + k * width, w))
    return x, event, tuple(np.concatenate(col) for col in zip(*comparisons, strict=True))


def _batch_gradient(theta, batch, penalty):
    """Two independent heads per dataset. Axes are objective, fit, row, hidden unit."""
    x, event, pair = batch
    w = theta[:, :, :64].reshape(2, len(x), 8, 8)
    v = theta[:, :, None, 72:]
    h = np.tanh(x @ w + theta[:, :, None, 64:72])
    s = (h @ v.swapaxes(-2, -1))[..., 0]
    # Cox risk sets are descending prefixes. Trailing padding has zero event weight.
    mass = np.exp(s[0] - s[0].max(axis=1, keepdims=True))
    total = np.cumsum(mass, axis=1)
    running = np.cumsum((event / total)[:, ::-1], axis=1)[:, ::-1]
    cox = (mass * running - event) / event.sum(axis=1, keepdims=True)
    rank = _gradient(s[1].ravel(), *pair).reshape(event.shape)
    ds = np.stack((cox, rank))[..., None]
    dz = ds * v * (1 - h * h)
    grad = np.empty_like(theta)
    grad[:, :, :64] = (x.swapaxes(-2, -1) @ dz + penalty * w).reshape(2, len(x), 64)
    grad[:, :, 64:72] = dz.sum(axis=2)
    grad[:, :, 72:] = (h * ds).sum(axis=2) + penalty * v[:, :, 0, :]
    return grad


def train_networks(datasets, initial, *, steps, lr, penalty):
    """Full-batch Adam with no cross-fit gradients, tuning or early stopping."""
    require(
        initial.shape == (80,) and steps >= 1 and lr > 0 and penalty > 0, "Invalid network plan"
    )
    if not datasets:
        return np.zeros((2, 0, 80))
    batch = _batch(datasets)
    theta = np.broadcast_to(initial, (2, len(datasets), 80)).copy()
    m = np.zeros_like(theta)
    v = np.zeros_like(theta)
    for k in range(1, steps + 1):
        g = _batch_gradient(theta, batch, penalty)
        m = 0.9 * m + 0.1 * g
        v = 0.999 * v + 0.001 * g * g
        theta -= lr * (m / (1 - 0.9**k)) / (np.sqrt(v / (1 - 0.999**k)) + 1e-8)
    require(np.isfinite(theta).all(), "Nonfinite neural fit")
    return theta
