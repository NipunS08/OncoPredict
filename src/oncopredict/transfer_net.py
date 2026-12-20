"""Two-hidden-layer survival network for the continuous-time synthetic study.

Use full risk sets for every gradient step. Sorting once avoids a dense
events-by-profiles matrix. This implementation rejects tied follow-up times.
"""

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit


def _order(time, event):
    t = np.asarray(time, float)
    d = np.asarray(event)
    if (
        t.ndim != 1
        or d.shape != t.shape
        or not np.isfinite(t).all()
        or (t <= 0).any()
        or not np.isin(d, [0, 1]).all()
        or not d.any()
    ):
        raise ValueError("Need positive times and at least one observed event")
    order = np.argsort(-t)
    if (np.diff(t[order]) == 0).any():
        raise ValueError("The synthetic Cox loss requires distinct times")
    return order, d[order].astype(bool)


def _sorted_loss(s, d):
    """Cox loss on descending times. Each prefix is one risk set."""
    high = s.max()
    shifted = s - high
    if shifted.min() > -600:
        weights = np.exp(shifted)
        total = np.cumsum(weights)
        loss = np.mean(np.log(total[d]) - shifted[d])
        grad = weights * np.cumsum((d / total)[::-1])[::-1]
    else:
        # An extreme score late in the array can underflow an entire earlier prefix.
        log_total = np.logaddexp.accumulate(shifted)
        loss = np.mean(log_total[d] - shifted[d])
        terms = np.where(d, -log_total, -np.inf)
        grad = np.exp(shifted + np.logaddexp.accumulate(terms[::-1])[::-1])
    grad[d] -= 1
    return float(loss), grad / d.sum()


def cox_loss(scores, time, event):
    order, d = _order(time, event)
    s = np.asarray(scores, float)
    if s.shape != d.shape or not np.isfinite(s).all():
        raise ValueError("Invalid risk scores")
    loss, grad = _sorted_loss(s[order], d)
    restored = np.empty_like(grad)
    restored[order] = grad
    return loss, restored


def initialize(seed):
    """Seeded Xavier uniform weights. Output intercept cancels in the Cox loss."""
    rng = np.random.default_rng(seed)

    def layer(i, j):
        width = (6 / (i + j)) ** 0.5
        return rng.uniform(-width, width, size=(i, j))

    return layer(64, 32), np.zeros(32), layer(32, 8), np.zeros(8), layer(8, 1).ravel()


def predict(params, x):
    w, b, v, c, h = params
    a = x @ w + b
    z = (a * expit(a)) @ v + c
    return (z * expit(z)) @ h


def _backprop(params, x, d, l2):
    w, b, v, c, h = params
    a = x @ w + b
    sa = expit(a)
    first = a * sa
    z = first @ v + c
    sz = expit(z)
    second = z * sz
    loss, delta = _sorted_loss(second @ h, d)
    dz = delta[:, None] * h * sz * (1 + z * (1 - sz))
    da = (dz @ v.T) * sa * (1 + a * (1 - sa))
    grads = (
        x.T @ da + l2 * w,
        da.sum(axis=0),
        first.T @ dz + l2 * v,
        dz.sum(axis=0),
        second.T @ delta + l2 * h,
    )
    return loss + 0.5 * l2 * sum(float(np.vdot(q, q)) for q in (w, v, h)), grads


def _prepare(data):
    x, time, event = data
    order, d = _order(time, event)
    if x.shape != (len(d), 64) or not np.isfinite(x).all():
        raise ValueError("Expected 64 finite features per synthetic subject")
    return np.ascontiguousarray(x[order], dtype=float), d


def objective(params, x, time, event, l2):
    return _backprop(params, *_prepare((x, time, event)), l2)


def train(initial, data, *, steps, lr, l2, valid=None):
    """Fresh Adam state per call. Only source pretraining uses validation.

    When a validation split is supplied, retain the earliest parameter set
    minimizing unpenalized validation loss. Otherwise return the last weights.
    """
    if steps < 1 or lr <= 0 or l2 < 0:
        raise ValueError("Invalid training schedule")
    x, d = _prepare(data)
    if valid is not None:
        vx, vd = _prepare(valid)
    params = tuple(p.copy() for p in initial)
    m = [np.zeros_like(w) for w in params]
    v = [np.zeros_like(w) for w in params]
    best = None
    trace = []
    for step in range(1, steps + 1):
        loss, grad = _backprop(params, x, d, l2)
        for j, p in enumerate(params):
            m[j] = 0.9 * m[j] + 0.1 * grad[j]
            v[j] = 0.999 * v[j] + 0.001 * grad[j] ** 2
            p -= lr * (m[j] / (1 - 0.9**step)) / (np.sqrt(v[j] / (1 - 0.999**step)) + 1e-8)
        if not np.isfinite(loss) or not all(np.isfinite(p).all() for p in params):
            raise ArithmeticError("Nonfinite network weights or loss")
        if valid is not None:
            value = _sorted_loss(predict(params, vx), vd)[0]
            if not np.isfinite(value):
                raise ArithmeticError("Nonfinite validation loss")
            if best is None or value < trace[best - 1]:
                best = step
                selected = tuple(p.copy() for p in params)
            trace.append(value)
    if best is None:
        return params, steps, trace
    return selected, best, trace


def ridge(data, penalty):
    """Same risk sets as the network, with a linear score and ridge penalty."""
    x, d = _prepare(data)

    def loss(w):
        val, grad = _sorted_loss(x @ w, d)
        return val + 0.5 * penalty * (w @ w), x.T @ grad + penalty * w

    fit = minimize(
        loss,
        np.zeros(x.shape[1]),
        jac=True,
        method="L-BFGS-B",
        options={"gtol": 1e-8, "ftol": 1e-13},
    )
    if not fit.success or np.max(np.abs(fit.jac)) > 1e-5:
        raise ArithmeticError("Linear Cox optimizer failed")
    return fit.x
