"""Feature-only masked reconstruction on 64 fictional measurements."""

import numpy as np
from scipy.special import expit

from .transfer_net import initialize


def initialize_auto(seed):
    """Match the scratch network's encoder initialization, then add a linear decoder."""
    rng = np.random.default_rng([seed, 171])
    limit = np.sqrt(6 / 72)
    return (*initialize(seed)[:4], rng.uniform(-limit, limit, (8, 64)), np.zeros(64))


def encode(params, x):
    w, b, v, c = params[:4]
    a = x @ w + b
    z = (a * expit(a)) @ v + c
    return z * expit(z)


def reconstruct(params, x, mask):
    return encode(params, np.where(mask, 0.0, x)) @ params[4] + params[5]


def objective(params, x, mask, l2):
    """Mean squared error on hidden entries only, plus a weight penalty."""
    if (
        x.ndim != 2
        or x.shape[1] != 64
        or not np.isfinite(x).all()
        or mask.dtype != np.bool_
        or mask.shape != x.shape
        or not mask.any()
        or l2 < 0
    ):
        raise ValueError("Invalid feature matrix, mask or penalty")
    w, b, v, c, h, e = params
    hidden = np.where(mask, 0.0, x)
    a = hidden @ w + b
    sa = expit(a)
    first = a * sa
    z = first @ v + c
    sz = expit(z)
    second = z * sz
    error = (second @ h + e - x) * mask
    n = mask.sum()
    loss = np.sum(error**2) / n + 0.5 * l2 * sum(np.vdot(p, p) for p in (w, v, h))
    delta = 2 / n * error
    dz = (delta @ h.T) * sz * (1 + z * (1 - sz))
    da = (dz @ v.T) * sa * (1 + a * (1 - sa))
    return float(loss), (
        hidden.T @ da + l2 * w,
        da.sum(axis=0),
        first.T @ dz + l2 * v,
        dz.sum(axis=0),
        second.T @ delta + l2 * h,
        delta.sum(axis=0),
    )


def draw_mask(rng, n):
    """Independently hide a uniform subset of 16 of 64 entries in each row."""
    keys = rng.random((n, 64))
    values = np.partition(keys, 15, axis=1)[:, 15:16]
    mask = keys <= values
    if not np.all(mask.sum(axis=1) == 16):
        raise ArithmeticError("Ambiguous masking draw")
    return mask


def pretrain(x, valid, seed, *, epochs, batch, lr, l2):
    """Select the lowest masked validation error without using any outcomes."""
    if len(x) % batch or epochs <= 0 or lr <= 0 or not len(x) or not len(valid):
        raise ValueError("Invalid autoencoder training schedule")
    params = initialize_auto(seed)
    rng = np.random.default_rng([seed, 172])
    hold = draw_mask(np.random.default_rng([seed, 173]), len(valid))

    def evaluate(weights):
        error = (reconstruct(weights, valid, hold) - valid)[hold]
        return float(np.mean(error**2))

    trace = {"zero": float(np.mean(valid[hold] ** 2)), "initial": evaluate(params), "epochs": []}
    m = [np.zeros_like(p) for p in params]
    v = [np.zeros_like(p) for p in params]
    step = 0
    best = None
    for _ in range(epochs):
        for idx in rng.permutation(len(x)).reshape(-1, batch):
            step += 1
            _, grads = objective(params, x[idx], draw_mask(rng, batch), l2)
            for j, (p, g) in enumerate(zip(params, grads, strict=True)):
                m[j] = 0.9 * m[j] + 0.1 * g
                v[j] = 0.999 * v[j] + 0.001 * g**2
                p -= lr * (m[j] / (1 - 0.9**step)) / (np.sqrt(v[j] / (1 - 0.999**step)) + 1e-8)
        score = evaluate(params)
        if not np.isfinite(score):
            raise ArithmeticError("Nonfinite reconstruction loss")
        if best is None or score < trace["epochs"][best]:
            best = len(trace["epochs"])
            selected = tuple(p.copy() for p in params)
        trace["epochs"].append(score)
    trace["best_epoch"] = best + 1
    return selected, trace
