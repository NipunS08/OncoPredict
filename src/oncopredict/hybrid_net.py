"""Small ranking networks, including paid-only early stopping and a fixed Cox offset."""

from math import ceil

import numpy as np

from .pretraining import require, supported
from .ranking_rank import _batch, _gradient, init, pairs

# Parameter counts identify the fixed architectures without padding the hidden layers.
SHAPES = {40: (4, 1), 60: (4, 2), 80: (8, 1), 152: (8, 2)}
SIZES = {
    "original": 80,
    "strong": 80,
    "narrow": 40,
    "compact": 40,
    "dropout": 80,
    "early": 80,
    "deep": 60,
    "residual": 60,
    "member1": 80,
    "member2": 80,
}


def initial(seed, width, depth, member=0):
    """Share the first-layer columns and matching output weights across widths."""
    require(width in (4, 8) and depth in (1, 2) and member in (0, 1, 2), "Unsupported architecture")
    base = (
        init(seed)
        if not member
        else np.random.default_rng([seed, 190, member]).normal(0, 8**-0.5, 80)
    )
    first = base[:64].reshape(8, 8)[:, :width]
    last = base[72 : 72 + width]
    parts = [first.ravel(), np.zeros(width)]
    if depth == 2:
        parts.extend(
            [np.random.default_rng([seed, 192]).normal(0, width**-0.5, width**2), np.zeros(width)]
        )
    return np.concatenate([*parts, last])


def unpack(theta):
    width, depth = SHAPES[theta.shape[-1]]
    w = theta[..., : 8 * width].reshape((*theta.shape[:-1], 8, width))
    b = theta[..., None, 8 * width : 9 * width]
    v = theta[..., -width:, None]
    if depth == 1:
        return w, b, None, None, v
    u = theta[..., 9 * width : -2 * width].reshape((*theta.shape[:-1], width, width))
    return w, b, u, theta[..., None, -2 * width : -width], v


def predict(theta, x, offset=0.0):
    w, b, u, c, v = unpack(theta)
    h = np.tanh(x @ w + b)
    if u is not None:
        h = np.tanh(h @ u + c)
    return (h @ v)[..., 0] + offset


def gradient(theta, batch, penalty, offset, mask=None):
    """Differentiate through each fit separately. The additive Cox prediction stays fixed."""
    x, _, pair = batch
    w, b, u, c, v = unpack(theta)
    h1 = np.tanh(x @ w + b)
    h = h1 if u is None else np.tanh(h1 @ u + c)
    active = h if mask is None else h * mask
    s = (active @ v)[..., 0] + offset
    ds = _gradient(s.ravel(), *pair).reshape((*s.shape, 1))
    dh = ds * v.swapaxes(-1, -2)
    if mask is not None:
        dh *= mask
    dz = dh * (1 - h * h)
    grad = np.empty_like(theta)
    gw, gb, gu, gc, gv = unpack(grad)
    gv[..., 0] = (active * ds).sum(axis=1) + penalty * v[..., 0]
    if u is not None:
        gu[:] = h1.swapaxes(-1, -2) @ dz + penalty * u
        gc[:] = dz.sum(axis=1, keepdims=True)
        dz = (dz @ u.swapaxes(-1, -2)) * (1 - h1 * h1)
    gw[:] = x.swapaxes(-1, -2) @ dz + penalty * w
    gb[:] = dz.sum(axis=1, keepdims=True)
    return grad


def trajectory(batch, start, penalty, plan, *, offset=0.0, drop_seed=None):
    """Full-batch Adam checkpoints. The same mask stream is reused by paid row rank."""
    theta = np.broadcast_to(start, (len(batch[0]), len(start))).copy()
    m = np.zeros_like(theta)
    v = np.zeros_like(theta)
    checkpoints = []
    mask = None
    if drop_seed is not None:
        rng = np.random.default_rng([drop_seed, 191])
        keep = 1 - plan["dropout"]
        width = SHAPES[len(start)][0]
    for k in range(1, plan["steps"] + 1):
        if drop_seed is not None:
            mask = (rng.random((62, width))[: batch[0].shape[1]] < keep) / keep
        g = gradient(theta, batch, penalty, offset, mask)
        m = 0.9 * m + 0.1 * g
        v = 0.999 * v + 0.001 * g * g
        theta -= plan["lr"] * (m / (1 - 0.9**k)) / (np.sqrt(v / (1 - 0.999**k)) + 1e-8)
        if k % plan["check_every"] == 0:
            checkpoints.append(theta.copy())
    out = np.stack(checkpoints)
    require(np.isfinite(out).all(), "Nonfinite neural trajectory")
    return out


def split(data, seed, plan):
    """Form disjoint internal partitions strictly within the paid training data."""
    x, t, d = data
    idx = np.random.default_rng([seed, 193, len(t)]).permutation(len(t))
    cut = ceil(len(t) * plan["validation_fraction"])
    train, val = np.sort(idx[cut:]), np.sort(idx[:cut])
    if not supported(t[train], d[train]):
        return None
    pair = pairs(t[val], d[val])
    if not len(pair[0]):
        return None
    return (x[train], t[train], d[train]), (x[val], pair)


def checkpoint(losses, patience):
    """Return the earliest best checkpoint seen before the patience limit."""
    best = 0
    for i in range(1, len(losses)):
        if losses[i] < losses[best]:
            best = i
        elif i - best >= patience:
            break
    return best


def early_choices(datasets, seed, plan):
    """Choose epochs from inner validation records. Unusable splits keep full training."""
    folds = [split(data, seed, plan) for data in datasets]
    eligible = np.array([fold is not None for fold in folds], dtype=bool)
    epochs = np.full(len(datasets), plan["steps"], dtype=int)
    if eligible.any():
        train, valid = zip(*(f for f in folds if f is not None), strict=True)
        path = trajectory(_batch(train), initial(seed, 8, 1), plan["penalty"], plan)
        for k, idx in enumerate(np.flatnonzero(eligible)):
            x, (i, j, w) = valid[k]
            scores = predict(path[:, k], x)
            losses = np.logaddexp(0, scores[:, j] - scores[:, i]) @ w
            require(np.isfinite(losses).all(), "Invalid early stopping loss")
            epochs[idx] = (checkpoint(losses, plan["patience"]) + 1) * plan["check_every"]
    return eligible, epochs


def fit_networks(datasets, cox, seed, plan):
    """Each dataset already excludes all unpaid outcomes. Reuse full-fit checkpoints."""
    eligible, epochs = early_choices(datasets, seed, plan)
    if not datasets:
        return {name: np.zeros((0, size)) for name, size in SIZES.items()}, eligible, epochs
    batch = _batch(datasets)
    base = initial(seed, 8, 1)
    shallow = initial(seed, 4, 1)
    deep = initial(seed, 4, 2)
    weak, strong = plan["penalty"], plan["strong"]
    path = trajectory(batch, base, weak, plan)
    offset = (batch[0] @ cox[..., None])[..., 0]
    models = {
        "original": path[-1],
        "early": path[epochs // plan["check_every"] - 1, np.arange(len(epochs))],
        "strong": trajectory(batch, base, strong, plan)[-1],
        "narrow": trajectory(batch, shallow, weak, plan)[-1],
        "compact": trajectory(batch, shallow, strong, plan)[-1],
        "dropout": trajectory(batch, base, weak, plan, drop_seed=seed)[-1],
        "deep": trajectory(batch, deep, strong, plan)[-1],
        "residual": trajectory(batch, deep, strong, plan, offset=offset)[-1],
    }
    for member in range(1, plan["ensemble_size"]):
        models[f"member{member}"] = trajectory(batch, initial(seed, 8, 1, member), strong, plan)[-1]
    require(models.keys() == SIZES.keys(), "Missing neural weights")
    return models, eligible, epochs
