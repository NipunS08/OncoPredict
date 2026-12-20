"""Intervene on four inputs to the Step 11 acquisition score, one decision at a time."""

import numpy as np

from .acquisition import gains, kernel
from .active_policy import PREFIX, _pairs, fit_clock, pair_matrix
from .ordering_policy import choose_first, combine, trace_drop
from .pretraining import require

FACTORS = ("candidate", "precision", "margin", "pair")
CORNERS = tuple(f"{i:04b}" for i in range(16))
STATIC, ADAPTIVE = CORNERS[0], CORNERS[-1]
ADDITIONAL = ("pooled", "plain_static", "plain_adaptive", "random", "full")
POLICIES = CORNERS + ADDITIONAL
BLIND = (STATIC, "plain_static", "random")
ALIASES = {"pooled": ADAPTIVE, "plain_static": STATIC, "plain_adaptive": ADAPTIVE}


def static_precision(reviewed):
    prior = np.full(reviewed.shape[1], 2.0)
    prior[0] = 0.5
    return 0.5 * reviewed.T @ reviewed + np.diag(prior)


def scores(design, paid, t, d, remaining, seen, policy, *, pairs=None):
    """Only t and d for paid rows are available. Disabled outputs take Step 11 static values."""
    bits = ALIASES.get(policy, policy)
    require(bits in CORNERS, "Unknown score specification")
    candidate, precision, margin, pair = (bit == "1" for bit in bits)
    reviewed = design[paid]
    if bits != STATIC:
        b, h = fit_clock(reviewed, t, d)
    if pair or (candidate and policy != "pooled"):
        c, _ = fit_clock(reviewed, t, ~np.asarray(d, bool))
        event_rate = np.exp(design @ b)
        censor_rate = np.exp(design @ c)
    if policy == "pooled":
        q = np.full(len(remaining), (float(np.sum(d)) + 0.5) / (len(d) + 1))
    elif candidate:
        q = (event_rate / (event_rate + censor_rate))[remaining]
    else:
        q = np.full(len(remaining), 0.5)
    if not precision:
        h = static_precision(reviewed)
    if not margin:
        b = np.zeros(design.shape[1])
    if not pair:
        event_rate = censor_rate = np.ones(len(design))
    target = pair_matrix(
        design,
        b,
        np.linalg.inv(h),
        event_rate,
        censor_rate,
        seen,
        residual=policy not in ("plain_static", "plain_adaptive"),
        pairs=pairs,
    )
    return trace_drop(h, target, design[remaining], q)


def select(x, vault, perm, stop, policy):
    """Replay an entire policy from the same prefix. A switch can alter all later purchases."""
    x, perm = np.asarray(x, float), np.asarray(perm)
    require(
        policy in POLICIES[:-1]
        and x.shape == (62, 8)
        and np.isfinite(x).all()
        and np.issubdtype(perm.dtype, np.integer)
        and np.array_equal(np.sort(perm), np.arange(62))
        and isinstance(stop, (int, np.integer))
        and PREFIX <= stop <= len(x),
        "Invalid policy, features, order or budget",
    )
    design = np.column_stack((np.ones(len(x)), x))
    pairs = _pairs(design)
    k = kernel(x)
    mass = np.full(len(x), 1 / len(x))
    paid = perm[:PREFIX].tolist()
    remaining = perm[PREFIX:].copy()
    seen = k[:, paid].max(axis=1)
    t, d = vault.query(paid)
    history = []
    while len(paid) < stop:
        coverage = gains(k, mass, seen, remaining)
        if policy == "random":
            j, fallback = 0, False
        else:
            info = scores(design, paid, t, d, remaining, seen, policy, pairs=pairs)
            values, fallback = combine(coverage, info, "sign_only")
            j = choose_first(values)
        pick = int(remaining[j])
        history.append({"id": pick, "fallback": bool(fallback), "gain": float(coverage[j])})
        paid.append(pick)
        t, d = vault.query([pick])
        seen = np.maximum(seen, k[:, pick])
        remaining = np.delete(remaining, j)
    return np.asarray(paid), history
