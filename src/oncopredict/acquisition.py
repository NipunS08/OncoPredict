"""Acquisition sees features and previously purchased records only."""

from dataclasses import dataclass, field

import numpy as np
from scipy.spatial.distance import cdist
from scipy.special import xlogy

from .survival import fit, increments


@dataclass
class Vault:
    time: np.ndarray
    event: np.ndarray
    paid: list = field(default_factory=list)

    def query(self, ids):
        ids = list(map(int, ids))
        if not ids or len(set(ids + self.paid)) != len(ids + self.paid):
            raise ValueError("Empty or duplicate review")
        if min(ids) < 0 or max(ids) >= len(self.time):
            raise ValueError("Out-of-pool request")
        self.paid.extend(ids)
        return self.time[self.paid].copy(), self.event[self.paid].copy()


def kernel(x):
    d = cdist(x, x, "sqeuclidean")
    positive = d[d > 0]
    if len(positive) == 0:
        return np.ones_like(d)
    sigma = np.median(np.sqrt(positive))
    return np.exp(-d / (2 * sigma**2))


def gains(k, mass, seen, remaining):
    return mass @ np.maximum(k[:, remaining] - seen[:, None], 0)


def cover_sequence(k, permutation, prefix, mass, limit):
    """Greedy feature-only order. Initial permutation also resolves ties."""
    chosen = list(permutation[:prefix])
    available = np.ones(len(k), bool)
    available[chosen] = False
    seen = k[:, chosen].max(axis=1)
    while len(chosen) < limit:
        remaining = permutation[available[permutation]]
        pick = remaining[np.argmax(gains(k, mass, seen, remaining))]
        chosen.append(pick)
        available[pick] = False
        seen = np.maximum(seen, k[:, pick])
    return np.asarray(chosen)


def entropy(p):
    p = np.clip(p, 0.0, 1.0)
    return -(xlogy(p, p) + xlogy(1 - p, 1 - p)) / np.log(2)


def disagreement(a, b, mode="order"):
    """Axes are model, anchor, candidate. Unresolved order has probability 1-a-b."""
    q = a + b
    if np.any(q > 1 + 1e-8) or np.any(a < 0) or np.any(b < 0):
        raise ValueError("Invalid order probabilities")
    if mode == "yield":
        return q.mean(axis=(0, 1))
    p = np.divide(a, q, out=np.zeros_like(q), where=q > 0)
    rho = q / np.maximum(q.sum(axis=0), 1e-15)
    diff = entropy((rho * p).sum(axis=0)) - (rho * entropy(p)).sum(axis=0)
    return np.maximum(0, diff * (1 if mode == "undiscounted" else q.mean(axis=0))).mean(axis=0)


def committee_value(train, t, d, candidates, rng, mode, members=20):
    """Use only paid records to estimate event times, censoring and support."""
    anchors = np.unique(t[d])
    if d.sum() < 6 or len(anchors) < 3:
        return None
    samples = []
    for _ in range(members):
        ix = rng.integers(len(t), size=len(t))
        tx, dx, xx = t[ix], d[ix], train[ix]
        model = fit(xx, tx, dx)
        if model.reason:
            continue
        jumps, h = increments(tx, dx, model.predict(xx))
        c, n = np.unique(tx[~dx], return_counts=True)
        # Censor jumps after events at the same time.
        at_risk = ((tx[None, :] > c[:, None]) | ((tx[None, :] == c[:, None]) & ~dx)).sum(axis=1)
        survival_c = np.r_[1.0, np.cumprod(1 - n / at_risk)]
        g_before = survival_c[np.searchsorted(c, jumps)]
        rates = np.exp(model.predict(candidates))
        s = np.exp(-np.cumsum(h)[:, None] * rates)
        before = np.vstack([np.ones(len(candidates)), s[:-1]])
        mass = (before - s) * g_before[:, None]
        cum = np.vstack([np.zeros(len(candidates)), mass.cumsum(axis=0)])
        a = cum[np.searchsorted(jumps, anchors)]
        b = np.vstack([np.ones(len(candidates)), s])[np.searchsorted(jumps, anchors, side="right")]
        b *= survival_c[np.searchsorted(c, anchors, side="right"), None]
        samples.append((a, b, tx.max()))
    if len(samples) < 0.8 * members:
        return None
    supported = anchors <= min(s[2] for s in samples)
    if supported.sum() < 3:
        return None
    return disagreement(
        np.stack([s[0] for s in samples])[:, supported],
        np.stack([s[1] for s in samples])[:, supported],
        mode,
    )


def choose(policy, x, k, paid, remaining, t, d, size, rng, alpha=0.25, members=20, grade=None):
    """Pick a batch with frozen utility and successively updated coverage."""
    seen = k[:, paid].max(axis=1)
    weight = np.full(len(x), 1 / len(x))
    if policy == "grade_coverage":
        _, groups, n = np.unique(grade, return_inverse=True, return_counts=True)
        if n.min() >= 5:
            weight = 0.5 * weight + 0.5 / (len(n) * n[groups])
    extra = None
    if policy in {"order", "yield", "undiscounted", "utility"}:
        extra = committee_value(x[paid], t, d, x[remaining], rng, policy, members)
        if policy == "utility":
            alpha = 1.0
    elif policy in {"entropy", "filter"}:
        model = fit(x[paid], t, d)
        if not model.reason and max(t) >= 3:
            u, h = increments(t, d, model.predict(x[paid]))
            p = -np.expm1(-h[u <= 3].sum() * np.exp(model.predict(x[remaining])))
            extra = entropy(p)
            alpha = 1.0
    fallback = extra is None and policy not in {"coverage", "diversity", "grade_coverage"}
    options = np.arange(len(remaining))
    if policy == "filter" and extra is not None:
        options = np.argsort(-extra, kind="stable")[: max(size, (len(options) + 1) // 2)]
        extra = None
    chosen = []
    for _ in range(size):
        ids = remaining[options]
        gain = gains(k, weight, seen, ids)
        if policy == "diversity":
            gain = 1 - seen[ids]
        if extra is not None:
            gain = (1 - alpha) * gain + alpha * extra[options] / size
        best = options[np.argmax(gain)]
        pick = remaining[best]
        chosen.append(int(pick))
        seen = np.maximum(seen, k[:, pick])
        options = options[options != best]
    return chosen, fallback
