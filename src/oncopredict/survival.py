"""Event-averaged ridge Cox estimation with Efron ties and strict concordance."""

from dataclasses import dataclass

import numpy as np


def standardize(train, test, weights=None):
    center = np.average(train, axis=0, weights=weights)
    sd = np.sqrt(np.average((train - center) ** 2, axis=0, weights=weights))
    sd[sd < 1e-12] = 1.0
    return (train - center) / sd, (test - center) / sd


def risk_design(t, d):
    """One denominator row per event, removing successive fractions of tied events."""
    index = np.flatnonzero(d)
    ti = t[index]
    r = (t[None, :] >= ti[:, None]).astype(float)
    ties = (t[None, :] == ti[:, None]) & d
    prior = np.tril(ties[:, index], k=-1).sum(axis=1)
    return r - (prior / ties.sum(axis=1))[:, None] * ties


def derivatives(beta, x, design, mean_event, ridge):
    eta = x @ beta
    shift = eta.max()
    mass = design * np.exp(eta - shift)
    denom = mass.sum(axis=1)
    p = mass / denom[:, None]
    mux = p @ x
    loss = np.log(denom).mean() + shift - mean_event @ beta + 0.5 * ridge * (beta @ beta)
    grad = mux.mean(axis=0) - mean_event + ridge * beta
    hess = x.T @ (p.mean(axis=0)[:, None] * x) - mux.T @ mux / len(design)
    hess.flat[:: len(beta) + 1] += ridge
    return loss, grad, hess


@dataclass
class Cox:
    beta: np.ndarray
    reason: str = ""

    def predict(self, x):
        return x @ self.beta


def fit(x, t, d, ridge=1.0, weights=None):
    """Frequency weights are integer patient multiplicities, never extra queries."""
    empty = np.zeros(x.shape[1])
    if d.sum() < 3:
        return Cox(empty, "under_three_events")
    if t[d].min() >= t.max():
        return Cox(empty, "no_pair")
    if weights is not None:
        rows = np.repeat(np.arange(len(t)), weights)
        x, t, d = x[rows], t[rows], d[rows]
    design = risk_design(t, d)
    mean_event = x[d].mean(axis=0)
    beta = empty.copy()
    try:
        with np.errstate(over="raise", invalid="raise", divide="raise"):
            for _ in range(20):
                _old, grad, hess = derivatives(beta, x, design, mean_event, ridge)
                step = np.linalg.solve(hess, grad)
                if np.max(np.abs(step)) < 1e-8:
                    return Cox(beta - step)
                beta -= step
            from scipy.optimize import minimize

            fun = lambda b: derivatives(b, x, design, mean_event, ridge)[:2]
            opt = minimize(fun, empty, jac=True, method="BFGS", tol=1e-7)
            if opt.success:
                return Cox(opt.x)
    except (np.linalg.LinAlgError, FloatingPointError):
        pass
    return Cox(empty, "numerical_failure")


def increments(t, events, eta):
    """Breslow hazard increments over observed jumps for the exploratory committee."""
    times, k = np.unique(t[events], return_counts=True)
    return times, k / ((t[None, :] >= times[:, None]) @ np.exp(eta))


def strict_pairs(t, d, weights=None):
    i, j = np.nonzero(d[:, None] & (t[:, None] < t[None, :]))
    w = np.ones(len(i)) if weights is None else weights[i] * weights[j]
    return i, j, w


def concordance_counts(score, pairs):
    i, j, w = pairs
    delta = score[i] - score[j]
    return np.array([w @ ((delta > 0) + 0.5 * (delta == 0)), w.sum()], dtype=float)


def concordance(t, d, score):
    wins, total = concordance_counts(score, strict_pairs(t, d))
    return wins / total if total else np.nan
