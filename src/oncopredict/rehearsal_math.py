"""Post-run numerical cross-check specific to the heavy-censoring synthetic generator."""

import numpy as np
from scipy.integrate import quad_vec
from scipy.special import expit, ndtr, roots_hermitenorm

from .cohort import require

# Rows map independent N(0,1) variables to the two synthetic features in simulation.clocks.
MAPPING = np.array([[1.0, 0.0], [0.7, np.sqrt(0.51)]])
TRUTH = np.array([0.9, -0.4])


def integrate(slopes, rate, nodes=64):
    """Population strict C for fixed linear scores using raw (unstandardized) slopes.

    Independent exponential event and censor clocks, no enrichment or time-varying effects.
    Condition on the mean and standardized difference of two Gaussian log hazards.
    """
    slopes = np.asarray(slopes, float)
    require(
        slopes.ndim == 2 and slopes.shape[1] == 2 and np.isfinite(slopes).all(), "Invalid slopes"
    )
    require(np.isfinite(rate) and rate > 0 and nodes > 0, "Invalid quadrature")
    h = TRUTH @ MAPPING
    half_sd = np.linalg.norm(h) / np.sqrt(2)
    coeff = slopes @ MAPPING
    projection = coeff @ h
    residual = np.abs(coeff[:, 0] * h[1] - coeff[:, 1] * h[0])
    ratio = projection / np.where(residual > 0, residual, 1)
    means, weights = roots_hermitenorm(nodes)
    weights = weights / np.sqrt(2 * np.pi)

    def conditional(z):
        u = half_sd * z
        observed = weights @ expit(half_sd * means + np.log(np.cosh(u)) - np.log(rate))
        direction = ndtr(z * ratio)
        direction = np.where(residual == 0, (1 + np.sign(projection)) / 2, direction)
        credit = 0.5 + np.tanh(u) * (direction - 0.5)
        return np.r_[1, credit] * (observed * np.exp(-z * z / 2) * np.sqrt(2 / np.pi))

    # Fold at zero by symmetry. The omitted standard normal tails beyond ten SD
    # have probability below 2e-23. Subdivide near zero for nearly parallel scores.
    result, error = quad_vec(
        conditional, 0, 10, points=[0.001, 0.01, 0.1, 1], epsabs=1e-12, epsrel=1e-11
    )
    require(error < 1e-9 and result[0] > 0, "Quadrature failed")
    return result[1:] / result[0]


def crosscheck(frozen, rate, draws):
    """Independent target value for the matched scenario, conditional on frozen source fits."""
    idx = [frozen["names"].index(p) for p in ("coverage_60", "full")]
    slopes = np.asarray(frozen["coefficients"])[idx] / np.asarray(frozen["scale"])
    flat = slopes.reshape(-1, 2)
    a = integrate(flat, rate, 32)
    b = integrate(flat, rate, 64)
    discrepancy = float(np.max(np.abs(a - b)))
    require(discrepancy < 1e-9, "Unstable integration")
    partial, full = b.reshape(2, -1).mean(axis=1)
    delta = float(partial - full)
    counts = {}
    for n in sorted({r["n"] for r in draws}):
        intervals = [r["interval"] for r in draws if r["n"] == n and not r.get("unsupported")]
        counts[str(n)] = sum(lo <= delta <= hi for lo, hi in intervals)
    return {
        "coverage_60": float(partial),
        "full": float(full),
        "delta": delta,
        "max_change": discrepancy,
        "contains": counts,
    }
