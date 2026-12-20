"""Learn a candidate probability blend from forecasts made before paying for outcomes."""

import numpy as np

from .acquisition import gains, kernel
from .active_policy import PREFIX, _pairs, fit_clock, pair_matrix
from .ordering_policy import choose_first, combine, trace_drop
from .pretraining import require

RIDGE = 1.0


def blend_weight(numerator, energy):
    """Constrained online ridge optimum with a zero-centred unit penalty."""
    require(
        np.isfinite(numerator) and np.isfinite(energy) and energy >= 0,
        "Invalid blend evidence",
    )
    return float(np.clip(numerator / (RIDGE + energy), 0, 1))


def forecasts(design, paid, t, d):
    """Use only reviewed outcomes. The full design contains features and an intercept."""
    b, h = fit_clock(design[paid], t, d)
    c, _ = fit_clock(design[paid], t, ~np.asarray(d, bool))
    rates, censor = np.exp(design @ b), np.exp(design @ c)
    pooled = (float(np.sum(d)) + 0.5) / (len(paid) + 1)
    return b, h, rates, censor, pooled, rates / (rates + censor)


def select(x, vault, perm, stop, policy="blend"):
    """Ordinary selectors have no argument for simulator inputs or unknown outcomes."""
    require(policy in ("pooled", "individual", "blend"), "Invalid review policy")
    return _sequence(x, vault, perm, stop, policy, None)


def diagnostic_select(x, vault, perm, stop, probabilities):
    """Separate interface for the simulation-only comparison of fixed candidate weights."""
    q = np.asarray(probabilities, float)
    require(q.shape == (62,) and np.all((q > 0) & (q < 1)), "Invalid simulator probabilities")
    return _sequence(x, vault, perm, stop, "diagnostic", q)


def _sequence(x, vault, perm, stop, policy, control):
    x, perm = np.asarray(x, float), np.asarray(perm)
    require(
        x.shape == (62, 8)
        and np.isfinite(x).all()
        and np.issubdtype(perm.dtype, np.integer)
        and np.array_equal(np.sort(perm), np.arange(62))
        and isinstance(stop, (int, np.integer))
        and PREFIX <= stop <= len(x),
        "Invalid features, order or budget",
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
    numerator, energy = 0.0, 0.0
    while len(paid) < stop:
        b, h, rates, censor, pooled, individual = forecasts(design, paid, t, d)
        if policy == "blend":
            alpha = blend_weight(numerator, energy)
            q = pooled + alpha * (individual - pooled)
        elif policy == "individual":
            alpha, q = 1.0, individual
        elif policy == "pooled":
            alpha, q = 0.0, np.full(len(x), pooled)
        else:
            alpha, q = None, control
        target = pair_matrix(design, b, np.linalg.inv(h), rates, censor, seen, pairs=pairs)
        info = trace_drop(h, target, design[remaining], q[remaining])
        values, fallback = combine(gains(k, mass, seen, remaining), info, "sign_only")
        j = choose_first(values)
        pick = int(remaining[j])
        # Freeze this decision and both expert forecasts before the query.
        history.append(
            {
                "id": pick,
                "fallback": bool(fallback),
                "alpha": alpha,
                "pooled": pooled,
                "individual": float(individual[pick]),
                "weight": float(q[pick]),
            }
        )
        paid.append(pick)
        t, d = vault.query([pick])
        if policy == "blend":
            gap = float(individual[pick]) - pooled
            numerator += gap * (float(d[-1]) - pooled)
            energy += gap * gap
        seen = np.maximum(seen, k[:, pick])
        remaining = np.delete(remaining, j)
    return np.asarray(paid), history
