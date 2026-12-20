"""Sequential acquisition for historical records with unknown time and event status.

The exponential event and censor clocks only choose records. The final predictor
is the unchanged two-feature ridge Cox model. Never pass evaluation features to select.
"""

import numpy as np
from scipy.special import log_ndtr, ndtr

from .acquisition import committee_value, gains, kernel
from .acquisition import entropy as binary_entropy
from .benchmark import SPEC, sizes
from .cohort import require

TOL = 1e-12
CLOCK = (
    "proposed",
    "sign_only",
    "no_censor",
    "no_entropy",
    "uniform",
    "entropy_mix",
    "logdet",
    "logdet_mix",
)
POLICIES = ("random", "coverage", "diversity", "order", *CLOCK)


def fit_clock(design, time, event):
    """Penalized log-rate and observed information, using only previously paid rows.

    Time is in units of mean reviewed duration. One pseudo-exposure and half a
    pseudo-event for the intercept keep the estimate finite even without events.
    """
    x, t, d = np.asarray(design, float), np.asarray(time, float), np.asarray(event)
    require(
        x.ndim == 2
        and x.shape[1] == 3
        and t.shape == d.shape == (len(x),)
        and len(x)
        and (x[:, 0] == 1).all()
        and np.isfinite(x).all()
        and np.isfinite(t).all()
        and (t > 0).all()
        and np.isin(d, [0, 1]).all(),
        "Invalid paid clock data",
    )
    t = t / t.mean()
    n_event = float(d.sum()) + 0.5
    linear = x.T @ d
    linear[0] = n_event
    penalty = np.array([0.0, 2.0, 2.0])
    b = np.array([np.log(n_event / (len(x) + 1)), 0.0, 0.0])

    def objective(v):
        with np.errstate(over="ignore"):
            return float(t @ np.exp(x @ v) + np.exp(v[0]) - linear @ v + v[1:] @ v[1:])

    for _ in range(50):
        mass = t * np.exp(x @ b)
        prior = np.exp(b[0])
        gradient = x.T @ mass + penalty * b - linear
        gradient[0] += prior
        hessian = x.T @ (mass[:, None] * x)
        hessian.flat[::4] += [prior, 2.0, 2.0]
        if np.abs(gradient).max() < 1e-9:
            return b, hessian
        step = np.linalg.solve(hessian, gradient)
        if np.abs(step).max() < 1e-5:
            b -= step
            continue
        old = objective(b)
        descent = float(gradient @ step)
        length = 1.0
        for _ in range(50):
            new = b - length * step
            if objective(new) <= old - 1e-4 * length * descent:
                b = new
                break
            length *= 0.5
        else:
            raise ArithmeticError("Clock line search failed")
    raise ArithmeticError("Clock did not converge")


def trace_drop(precision, target, design, q):
    """Exact frozen-target contraction from a rank-one precision update per query."""
    x = np.asarray(design, float)
    mass = np.asarray(q, float)
    require(
        x.ndim == 2 and mass.shape == (len(x),) and np.isfinite(mass).all() and (mass >= 0).all(),
        "Invalid information weight",
    )
    projected = x @ np.linalg.inv(precision)
    value = mass * ((projected @ target) * projected).sum(axis=1)
    value /= 1.0 + mass * (x * projected).sum(axis=1)
    require(np.isfinite(value).all() and (value >= -1e-10).all(), "Invalid contraction")
    return np.maximum(value, 0.0)


def sign_weight(k):
    """First derivative in bits at zero fractional variance reduction."""
    k = np.asarray(k, float)
    # The leading coefficient is negligible beyond 38 normal SDs.
    h = np.clip(k, -38, 38)
    return np.exp(-h * h - np.log(2 * np.pi) - log_ndtr(h) - log_ndtr(-h)) / (2 * np.log(2))


def pair_target(
    design, beta, covariance, rates, censor, *, entropy=True, observable=True, sign=False
):
    """Frozen pair matrix. Exact feature duplicates have zero utility."""
    x = np.asarray(design, float)
    rates, censor = np.asarray(rates, float), np.asarray(censor, float)
    require(
        len(x) >= 2
        and rates.shape == censor.shape == (len(x),)
        and np.isfinite(rates).all()
        and np.isfinite(censor).all()
        and (rates > 0).all()
        and (censor >= 0).all(),
        "Invalid pair rates",
    )
    i, j = np.triu_indices(len(x), 1)
    diff = x[i] - x[j]
    v = ((diff @ covariance) * diff).sum(axis=1)
    valid = v > 0
    z = np.divide(diff @ beta, np.sqrt(np.maximum(v, 0)), out=np.zeros_like(v), where=valid)
    if sign:
        w = sign_weight(z if entropy else np.zeros_like(z))
        w = np.divide(w, v, out=np.zeros_like(v), where=valid)
    else:
        w = binary_entropy(ndtr(z)) if entropy else np.ones_like(v)
    if observable:
        total = rates[i] + rates[j]
        w *= total / (total + censor[i] + censor[j])
    return diff.T @ (w[:, None] * diff) / len(i)


def utilities(design, paid, time, event, remaining, policy):
    """Score the full candidate set before purchasing any additional outcome."""
    paid_x = design[paid]
    b, h = fit_clock(paid_x, time, event)
    c, _ = fit_clock(paid_x, time, ~np.asarray(event, bool))
    v = np.linalg.inv(h)
    rates = np.exp(design @ b)
    censor = np.exp(design @ c)
    q = rates / (rates + censor)
    if policy == "no_censor":
        q = np.full(len(design), (float(np.sum(event)) + 0.5) / (len(event) + 1))
    x = design[remaining]
    if policy in ("logdet", "logdet_mix"):
        scores = np.log1p(q[remaining] * np.sum((x @ v) * x, axis=1))
        return scores, q[remaining]
    uniform = policy == "uniform"
    target = pair_target(
        design,
        b,
        v,
        rates,
        censor,
        entropy=policy != "no_entropy" and not uniform,
        observable=policy != "no_censor" and not uniform,
        sign=policy != "entropy_mix" and not uniform,
    )
    drop = trace_drop(h, target, x, q[remaining])
    require((drop <= np.trace(v @ target) + 1e-10).all(), "Contraction exceeds current trace")
    return drop, q[remaining]


def choose_first(values):
    """Ties within 1e-12 in the relevant score follow the shared permutation."""
    require(len(values) and np.isfinite(values).all(), "Nonfinite or empty decision")
    return int(np.flatnonzero(values.max() - values <= TOL)[0])


def combine(representation, info, policy):
    """Scaling by maxima leaves geometric-mean ordering unchanged away from ties."""
    if info.max() <= TOL:
        return representation, True
    score = info / info.max()
    if policy in ("sign_only", "logdet") or representation.max() <= TOL:
        return score, False
    return np.sqrt(score * (representation / representation.max())), False


def select(x, vault, perm, stop, policy="proposed", *, rng=None):
    """Return paid IDs and one diagnostic entry per decision after the common prefix.

    The vault may only reveal previously purchased records and the new query.
    No feature outside the training pool is used. The committee control keeps
    its original two-at-a-time acquisitions with a shared numeric tie convention.
    """
    x = np.asarray(x, float)
    n = len(x)
    perm = np.asarray(perm)
    require(
        n >= 3
        and x.shape == (n, 2)
        and np.isfinite(x).all()
        and perm.shape == (n,)
        and np.issubdtype(perm.dtype, np.integer)
        and np.array_equal(np.sort(perm), np.arange(n))
        and policy in POLICIES
        and isinstance(stop, (int, np.integer)),
        "Invalid acquisition setup",
    )
    prefix, middle, sixty = sizes(n)[2:5]
    require(prefix <= stop <= n, "Budget outside possible range")
    if policy == "order":
        require(rng is not None, "Committee requires a dedicated random stream")
    design = np.column_stack([np.ones(n), x])
    similarity = kernel(x)
    mass = np.full(n, 1 / n)
    paid = perm[:prefix].tolist()
    time, event = vault.query(paid)
    seen = similarity[:, paid].max(axis=1)
    remaining = perm[prefix:].copy()
    log = []
    while len(paid) < stop:
        size = 1
        fallback = False
        extra = None
        if policy == "order":
            end = min(k for k in (middle, sixty, stop) if k > len(paid))
            size = min(2, end - len(paid))
            extra = committee_value(
                x[paid], time, event, x[remaining], rng, "order", SPEC["committee"]
            )
            fallback = extra is None
        start = len(paid)
        for _ in range(size):
            coverage = gains(similarity, mass, seen, remaining)
            baseline = choose_first(coverage)
            q = None
            if policy == "random":
                score = np.arange(len(remaining), 0, -1)
            elif policy == "diversity":
                score = 1.0 - seen[remaining]
            elif policy in CLOCK:
                info, prob = utilities(design, paid, time, event, remaining, policy)
                score, fallback = combine(coverage, info, policy)
                q = prob
            elif extra is not None:
                a = SPEC["order_alpha"]
                score = (1 - a) * coverage + a * extra / size
            else:
                score = coverage
            j = choose_first(score)
            pick = int(remaining[j])
            log.append(
                {
                    "id": pick,
                    "review": len(paid) + 1,
                    "fallback": bool(fallback),
                    "changed": j != baseline,
                    "event_proxy": None if q is None else float(q[j]),
                    "score": float(score[j]),
                    "coverage_gain": float(coverage[j]),
                }
            )
            paid.append(pick)
            seen = np.maximum(seen, similarity[:, pick])
            remaining = np.delete(remaining, j)
            if extra is not None:
                extra = np.delete(extra, j)
        time, event = vault.query(paid[start:])
    return np.asarray(paid), log
