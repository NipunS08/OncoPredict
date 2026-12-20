"""Sequential record selection targeting pair directions with poorly covered endpoints."""

import numpy as np

from .acquisition import gains, kernel
from .cohort import require
from .ordering_policy import TOL, choose_first, combine, sign_weight, trace_drop

PREFIX = 13
POLICIES = (
    "random",
    "coverage",
    "diversity",
    "logdet",
    "sign_only",
    "product",
    "proposed",
    "static",
)
GEOMETRIC = ("random", "coverage", "diversity")


def fit_clock(design, t, d):
    """Step 8 exponential clock with an intercept and one penalty per slope."""
    x, t, d = np.asarray(design, float), np.asarray(t, float), np.asarray(d)
    require(
        x.ndim == 2
        and x.shape[1] >= 2
        and len(x) > 0
        and (x[:, 0] == 1).all()
        and t.shape == d.shape == (len(x),)
        and np.isfinite(x).all()
        and np.isfinite(t).all()
        and (t > 0).all()
        and np.isin(d, (0, 1)).all(),
        "Invalid reviewed clock data",
    )
    t = t / t.mean()
    linear = x.T @ d
    linear[0] += 0.5
    beta = np.zeros(x.shape[1])
    beta[0] = np.log(linear[0] / (len(t) + 1))
    ridge = np.full(len(beta), 2.0)
    ridge[0] = 0.0

    def value(b):
        with np.errstate(over="ignore"):
            return t @ np.exp(x @ b) + np.exp(b[0]) - linear @ b + b[1:] @ b[1:]

    for _ in range(60):
        mass = t * np.exp(x @ beta)
        prior = np.exp(beta[0])
        grad = x.T @ mass + ridge * beta - linear
        grad[0] += prior
        h = x.T @ (mass[:, None] * x) + np.diag(ridge)
        h[0, 0] += prior
        if np.max(np.abs(grad)) < 1e-9:
            return beta, h
        step = np.linalg.solve(h, grad)
        if np.max(np.abs(step)) < 1e-5:
            beta -= step
            continue
        base, descent = value(beta), float(grad @ step)
        length = 1.0
        for _ in range(60):
            candidate = beta - length * step
            if value(candidate) <= base - 1e-4 * length * descent:
                beta = candidate
                break
            length *= 0.5
        else:
            raise ArithmeticError("Exponential clock line search failed")
    raise ArithmeticError("Exponential clock did not converge")


def _pairs(design):
    a, b = np.triu_indices(len(design), 1)
    return a, b, design[a] - design[b]


def pair_matrix(design, beta, cov, rates, censor, seen, *, residual=True, pairs=None):
    """Frozen weighted target of pair-sign information. Duplicate profiles contribute zero."""
    n = len(design)
    rates, censor, seen = map(np.asarray, (rates, censor, seen))
    require(
        n >= 2
        and rates.shape == censor.shape == seen.shape == (n,)
        and np.isfinite(rates).all()
        and (rates > 0).all()
        and np.isfinite(censor).all()
        and (censor >= 0).all()
        and np.all((seen >= 0) & (seen <= 1)),
        "Invalid pair probabilities or coverage",
    )
    a, b, diff = _pairs(design) if pairs is None else pairs
    v = np.einsum("ij,ij->i", diff @ cov, diff)
    require(
        np.isfinite(v).all() and ((v > 0) | (diff == 0).all(axis=1)).all(),
        "Nonpositive pair variance",
    )
    k = np.divide(diff @ beta, np.sqrt(v), where=v > 0, out=np.zeros_like(v))
    weight = np.divide(sign_weight(k), v, where=v > 0, out=np.zeros_like(v))
    observations = rates[a] + rates[b]
    weight *= observations / (observations + censor[a] + censor[b])
    if residual:
        weight *= 1 - (seen[a] + seen[b]) / 2
    return diff.T @ (weight[:, None] * diff) / len(a)


def _information(design, pairs, paid, t, d, remaining, seen, policy):
    reviewed = design[paid]
    if policy == "static":
        beta = np.zeros(design.shape[1])
        prior = np.full(len(beta), 2.0)
        prior[0] = 0.5
        h = 0.5 * reviewed.T @ reviewed + np.diag(prior)
        rates = censor = np.ones(len(design))
    else:
        beta, h = fit_clock(reviewed, t, d)
        c, _ = fit_clock(reviewed, t, ~np.asarray(d, bool))
        rates = np.exp(design @ beta)
        censor = np.exp(design @ c)
    cov = np.linalg.inv(h)
    x = design[remaining]
    q = (rates / (rates + censor))[remaining]
    if policy == "logdet":
        return np.log1p(q * ((x @ cov) * x).sum(axis=1))
    target = pair_matrix(
        design,
        beta,
        cov,
        rates,
        censor,
        seen,
        residual=policy in ("proposed", "static"),
        pairs=pairs,
    )
    return trace_drop(h, target, x, q)


def select(x, vault, perm, stop, policy="proposed"):
    """Use only training features and previously paid labels. Log each purchase before reveal."""
    x, perm = np.asarray(x, float), np.asarray(perm)
    n = len(x)
    require(
        x.shape == (62, 8)
        and np.isfinite(x).all()
        and perm.shape == (n,)
        and np.issubdtype(perm.dtype, np.integer)
        and np.array_equal(np.sort(perm), np.arange(n))
        and policy in POLICIES
        and isinstance(stop, (int, np.integer))
        and PREFIX <= stop <= n,
        "Invalid selection inputs",
    )
    design = np.column_stack((np.ones(n), x))
    pairs = _pairs(design)
    k = kernel(x)
    mass = np.full(n, 1 / n)
    paid = perm[:PREFIX].tolist()
    remaining = perm[PREFIX:].copy()
    seen = k[:, paid].max(axis=1)
    t, d = vault.query(paid)
    log = []
    while len(paid) < stop:
        coverage = gains(k, mass, seen, remaining)
        fallback = False
        if policy == "random":
            j = 0
        elif policy == "coverage":
            j = choose_first(coverage)
        elif policy == "diversity":
            j = choose_first(1 - seen[remaining])
        else:
            info = _information(design, pairs, paid, t, d, remaining, seen, policy)
            if policy == "logdet":
                score = info
                if info.max() <= TOL:
                    score, fallback = coverage, True
            else:
                score, fallback = combine(
                    coverage, info, "proposed" if policy == "product" else "sign_only"
                )
            j = choose_first(score)
        pick = int(remaining[j])
        log.append({"id": pick, "fallback": bool(fallback), "gain": float(coverage[j])})
        paid.append(pick)
        t, d = vault.query([pick])
        seen = np.maximum(seen, k[:, pick])
        remaining = np.delete(remaining, j)
    return np.asarray(paid), log
