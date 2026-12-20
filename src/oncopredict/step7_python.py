"""Full Python retry using the benchmark's original optimizer and Step 7 tie rule."""

import numpy as np

from .acquisition import cover_sequence, gains, kernel
from .benchmark import SPEC, permutation, sizes, split_indices
from .cohort import require
from .survival import concordance_counts, fit, standardize, strict_pairs


def stable_coverage(k, order, initial, weights, stop):
    paid = order[:initial].tolist()
    remaining = list(order[initial:])
    seen = k[:, paid].max(axis=1)
    while len(paid) < stop:
        scores = gains(k, weights, seen, remaining)
        first = int(np.flatnonzero(scores.max() - scores <= 1e-12)[0])
        pick = remaining.pop(first)
        seen = np.maximum(seen, k[:, pick])
        paid.append(pick)
    return np.asarray(paid)


def reference_estimate(x, t, d, w, strict=False):
    """Recompute an entire draw when undamped native Newton steps have not converged.

    survival.fit uses BFGS if its original 20 Newton steps do not converge.
    Unresolved numerical failure is always fatal.
    """
    curves = []
    failures = np.zeros(7, dtype=int)
    selector = cover_sequence if strict else stable_coverage
    for seed in SPEC["partitions"]:
        wins = np.zeros(7)
        total = 0
        for fold, (train, test) in enumerate(split_indices(d, seed)):
            weights = w[train]
            a, b = standardize(x[train], x[test], weights)
            k = kernel(a)
            pairs = strict_pairs(t[test], d[test], w[test])
            total += pairs[2].sum()
            ns = sizes(len(train))
            for start in SPEC["starts"]:
                perm = permutation(len(train), seed, start, fold)
                coverage = selector(k, perm, ns[2], weights / weights.sum(), ns[5])
                paid = [np.arange(len(train))]
                paid.extend(order[:n] for order in (perm, coverage) for n in ns[3:6])
                for j, ids in enumerate(paid):
                    keep = np.sort(ids)
                    idx = train[keep]
                    model = fit(a[keep], t[idx], d[idx], SPEC["ridge"], weights[keep])
                    require(model.reason != "numerical_failure", "Python optimizer failed")
                    failures[j] += int(bool(model.reason))
                    wins[j] += concordance_counts(model.predict(b), pairs)[0]
        if total == 0:
            return None
        curves.append(wins / (total * len(SPEC["starts"])))
    c = np.mean(curves, axis=0)
    return {
        "full": float(c[0]),
        "random": c[1:4].tolist(),
        "coverage": c[4:].tolist(),
        "fit_fallbacks": failures.tolist(),
    }
