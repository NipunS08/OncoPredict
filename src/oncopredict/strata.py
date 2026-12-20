"""Exploratory grade-balanced review and blocked outcome reassignment controls."""

import hashlib
import json
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from .acquisition import Vault, kernel
from .benchmark import AREA, BUDGET, SPEC, fingerprint, permutation, replay, sizes, split_indices
from .cohort import ROOT, load, require
from .resampling import full_signal
from .survival import concordance_counts, standardize, strict_pairs

POLICIES = ("random", "grade_random", "coverage", "grade_coverage")
DRAWS = 999


def grade_order(grade, perm, prefix):
    """Choose the largest next-step proportional deficit, ties in permutation order."""
    n = len(grade)
    require(0 <= prefix <= n and np.array_equal(np.sort(perm), np.arange(n)), "Invalid order")
    _, group, counts = np.unique(grade, return_inverse=True, return_counts=True)
    out = perm.copy()
    paid = np.bincount(group[out[:prefix]], minlength=len(counts))
    for i in range(prefix, n):
        # Integer numerators avoid rounding differences between otherwise tied grades.
        deficit = (i + 1) * counts - n * paid
        best = i + np.argmax(deficit[group[out[i:]]])
        pick = out[best]
        out[i + 1 : best + 1] = out[i:best].copy()
        out[i] = pick
        paid[group[pick]] += 1
    return out


def review_control(x, t, d, grade):
    curves = []
    failures = np.zeros((len(POLICIES), len(BUDGET)), int)
    trajectories = 0
    for seed in SPEC["partitions"]:
        counts = np.zeros((len(SPEC["starts"]), len(POLICIES), len(BUDGET), 2))
        for fold, (tr, te) in enumerate(split_indices(d, seed)):
            a, b = standardize(x[tr], x[te])
            k = kernel(a)
            prefix = sizes(len(tr))[2]
            pairs = strict_pairs(t[te], d[te])
            for s, start in enumerate(SPEC["starts"]):
                trajectories += 1
                perm = permutation(len(tr), seed, start, fold)
                stratified = grade_order(grade[tr], perm, prefix)
                shared = None
                for j, policy in enumerate(POLICIES):
                    balanced = policy == "grade_random"
                    scores, ledger, order = replay(
                        "random" if balanced else policy,
                        a,
                        b,
                        k,
                        grade[tr],
                        Vault(t[tr], d[tr]),
                        stratified if balanced else perm,
                        np.random.default_rng([seed, start, fold, 738]),
                        SPEC["ridge"],
                    )
                    require(np.array_equal(np.sort(order), np.arange(len(tr))), "Invalid review")
                    require(np.array_equal(order[:prefix], perm[:prefix]), "Prefix mismatch")
                    boundaries = scores[[0, 1, 2, -1]]
                    if shared is None:
                        shared = boundaries
                    require(
                        np.allclose(shared, boundaries, rtol=0, atol=1e-12), "Boundary mismatch"
                    )
                    for m, score in enumerate(scores):
                        counts[s, j, m] += concordance_counts(score, pairs)
                        failures[j, m] += bool(ledger[m]["fit_failure"])
        require((counts[..., 1] > 0).all(), "No comparable pairs")
        curves.extend(counts[..., 0] / counts[..., 1])
    avg = np.mean(curves, axis=0)
    return {
        p: {
            "area": float(avg[i] @ AREA),
            "curve": avg[i].tolist(),
            "failures": failures[i].tolist(),
            "trajectories": trajectories,
        }
        for i, p in enumerate(POLICIES)
    }


def blocks(grade, arm):
    """Joint strata are fixed before any reassignment."""
    require(len(grade) == len(arm) and len(grade) > 0, "Invalid strata")
    indices = {}
    for i, pair in enumerate(zip(grade, arm)):
        indices.setdefault(pair, []).append(i)
    return [np.asarray(v) for _, v in sorted(indices.items())]


def within(indices, i):
    rng = np.random.default_rng([SPEC["permutation_seed"], i, 1])
    order = np.arange(sum(map(len, indices)))
    for group in indices:
        order[group] = rng.permutation(group)
    return order


def analyse():
    data = load()
    x, t, d = data.features[:, :2], data.time, data.event
    grade = data.features[:, 2]
    require(np.isfinite(grade).all() and all(str(a).strip() for a in data.arm), "Missing stratum")
    groups = blocks(grade, data.arm)
    review = review_control(x, t, d, grade)
    observed = full_signal(x, t, d)
    require(abs(observed - review["random"]["curve"][-1]) < 1e-12, "Full-budget mismatch")
    null = []
    for i in range(DRAWS):
        idx = within(groups, i)
        null.append(full_signal(x, t[idx], d[idx]))
    return {
        "hashes": fingerprint(),
        "module_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "resampling_sha256": hashlib.sha256(
            Path(__file__).with_name("resampling.py").read_bytes()
        ).hexdigest(),
        "review": review,
        "budgets": BUDGET.tolist(),
        "observed": observed,
        "stratum_sizes": sorted(map(len, groups)),
        "null": null,
        "mean": float(np.mean(null)),
        "range_95": np.quantile(null, [0.025, 0.975]).tolist(),
        "at_least_observed": sum(v >= observed for v in null),
    }


def report(result):
    review = result["review"]
    rows = []
    for p in POLICIES:
        c = review[p]["curve"]
        failures = sum(review[p]["failures"][3:6])
        rows.append(
            f"| {p.replace('_', ' ')} | {c[3]:.4f} | {c[4]:.4f} | {c[5]:.4f} | {review[p]['area']:.4f} | {failures} |"
        )
    low, high = result["range_95"]
    return f"""# Grade and treatment controls

## Grade-stratified random review

The stratified random policy differed from ordinary random review by **{review["grade_random"]["area"] - review["random"]["area"]:+.4f}**. Grade-weighted coverage differed from stratified random review by **{review["grade_coverage"]["area"] - review["grade_random"]["area"]:+.4f}**. These exploratory estimates share participants with the [main study](RESULTS.md).

| Policy | C at 40% | C at 60% | C at 80% | Weighted mean C | Failed fits across three budgets |
|---|---:|---:|---:|---:|---:|
{chr(10).join(rows)}

All policies share the first nine randomly ordered reviews per training fold, with baseline histology assumed available beforehand at no extra cost. For review number k, the stratified random policy prioritizes the grade with the largest deficit, k times its training fraction minus the number already reviewed in that grade. The first remaining person in the common random permutation breaks ties within and across grades. Grade-weighted coverage instead balances overall molecular representation with equal weight per grade. Its target differs from proportional allocation, so their contrast combines allocation and selection differences.

The same two molecular features, event-averaged ridge Cox model, ten three-fold partitions and five starts give {review["random"]["trajectories"]} trajectories per policy. Constant predictions remain in failed fits. We pool strict concordance counts across folds within each partition and start, average the resulting scores and combine the checkpoints using weights ¼, ½ and ¼. The same patients recur throughout.

## Full-review signal under restricted shuffling

The observed full-review C was **{result["observed"]:.4f}**. Of {len(result["null"])} reassignments, **{result["at_least_observed"]}** matched or exceeded that score. The shuffled mean was {result["mean"]:.4f} and the middle 95% of shuffled scores fell between {low:.4f} and {high:.4f}.

Each reassignment moves follow-up duration and event indicator together within a joint baseline histology and treatment-arm group. The {len(result["stratum_sizes"])} group sizes were {", ".join(map(str, result["stratum_sizes"]))}. Expression profiles and group memberships stay fixed. Each reassignment rebuilds the event-balanced partitions, training-only scaling and full-budget fits. Initial review orders have no effect at full review.

The reference distribution assumes exchangeability of the paired records within each group under the null. Other prognostic factors, selective observation or processing differences may violate this assumption. Small groups restrict the possible assignments. The displayed range describes simulated scores. It provides no confidence interval for clinical performance. This check addresses full-review ranking only and cannot establish a benefit of choosing particular reviews.

Run `PYTHONPATH=src .venv/bin/python -m oncopredict.strata` from the project root. [Run output](../runs/strata.json) records the draws and curves. Each shuffle uses the protocol permutation seed, its zero-based draw index and stream identifier 1.
"""


def main():
    with threadpool_limits(limits=1):
        result = analyse()
    for directory in ("runs", "reports"):
        (ROOT / directory).mkdir(exist_ok=True)
    (ROOT / "runs/strata.json").write_text(json.dumps(result, allow_nan=False, indent=2) + "\n")
    (ROOT / "reports/strata.md").write_text(report(result))
    print("Saved runs/strata.json and reports/strata.md")


if __name__ == "__main__":
    main()
