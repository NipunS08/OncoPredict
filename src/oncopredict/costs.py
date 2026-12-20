"""Retrospective selection audit and a synthetic cost sensitivity on frozen orders."""

import hashlib
import json
from pathlib import Path

import numpy as np

from .acquisition import cover_sequence, kernel
from .benchmark import AREA, BUDGET, SPEC, permutation, predict_paid, sizes, split_indices
from .cohort import ROOT, load, require
from .report import ledger_audit, read
from .survival import concordance_counts, standardize, strict_pairs

POLICIES = ("random", "coverage", "diversity", "order")
FEATURE_ONLY = POLICIES[:2]
CHECKS = np.flatnonzero(AREA)
LEDGER = ROOT / "runs/adaptive.jsonl"


def affordable(costs, cap):
    """Longest prefix under an integer cap. No skipping, even for cheaper profiles."""
    costs = np.asarray(costs)
    require(costs.ndim == 1 and np.issubdtype(costs.dtype, np.integer), "Expected integer costs")
    require(np.all(costs > 0) and cap >= 0 and int(cap) == cap, "Invalid cost or cap")
    spent = np.cumsum(costs)
    n = int(np.searchsorted(spent, cap, side="right"))
    return n, int(cap - (spent[n - 1] if n else 0))


def composition(orders, n, grade, time, event):
    """Audit only. Outcomes here describe reviewed records after selection."""
    sets = {p: set(ids[:n]) for p, ids in orders.items()}
    require(n >= 2 and all(len(s) == n for s in sets.values()), "Invalid paid set")
    result = {}
    for policy, ids in orders.items():
        paid = ids[:n]
        pairs = len(strict_pairs(time[paid], event[paid])[0])
        row = {
            "reviews": n,
            "dysplasia": grade[paid].mean(),
            "censored": (~event[paid]).mean(),
            "pairs": pairs,
            "pair_fraction": pairs / (n * (n - 1) / 2),
        }
        for ref in FEATURE_ONLY:
            row[f"overlap_{ref}"] = len(sets[policy] & sets[ref]) / n
            row[f"match_{ref}"] = sets[policy] == sets[ref]
        result[policy] = row
    return result


def refit(order, costs, cap, x, xt, time, event):
    """Freeze a feature-only order, pay for the prefix, then access its labels."""
    n, left = affordable(costs[order], cap)
    require(n > 0, "No affordable first review")
    paid = order[:n]
    score, reason = predict_paid(x, xt, time[paid], event[paid], paid, SPEC["ridge"])
    return score, {
        "reviews": n,
        "cap": cap,
        "spent": cap - left,
        "unspent": left,
        "failed": bool(reason),
    }


def average(rows):
    return {k: float(np.mean([row[k] for row in rows])) for k in rows[0]}


def audit(data, orders, surcharge=1):
    # A zero surcharge makes the same code path a unit-cost replication test.
    composition_rows = {p: [[] for _ in CHECKS] for p in POLICIES}
    charges = {p: [[] for _ in CHECKS] for p in FEATURE_ONLY}
    shape = (len(SPEC["partitions"]), len(SPEC["starts"]), len(CHECKS), 2)
    counts = {p: np.zeros(shape) for p in FEATURE_ONLY}
    for r, seed in enumerate(SPEC["partitions"]):
        for fold, (train, test) in enumerate(split_indices(data.event, seed)):
            x, xt = standardize(data.features[train, :2], data.features[test, :2])
            grade, t, d = data.features[train, 2], data.time[train], data.event[train]
            require(np.isin(grade, (0, 1)).all(), "Missing or invalid grade")
            pairs = strict_pairs(data.time[test], data.event[test])
            costs = 1 + surcharge * grade.astype(int)
            caps = sizes(costs.sum())[CHECKS]
            similarity = kernel(x)
            pool = len(train)
            for s, start in enumerate(SPEC["starts"]):
                # The source ledgers contain global indices. Translate them to
                # training-pool positions before any selection or model fitting.
                local = {}
                for p in POLICIES:
                    ids = orders[seed, start, fold, p]
                    require(np.array_equal(np.sort(ids), train), "Order differs from training pool")
                    local[p] = np.searchsorted(train, ids)
                # Variable costs can stop between the original checkpoints.
                # Verify every position without training outcomes.
                perm = permutation(pool, seed, start, fold)
                cov = cover_sequence(similarity, perm, sizes(pool)[2], np.ones(pool) / pool, pool)
                require(np.array_equal(local["random"], perm), "Random sequence mismatch")
                require(np.array_equal(local["coverage"], cov), "Coverage sequence mismatch")
                for m, n in enumerate(sizes(len(train))[CHECKS]):
                    for p, row in composition(local, n, grade, t, d).items():
                        composition_rows[p][m].append(row)
                    for p in FEATURE_ONLY:
                        score, row = refit(local[p], costs, caps[m], x, xt, t, d)
                        charges[p][m].append(row)
                        counts[p][r, s, m] += concordance_counts(score, pairs)
    variable = {}
    for p, c in counts.items():
        require(np.all(c[..., 1] > 0), "No held-out pairs")
        curve = (c[..., 0] / c[..., 1]).mean(axis=(0, 1))
        variable[p] = {
            "budgets": [average(rows) for rows in charges[p]],
            "curve": curve.tolist(),
            "area": float(curve @ AREA[CHECKS]),
        }
    return {
        "percent": BUDGET[CHECKS].tolist(),
        "trajectories": len(charges["random"][0]),
        "surcharge": surcharge,
        "composition": {
            p: [average(rows) for rows in groups] for p, groups in composition_rows.items()
        },
        "variable": variable,
        "delta": variable["coverage"]["area"] - variable["random"]["area"],
    }


def markdown(result):
    lines = [
        "# Which records did each policy review?",
        "",
        (
            "Exploratory analysis of the GSE26549 baseline subset. Each row averages "
            f"{result['trajectories']} training trajectories at a fixed budget. The same people recur "
            "across partitions and starts. These averages describe selection within this cohort."
        ),
        "",
        "## Equal review counts",
        "",
        (
            "Dysplasia and censoring are shares of reviewed people. Remaining grades are hyperplasia. "
            "A pair is usable when the shorter observation ended in an event, with ties excluded. "
            "Yield divides usable pairs by all unordered pairs among the reviewed people. "
            "Overlap is the fraction of paid people shared with the reference. Match is the share "
            "of trajectories with identical paid sets, ignoring order. The shared initial reviews "
            "contribute to overlap. R denotes random and C denotes coverage."
        ),
        "",
        "| Budget | Policy | Reviews | Dysplasia | Censored | Pairs | Yield | Overlap R | Overlap C | Match R | Match C |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for i, percent in enumerate(result["percent"]):
        for p, rows in result["composition"].items():
            a = rows[i]
            lines.append(
                f"| {percent}% | {p} | {a['reviews']:.1f} | {a['dysplasia']:.1%} | {a['censored']:.1%} "
                f"| {a['pairs']:.1f} | {a['pair_fraction']:.1%} | {a['overlap_random']:.1%} "
                f"| {a['overlap_coverage']:.1%} | {a['match_random']:.1%} | {a['match_coverage']:.1%} |"
            )
    lines.extend(
        [
            "",
            "## Synthetic review costs",
            "",
            (
                "Assume grade is known before review. Charge one invented unit for hyperplasia and two "
                "for dysplasia, irrespective of follow-up. Round the specified percentage of each training "
                "pool’s total cost up to an integer, giving both policies the same cap. Use the original "
                "random and coverage orders through the last affordable consecutive record. Neither "
                "policy can skip an expensive next record or rerank by cost. The model sees only the "
                "two expression scores. A failed fit receives constant predictions."
            ),
            "",
            "| Budget | Policy | Mean cap | Spent | Left | Reviews | Failed fits | Held-out C |",
            "|---|---|---:|---:|---:|---:|---:|---:|",
        ]
    )
    for i, percent in enumerate(result["percent"]):
        for p, policy in result["variable"].items():
            a = policy["budgets"][i]
            lines.append(
                f"| {percent}% | {p} | {a['cap']:.2f} | {a['spent']:.2f} | {a['unspent']:.2f} "
                f"| {a['reviews']:.2f} | {a['failed']:.1%} | {policy['curve'][i]:.4f} |"
            )
    lines.extend(
        [
            "",
            (
                "Held-out concordance pools strict pairs across folds before averaging over partitions "
                "and starts. The coverage minus random difference with weights ¼, ½, ¼ was "
                f"**{result['delta']:+.4f}** under invented costs and **{result['unit_delta']:+.4f}** "
                "with one unit per review. The latter replay reproduced the original curves. "
                "No interval was estimated for this sensitivity. The cost assumption is arbitrary "
                "and cannot establish actual expenses, savings or clinical benefit."
            ),
            "",
            "See the [main analysis](RESULTS.md) for the primary estimand and uncertainty.",
            "",
        ]
    )
    return "\n".join(lines)


def main():
    data = load()
    adaptive = read("adaptive")
    require(adaptive["audit"] == data.audit, "Cohort differs from the adaptive run")
    ledger_audit(data, read("primary"), adaptive)
    orders = {}
    with LEDGER.open() as stream:
        for row in map(json.loads, stream):
            if row["policy"] in POLICIES:
                key = tuple(row[k] for k in ("partition", "start", "fold", "policy"))
                orders[key] = np.asarray(row["order"])
    unit = audit(data, orders, surcharge=0)
    for policy in FEATURE_ONLY:
        reference = np.asarray(adaptive["policies"][policy]["curve"])[CHECKS]
        actual = unit["variable"][policy]["curve"]
        require(np.allclose(actual, reference, atol=1e-12, rtol=0), "Unit-cost replay mismatch")
    result = audit(data, orders)
    result["unit_delta"] = unit["delta"]
    result["hashes"] = {
        path.name: hashlib.sha256(path.read_bytes()).hexdigest()
        for path in (LEDGER, Path(__file__), ROOT / "runs/adaptive.json")
    }
    (ROOT / "runs/costs.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    (ROOT / "reports").mkdir(exist_ok=True)
    (ROOT / "reports/costs.md").write_text(markdown(result))
    print("Synthetic cost contrast", round(result["delta"], 5))


if __name__ == "__main__":
    main()
