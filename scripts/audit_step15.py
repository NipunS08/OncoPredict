"""Recount the paired Step 15 validation from its two CSVs using the standard library."""

import csv
import math
from itertools import pairwise, product
from pathlib import Path
from statistics import fmean, stdev
from typing import NamedTuple

ROOT = Path(__file__).resolve().parents[1]
N = 800
SETTINGS = tuple(product(("base", "independent", "selective"), (0, 1), (0, 1)))
POLICIES = ("random", "static", "pooled", "individual", "blend")
BUDGETS = (25, 38, 50)
ORDER = ((4, "prefix"), (7, "prefix"), (13, "prefix"), *product(BUDGETS, POLICIES), (62, "full"))
CRITICAL = 2.7804792601100368  # Student t, df 799, quantile 1 - 0.05 / (2 * 9)
THRESHOLDS = {
    "pooled": 0.005,
    "static": 0.005,
    "random": 0.005,
    "individual": 0,
    "full": -0.010,
    "selective": 0,
    "joint": 0,
    "area": 0,
    "subgroup": -0.010,
}


def check(ok, detail):
    if not ok:
        raise ValueError(f"Step 15 audit failed for {detail}")


def close(a, b, detail):
    check(math.isclose(a, b, rel_tol=0, abs_tol=1e-10), f"{detail} ({a} vs {b})")


class Score(NamedTuple):
    events: int
    paid: int
    overlap: int
    truth: float
    observed: float
    parts: tuple


def read_row(rows, i, setting, budget, policy, sizes):
    r = next(rows, None)
    key = i, 1011700 + i, *setting, budget, policy
    check(
        r
        and (
            int(r["rep"]),
            int(r["seed"]),
            r["condition"],
            int(r["noise"]),
            int(r["rare"]),
            int(r["budget"]),
            r["policy"],
        )
        == key,
        key,
    )
    events, failed = int(r["events"]), int(r["failed"])
    check(0 <= events <= budget and failed == int(events < 3), f"{key} support")
    truth, observed = float(r["truth"]), float(r["observed"])
    pool, paid, k = (int(r[f"rare_{field}"]) for field in ("pool", "paid", "test"))
    fields = tuple(r[field] for field in ("rare_within", "common_within", "cross"))
    if setting[2]:
        check(sizes.setdefault(i, (pool, k)) == (pool, k), f"{key} shared subgroups")
        check(
            0 <= paid <= budget and 0 <= pool - paid <= 62 - budget and 2 <= k <= 1998,
            f"{key} subgroup counts",
        )
        parts = tuple(map(float, fields))
        m = 2000 - k
        wins = parts[0] * math.comb(k, 2) + parts[1] * math.comb(m, 2) + parts[2] * k * m
        close(wins / math.comb(2000, 2), truth, f"{key} pair partition")
    else:
        check(pool == paid == k == 0 and fields == ("",) * 3, f"{key} subgroup off")
        parts = ()
    for x in (truth, observed, *parts):
        check(0 <= x <= 1 and (not failed or x == 0.5), f"{key} concordance")
    a, overlap = r["mean_alpha"], r["overlap_pooled"]
    check((0 <= float(a) <= 1) if policy == "blend" else a == "", f"{key} blend")
    if budget in BUDGETS:
        overlap = int(overlap)
        n = budget - 13
        check(max(0, 2 * n - 49) <= overlap <= n, f"{key} common reviews")
        check(policy != "pooled" or overlap == n, f"{key} pooled self-overlap")
    else:
        check(overlap == "", f"{key} extra overlap")
        overlap = 0
    return Score(events, paid, overlap, truth, observed, parts)


def paths(cell, key):
    for p in POLICIES:
        path = [*ORDER[:3], *((n, p) for n in BUDGETS), (62, "full")]
        for prev, curr in pairwise(path):
            a, b = cell[prev], cell[curr]
            n = curr[0]
            step = n - prev[0]
            check(
                0 <= b.events - a.events <= step and 0 <= b.paid - a.paid <= step,
                f"{key} {curr} nested counts",
            )
            if n in BUDGETS:
                check(0 <= b.overlap - a.overlap <= 2 * step, f"{key} {curr} nested overlap")
                pooled = cell[n, "pooled"]
                different = n - 13 - b.overlap
                check(
                    max(abs(b.events - pooled.events), abs(b.paid - pooled.paid)) <= different,
                    f"{key} {curr} shared records",
                )
                if different == 0:
                    check(b == pooled, f"{key} {curr} identical selections")


def draw(rows, i):
    cells, sizes = {}, {}
    for setting in SETTINGS:
        condition, noise, rare = setting
        cell = cells[setting] = {(n, p): read_row(rows, i, setting, n, p, sizes) for n, p in ORDER}
        paths(cell, (i, setting))
        for (n, p), row in cell.items():
            if p in ("prefix", "random", "static", "full"):
                base = cells["base", noise, rare][n, p]
                check(row.events <= base.events and row.paid == base.paid, f"{i} shorter follow-up")
                if p != "static":
                    ref = cells[condition, 0, rare][n, p]
                    check(row[:2] == ref[:2], f"{i} noise-independent reviews")
    result = {}
    for p in ("pooled", "static", "individual", "random", "full"):
        n = 62 if p == "full" else 38
        result[p] = fmean(c[38, "blend"].truth - c[n, p].truth for c in cells.values())
    for name, switch in (("selective", 0), ("joint", 1)):
        c = cells["selective", switch, switch]
        result[name] = c[38, "blend"].truth - c[38, "individual"].truth
    result["subgroup"] = fmean(
        c[38, "blend"].parts[0] - c[38, "pooled"].parts[0]
        for (_, _, rare), c in cells.items()
        if rare
    )
    # Trapezoid weights are adjacent interval widths summed at each interior point.
    # Both endpoints cancel. The denominator is twice the budget span.
    result["area"] = fmean(
        sum(
            w * (c[n, "blend"].truth - c[n, "pooled"].truth)
            for n, w in zip(BUDGETS, (25, 25, 24), strict=True)
        )
        / 98
        for c in cells.values()
    )
    return result


def audit(root=ROOT):
    folder = root / "reports"
    with (folder / "step15_results.csv").open(newline="") as f:
        rows = csv.DictReader(f)
        draws = [draw(rows, i) for i in range(1, N + 1)]
        check(next(rows, None) is None, "extra score rows")
    pending = dict(THRESHOLDS)
    with (folder / "step15_contrasts.csv").open(newline="") as f:
        for r in csv.DictReader(f):
            name = r["contrast"]
            check(name in pending, f"unknown or repeated contrast {name}")
            cutoff = pending.pop(name)
            x = [d[name] for d in draws]
            mean, sd = fmean(x), stdev(x)
            se = sd / math.sqrt(N)
            low, high = mean - CRITICAL * se, mean + CRITICAL * se
            for field, value in zip(
                ("threshold", "mean", "sd", "se", "low", "high"),
                (cutoff, mean, sd, se, low, high),
                strict=True,
            ):
                close(float(r[field]), value, f"{name} {field}")
            verdict = "above" if low > cutoff else "below" if high < cutoff else "unclear"
            check(r["verdict"] == verdict, f"{name} verdict")
    check(not pending, f"missing contrasts {list(pending)}")


if __name__ == "__main__":
    audit()
    print("Checked 182,400 scores, 91,200 subgroup partitions and nine simultaneous contrasts.")
