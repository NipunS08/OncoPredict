"""Independently recount Step 18 from the two exported CSVs using only the standard library."""

import csv
import math
from itertools import pairwise, product
from pathlib import Path
from statistics import fmean, stdev
from typing import NamedTuple

ROOT = Path(__file__).resolve().parents[1]
N = 400
SETTINGS = tuple(product(("base", "independent", "selective"), (0, 1), (0, 1)))
POLICIES = ("random", "static", "pooled")
ACTIVE = (25, 38, 50)
ORDER = ((4, "prefix"), (7, "prefix"), (13, "prefix"), *product(ACTIVE, POLICIES), (62, "full"))
MODELS = ("cox", "pair", "balanced", "neural_cox", "neural_rank")
HEADER = (
    [
        "rep",
        "seed",
        "condition",
        "noise",
        "rare",
        "budget",
        "policy",
        "events",
        "pairs",
        "anchors",
        "failed",
    ]
    + list(MODELS)
    + ["observed_" + name for name in MODELS]
)
SUMMARY = ["contrast", "threshold", "mean", "sd", "se", "low", "high", "verdict"]
CRITICAL = 2.8537757793824468  # Student t, df 399, quantile 1 - 0.05 / (2 * 11)
TARGETS = {
    "primary": 0.005,
    "uniform": 0,
    "neural": 0,
    "capacity": 0,
    "neural_vs_cox": 0.005,
    "area": 0,
    "random": 0.005,
    "full": -0.010,
    "pooled": 0.005,
    "interaction": 0,
    "full_cox": -0.010,
}


def check(ok, detail):
    if not ok:
        raise ValueError(f"Step 18 audit failed for {detail}")


class Fit(NamedTuple):
    events: int
    pairs: int
    anchors: int
    cox: float
    pair: float
    balanced: float
    neural_cox: float
    neural_rank: float


def read_fit(rows, rep, setting, budget, policy):
    key = (rep, 1021700 + rep, *setting, budget, policy)
    row = next(rows, [])
    check(len(row) == len(HEADER) and row[:7] == list(map(str, key)), key)
    events, pairs, anchors, failed = map(int, row[7:11])
    check(0 <= anchors <= events <= budget and anchors < budget, f"{key} event counts")
    # Each anchor has >= 1 later comparator. The first k positions have the
    # largest possible total, (n-1) + (n-2) + ... + (n-k), even with time ties.
    check(anchors <= pairs <= anchors * (2 * budget - anchors - 1) // 2, f"{key} pairs")
    check(failed == int(events < 3 or pairs == 0), f"{key} support")
    scores = tuple(map(float, row[11:]))
    check(all(0 <= s <= 1 and (not failed or s == 0.5) for s in scores), f"{key} scores")
    return Fit(events, pairs, anchors, *scores[:5])


def path(policy):
    return (*ORDER[:3], *((b, policy) for b in ACTIVE), ORDER[-1])


def check_nested(cell, key):
    for policy in POLICIES:
        for prev, curr in pairwise(path(policy)):
            a, b = cell[prev], cell[curr]
            max_new = math.comb(curr[0], 2) - math.comb(prev[0], 2)
            check(
                0 <= b.events - a.events <= curr[0] - prev[0]
                and 0 <= b.anchors - a.anchors <= b.pairs - a.pairs <= max_new,
                f"{key} {policy} nested counts at {curr[0]}",
            )


def differences(cell):
    """Use only complete simulated times. Shared budgets can have nonzero model differences."""
    s, r, p, full = (cell[38, "static"], cell[38, "random"], cell[38, "pooled"], cell[62, "full"])
    primary = s.balanced - s.cox
    curve = [(k[0], cell[k].balanced - cell[k].cox) for k in path("static")]
    integral = math.fsum((y + z) * (b - a) / 2 for (a, y), (b, z) in pairwise(curve))
    return {
        "primary": primary,
        "uniform": s.balanced - s.pair,
        "neural": s.neural_rank - s.neural_cox,
        "capacity": s.neural_rank - s.balanced,
        "neural_vs_cox": s.neural_rank - s.cox,
        "area": integral / 58,
        "random": s.balanced - r.balanced,
        "full": s.balanced - full.balanced,
        "pooled": p.balanced - p.cox,
        "interaction": primary - (r.balanced - r.cox),
        "full_cox": s.balanced - full.cox,
    }


def draw(rows, rep):
    cells, paired = {}, []
    for setting in SETTINGS:
        followup, noise, rare = setting
        cell = cells[setting] = {(n, p): read_fit(rows, rep, setting, n, p) for n, p in ORDER}
        check_nested(cell, (rep, setting))
        for key, fit in cell.items():
            # Identical reviewed subjects: shortening follow-up cannot create
            # observed pairs, and changing only measurements cannot change times.
            if key[1] != "pooled":
                base = cells["base", noise, rare][key]
                check(
                    all(x <= y for x, y in zip(fit[:3], base[:3], strict=True)),
                    f"{rep} {setting} {key} shortened follow-up",
                )
                if key[1] != "static":
                    check(
                        fit[:3] == cells[followup, 0, rare][key][:3],
                        f"{rep} {setting} {key} noise-independent support",
                    )
        paired.append(differences(cell))
    return {name: fmean(row[name] for row in paired) for name in TARGETS}


def check_summary(rows, draws):
    pending = dict(TARGETS)
    for row in rows:
        check(len(row) == len(SUMMARY), "malformed contrast")
        name = row[0]
        check(name in pending, f"unknown or repeated contrast {name}")
        target = pending.pop(name)
        values = [d[name] for d in draws]
        mean, sd = fmean(values), stdev(values)
        se = sd / math.sqrt(N)
        low, high = mean - CRITICAL * se, mean + CRITICAL * se
        for field, raw, expected in zip(
            SUMMARY[1:-1], row[1:-1], (target, mean, sd, se, low, high), strict=True
        ):
            check(math.isclose(float(raw), expected, rel_tol=0, abs_tol=1e-12), f"{name} {field}")
        verdict = "above" if low > target else "below" if high < target else "unclear"
        check(row[-1] == verdict, f"{name} decision")
    check(not pending, f"missing contrasts {list(pending)}")


def audit(root=ROOT):
    folder = root / "reports"
    with (folder / "ranking_results.csv").open(newline="", encoding="utf-8") as stream:
        rows = csv.reader(stream, strict=True)
        check(next(rows, None) == HEADER, "score header")
        draws = [draw(rows, rep) for rep in range(1, N + 1)]
        check(next(rows, None) is None, "extra score rows")
    with (folder / "ranking_contrasts.csv").open(newline="", encoding="utf-8") as stream:
        rows = csv.reader(stream, strict=True)
        check(next(rows, None) == SUMMARY, "contrast header")
        check_summary(rows, draws)


if __name__ == "__main__":
    audit()
    print("Checked 62,400 reviewed subsets, 624,000 scores and 11 simultaneous comparisons.")
