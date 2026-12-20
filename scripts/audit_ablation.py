"""Recount Step 13 from the published CSVs with a permutation-based attribution."""

import csv
import math
from itertools import permutations, product
from pathlib import Path
from statistics import fmean, stdev

ROOT = Path(__file__).resolve().parents[1]
N = 800
CASES = ("base", "independent", "selective")
FACTORS = ("candidate", "precision", "margin", "pair")
POLICIES = tuple(f"{i:04b}" for i in range(16)) + (
    "pooled",
    "plain_static",
    "plain_adaptive",
    "random",
    "full",
)
CRITICAL = 2.9440547994593556  # Student t, df 799, quantile 1 - 0.05 / (2 * 15)


def check(ok, detail):
    if not ok:
        raise ValueError(f"Step 13 audit failed for {detail}")


def close(a, b, detail):
    check(math.isclose(a, b, rel_tol=0, abs_tol=1e-10), f"{detail} ({a} vs {b})")


def attribution(scores):
    """Walk every possible order of adding the four components to the static rule."""
    gains = {name: [] for name in FACTORS}
    for order in permutations(range(4)):
        bits = ["0"] * 4
        previous = scores["0000"]
        for j in order:
            bits[j] = "1"
            current = scores["".join(bits)]
            gains[FACTORS[j]].append(current - previous)
            previous = current
    result = {name: fmean(steps) for name, steps in gains.items()}
    total = scores["1111"] - scores["0000"]
    close(math.fsum(result.values()), total, "sum of contributions")
    return {"total": total, **result}


def read_case(rows, i, condition):
    key = i, condition
    scores, events, overlap = {}, {}, {}
    for p in POLICIES:
        r = next(rows, None)
        check(r and (int(r["rep"]), r["condition"], r["policy"]) == (i, condition, p), f"{key} {p}")
        n = 62 if p == "full" else 38
        check(int(r["seed"]) == 981700 + i and int(r["budget"]) == n, f"{key} pairing")
        events[p] = int(r["events"])
        check(0 <= events[p] <= n and int(r["failed"]) == int(events[p] < 3), f"{key} support")
        scores[p] = float(r["truth"])
        obs = float(r["observed"])
        check(0 <= scores[p] <= 1 and 0 <= obs <= 1, f"{key} scores")
        if events[p] < 3:
            check(scores[p] == obs == 0.5, f"{key} unsupported ranking")
        fallback = int(r["fallback"])
        check(0 <= fallback <= (0 if p in ("random", "full") else 25), f"{key} fallback")
        a, b = r["overlap_static"], r["overlap_adaptive"]
        if p == "full":
            check(a == b == "", f"{key} full overlap")
        else:
            overlap[p] = (int(a), int(b))
    # Each new set contains 25 of 49 possible rows. Overlaps determine set distances.
    common = overlap["0000"][1]
    check(
        overlap["0000"] == (25, common) and overlap["1111"] == (common, 25),
        f"{key} reference overlaps",
    )
    for p, (a, b) in overlap.items():
        check(
            1 <= a <= 25 and 1 <= b <= 25 and abs(a - b) <= 25 - common <= 50 - a - b,
            f"{key} overlaps",
        )
        check(0 <= events["full"] - events[p] <= 24, f"{key} paid events")
        for other, k in (("0000", a), ("1111", b)):
            check(abs(events[p] - events[other]) <= 25 - k, f"{key} shared outcomes")
            if k == 25:
                close(scores[p], scores[other], f"{key} identical selections")
    return attribution(scores), events, overlap


def contrast(r, x):
    mean, sd = fmean(x), stdev(x)
    se = sd / math.sqrt(N)
    lo, hi = mean - CRITICAL * se, mean + CRITICAL * se
    key = r["condition"], r["contrast"]
    for field, value in zip(
        ("mean", "sd", "se", "low", "high"), (mean, sd, se, lo, hi), strict=True
    ):
        close(float(r[field]), value, f"{key} {field}")
    verdict = "positive" if lo > 0 else "negative" if hi < 0 else "unclear"
    check(r["verdict"] == verdict, f"{key} verdict")


def audit(root=ROOT):
    folder = root / "reports"
    pending = {k: [] for k in product(CASES, ("total", *FACTORS))}
    with (folder / "ablation_results.csv").open(newline="") as f:
        rows = csv.DictReader(f)
        for i in range(1, N + 1):
            for condition in CASES:
                effects, events, overlap = read_case(rows, i, condition)
                for name, value in effects.items():
                    pending[condition, name].append(value)
                if condition == "base":
                    base, original = events, overlap
                else:
                    for p in ("0000", "plain_static", "random", "full"):
                        check(events[p] <= base[p], f"{i} shorter follow-up")
                        if p != "full":
                            check(overlap[p][0] == original[p][0], f"{i} fixed static selections")
        check(next(rows, None) is None, "extra score rows")
    with (folder / "ablation_contrasts.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            key = row["condition"], row["contrast"]
            check(key in pending, f"unexpected or repeated contrast {key}")
            contrast(row, pending.pop(key))
    check(not pending, f"missing contrasts {list(pending)}")


if __name__ == "__main__":
    audit()
    print("Matched 50,400 scores, 2,400 Shapley decompositions and 15 simultaneous decisions.")
