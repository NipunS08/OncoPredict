"""Independently recount the feature-only comparison, using the standard library."""

import csv
import json
import math
from itertools import pairwise
from pathlib import Path
from statistics import fmean, stdev

ROOT = Path(__file__).resolve().parents[1]
BUDGETS = (5, 10, 20, 40, 60, 80, 100)
ARMS = (
    "masked",
    "random_encoder",
    "pca",
    "ridge",
    "scratch",
    "supervised",
    "source_only",
    "ridge_source",
)
WORLDS = ("linear", "nonlinear", "null")


def check(ok, message):
    if not ok:
        raise ValueError(f"Synthetic-budget audit failed for {message}")


def close(x, y):
    check(math.isclose(x, y, rel_tol=0, abs_tol=1e-10), f"{x} vs {y}")


def contrast(values, summary):
    check(len(values) == 100, "paired sample size")
    mean = fmean(values)
    sd = stdev(values)
    se = sd / 10
    half = 1.984216951509 * se
    for field, v in (("mean", mean), ("sd", sd), ("se", se)):
        close(summary[field], v)
    close(summary["interval"][0], mean - half)
    close(summary["interval"][1], mean + half)
    check(
        summary["wins"] == sum(v > 0 for v in values)
        and summary["losses"] == sum(v < 0 for v in values),
        "wins and losses",
    )


def audit(root=ROOT):
    run = root / "runs/pretraining"
    summary = json.loads((run / "summary.json").read_text())["worlds"]
    check(
        (root / "reports/pretraining_results.csv").read_bytes()
        == (run / "results.csv").read_bytes(),
        "published CSV",
    )
    records = {}
    with (run / "results.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            w, i, b = row["world"], int(row["rep"]), int(row["budget"])
            check(
                w in WORLDS and 0 <= i <= 100 and b in BUDGETS and (w, i, b) not in records,
                "row key",
            )
            check(int(row["seed"]) == (941700 + i if i else 931701), "seed")
            n, events, ok = map(int, (row["paid"], row["events"], row["supported"]))
            check(
                n == math.ceil(62 * b / 100) and 0 <= events <= n and ok in (0, 1), "review budget"
            )
            check(not ok or events >= 3, "event support")
            scores = {p: float(row[p]) for p in ARMS}
            check(all(0 <= c <= 1 for c in scores.values()), "concordance range")
            if not ok:
                check(all(scores[p] == 0.5 for p in ARMS[:5]), "constant-score fallback")
                close(scores["supervised"], scores["source_only"])
            records[w, i, b] = {**scores, "supported": ok, "events": events}
    check(len(records) == 2121, "complete crossed study")
    for w in WORLDS:
        for i in range(101):
            subsets = [records[w, i, b] for b in BUDGETS]
            for c in ("events", "supported"):
                seq = [v[c] for v in subsets]
                check(seq == sorted(seq), "nested reviews")
            for p in ARMS[-2:]:
                check(len({v[p] for v in subsets}) == 1, "fixed source-only score")
        for b in BUDGETS:
            rows = [records[w, i, b] for i in range(1, 101)]
            expected = summary[w]["budgets"][str(b)]
            check(expected["supported"] == sum(v["supported"] for v in rows), "support count")
            for p in ARMS:
                close(fmean(v[p] for v in rows), expected["means"][p])
        primary = []
        area = []
        for i in range(1, 101):
            row = records[w, i, 100]
            primary.append(row["masked"] - row["random_encoder"])
            differences = [
                records[w, i, b]["masked"] - records[w, i, b]["pca"] for b in BUDGETS[2:]
            ]
            area.append(fmean((a + b) / 2 for a, b in pairwise(differences)))
        contrast(primary, summary[w]["primary"])
        contrast(area, summary[w]["area"])


if __name__ == "__main__":
    audit()
    print("Matched 2,121 rows, 168 budget means, 21 support counts and six paired comparisons.")
