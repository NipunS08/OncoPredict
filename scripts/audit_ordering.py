"""Recount paired Step 8 comparisons from row-level files without the study package."""

import csv
import json
from itertools import product
from pathlib import Path
from statistics import fmean, stdev

from recount_study import (
    FOLDS,
    PARTITIONS,
    SOURCE_SHA256,
    STARTS,
    baseline,
    check,
    count_pairs,
    digest,
    same,
)

ROOT = Path(__file__).resolve().parents[1]
RUN = ROOT / "runs/ordering"
POLICIES = (
    "random",
    "coverage",
    "diversity",
    "order",
    "proposed",
    "sign_only",
    "no_censor",
    "no_entropy",
    "uniform",
    "entropy_mix",
    "logdet",
    "logdet_mix",
)


def compare(deltas, entry, prefix):
    # Fixed two-sided 95% Student critical value for 400 independent replicates.
    check(len(deltas) == 400, "Wrong replication count")
    mean = fmean(deltas)
    sd = stdev(deltas)
    margin = 1.965927295921 * sd / 20
    for field, value in zip(
        ("mean", "sd", "mcse", "lo95", "hi95", "below_minus_002"),
        (mean, sd, sd / 20, mean - margin, mean + margin, sum(d < -0.020 for d in deltas)),
    ):
        same(float(entry[f"{prefix}_{field}"]), value, prefix + " " + field)


def recount_simulations():
    published = {}
    with (ROOT / "reports/ordering_results.csv").open() as f:
        for r in csv.DictReader(f):
            key = (r["setting"], r["policy"])
            check(key not in published, "Duplicate table row")
            published[key] = r
    for setting in (
        "heavy",
        "null",
        "linear",
        "strong",
        "selective",
        "rare",
        "crossing",
        "enriched",
        "shift",
    ):
        rows = []
        for start in range(0, 400, 10):
            batch = json.loads((RUN / "generated" / f"{setting}-{start:03}.json").read_text())
            check(len(batch) == 10, "Incomplete block")
            for k, r in enumerate(batch, start):
                check(r["setting"] == setting and r["rep"] == k, "Unpaired ledger")
                rows.append(r)
        for p in POLICIES:
            entry = published.pop((setting, p))
            check(int(entry["replicates"]) == len(rows), "CSV replicate count")
            candidate, method, area, full = [], [], [], []
            for r in rows:
                a, b = (r["policies"][q]["c"] for q in ("proposed", p))
                candidate.append(a[1])
                method.append(b[1])
                x, y, z = (left - right for left, right in zip(a, b, strict=True))
                area.append(((x + y) / 2 + (y + z) / 2) / 2)
                full.append(r["full"])
            same(float(entry["mean_c60"]), fmean(method), "C60")
            same(float(entry["mean_full"]), fmean(full), "Full")
            compare([a - b for a, b in zip(candidate, method)], entry, "candidate_minus_method_60")
            compare(area, entry, "candidate_minus_method_area")
            compare([a - b for a, b in zip(method, full)], entry, "method_60_minus_full")
    check(not published, "Extra simulation results")


def recount_source():
    path = ROOT / "data/raw/GSE26549_series_matrix.txt.gz"
    check(digest(path) == SOURCE_SHA256, "Study file digest")
    labels, n, events = baseline(path)
    check((len(labels), sum(e for _, e in labels), n, events) == (62, 21, 86, 35), "Input counts")
    rows = json.loads((RUN / "source.json").read_text())["rows"]
    expected = json.loads((RUN / "summary.json").read_text())["source"]
    by_split = {(r["partition"], r["start"], r["fold"]): r for r in rows}
    check(len(rows) == len(by_split) == 150, "Missing source trajectories")
    curves, changes = [], []
    for partition in PARTITIONS:
        comparisons = []
        for start in STARTS:
            held_out = []
            credit = [0] * 37
            total = 0
            for fold in FOLDS:
                r = by_split[partition, start, fold]
                train, test = r["train"], r["test"]
                check(sorted(train + test) == list(range(62)), "Participant overlap")
                held_out.extend(test)
                check(len(r["scores"]) == 37, "Output width")
                wins, pairs = count_pairs(labels, test, r["scores"])
                credit = [x + y for x, y in zip(credit, wins, strict=True)]
                total += pairs
                for p, k in product(POLICIES, range(3)):
                    paid = ((40 + 20 * k) * len(train) + 99) // 100
                    m = r["policies"][p]
                    order = m["order"][:paid]
                    check(
                        len(set(order)) == paid and set(order) <= set(range(len(train))),
                        "Review cost",
                    )
                    check(
                        m["events"][k] == sum(labels[train[i]][1] for i in order), "Paid outcomes"
                    )
            check(
                sorted(held_out) == list(range(62)) and total > 0, "Missing held-out participants"
            )
            curves.append([v / (2 * total) for v in credit])
            proposed, coverage = (3 * POLICIES.index(p) + 1 for p in ("proposed", "coverage"))
            comparisons.append((credit[proposed] - credit[coverage]) / (2 * total))
        changes.append(fmean(comparisons))
    avg = [fmean(column) for column in zip(*curves, strict=True)]
    for k, p in enumerate(POLICIES):
        same(avg[3 * k : 3 * k + 3], expected["methods"][p]["curve"], "Source curve " + p)
    same(avg[-1], expected["full"], "Source full")
    same(changes, expected["shift"], "Partition contrasts")


if __name__ == "__main__":
    recount_simulations()
    recount_source()
    print(
        "Recount matched 324 simulation contrasts and 37 source scores, including all ten partition differences."
    )
