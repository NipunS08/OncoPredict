"""Recount paired active-learning comparisons with only the Python standard library."""

import csv
import json
import math
from pathlib import Path
from statistics import fmean, stdev

ROOT = Path(__file__).resolve().parents[1]
POLICIES = {
    "random",
    "coverage",
    "diversity",
    "logdet",
    "sign_only",
    "product",
    "proposed",
    "static",
}
SETTINGS = {
    f"{rep}/{world}": 400 if (rep, world) == ("pca", "nonlinear") else 100
    for rep in ("pca", "masked")
    for world in ("nonlinear", "linear", "null")
}
CRITICAL = {400: 1.965927295921, 100: 1.984216951509}


def check(ok, detail):
    if not ok:
        raise ValueError(f"Step 11 audit failed for {detail}")


def contrast(values, expected, name):
    mean, sd = fmean(values), stdev(values)
    se = sd / math.sqrt(len(values))
    radius = CRITICAL[len(values)] * se
    check(len(expected["interval"]) == 2, f"{name} interval size")
    actual = [mean, sd, se, mean - radius, mean + radius]
    saved = [expected["mean"], expected["sd"], expected["se"], *expected["interval"]]
    for a, b in zip(actual, saved, strict=True):
        check(math.isclose(a, b, rel_tol=0, abs_tol=1e-10), f"{name} ({a} vs {b})")
    check(sum(v < -0.020 for v in values) == expected["losses"], f"{name} loss count")


def audit(root=ROOT):
    run = root / "runs/step11"
    table = run / "results.csv"
    check(table.read_bytes() == (root / "reports/step11_results.csv").read_bytes(), "report CSV")
    summary = json.loads((run / "summary.json").read_text())["settings"]
    check(summary.keys() == SETTINGS.keys(), "settings")

    groups = {}
    full = {}
    with table.open(newline="") as stream:
        rows = csv.DictReader(stream)
        check(rows.fieldnames and len(set(rows.fieldnames)) == len(rows.fieldnames), "CSV header")
        for row in rows:
            setting = f"{row['representation']}/{row['world']}"
            i, policy = int(row["rep"]), row["policy"]
            key = setting, i
            check(setting in SETTINGS and 1 <= i <= SETTINGS[setting], key)
            check(int(row["seed"]) == 951700 + i, f"seed {key}")
            group = groups.setdefault(key, {})
            check(policy in POLICIES and policy not in group, f"{key} policy {policy}")
            c25, c38, all_c = map(float, (row["c25"], row["c38"], row["full"]))
            check(all(0 <= c <= 1 for c in (c25, c38, all_c)), f"{key} scores")
            a, b, c = map(int, (row["events25"], row["events38"], row["full_events"]))
            check(0 <= a <= 25 and 0 <= b - a <= 13 and 0 <= c - b <= 24, f"{key} events")
            check(full.setdefault(key, (all_c, c)) == (all_c, c), f"{key} full review")
            group[policy] = c38

    for setting, n in SETTINGS.items():
        vs_random, vs_full = [], []
        for i in range(1, n + 1):
            key = setting, i
            group = groups.get(key, {})
            check(group.keys() == POLICIES, f"incomplete group {key}")
            vs_random.append(group["proposed"] - group["random"])
            vs_full.append(group["proposed"] - full[key][0])
        contrast(vs_random, summary[setting]["vs_random"], f"{setting} vs random")
        contrast(vs_full, summary[setting]["vs_full"], f"{setting} vs full")


if __name__ == "__main__":
    audit()
    print("Matched 7,200 synthetic rows, six settings and 12 paired comparisons.")
