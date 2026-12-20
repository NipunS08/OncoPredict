"""Recount saved synthetic transfer results using only NumPy and the standard library."""

import csv
import json
from math import isclose
from pathlib import Path
from statistics import fmean, stdev

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
WORLDS = ("linear", "nonlinear", "null")
NETS = ("scratch", "pretrained", "source_only", "slow_tune")
LINEAR = ("ridge_target", "ridge_source")
SEED = 931701
N = 100


def check(ok, detail):
    if not ok:
        raise ValueError(f"Transfer audit failed for {detail}")


def compare(a, b, detail):
    check(isclose(a, b, rel_tol=0, abs_tol=1e-10), f"{detail} ({a} vs {b})")


def table(path, columns):
    """Match the ordered default IDs before excluding them from numeric data."""
    with path.open(newline="") as handle:
        rows = csv.reader(handle)
        check(next(rows) == ["synthetic_id", *columns], path.name)
        values = []
        for i, row in enumerate(rows, 1):
            check(row[0] == f"SYN-{SEED}-target_test-{i:05d}", f"{path.name} row {i}")
            values.append(row[1:])
    matrix = np.asarray(values, dtype=float)
    check(matrix.shape == (2000, len(columns)) and np.isfinite(matrix).all(), path.name)
    return matrix


def predictions(path, x):
    """Reconstruct all six scores without the training code or its predictions."""
    with np.load(path, allow_pickle=False) as weights:

        def get(name, shape):
            value = weights[name]
            check(value.shape == shape and np.isfinite(value).all(), name)
            return value

        scores = {}
        for arm in NETS:
            h = x
            for k, width in ((0, 32), (2, 8)):
                z = h @ get(f"{arm}_{k}", (h.shape[1], width)) + get(f"{arm}_{k + 1}", (width,))
                h = z * (1 + np.tanh(0.5 * z)) / 2
            scores[arm] = h @ get(f"{arm}_4", (8,))
        for arm in LINEAR:
            scores[arm] = x @ get(arm, (64,))
    check(all(np.isfinite(s).all() for s in scores.values()), path.name)
    return scores


def concordance(scores, time, event):
    """Count twice the credit for each observed event against every strictly later time."""
    check((time > 0).all() and np.isin(event, [0, 1]).all(), "follow-up")
    matrix = np.column_stack(list(scores.values()))
    credit = np.zeros(len(scores), dtype=np.int64)
    pairs = 0
    for i in np.flatnonzero(event):
        later = matrix[time > time[i]]
        pairs += len(later)
        credit += 2 * (matrix[i] > later).sum(axis=0) + (matrix[i] == later).sum(axis=0)
    check(pairs > 0, "no comparable test pairs")
    return dict(zip(scores, credit / (2 * pairs), strict=True))


def audit(root=ROOT):
    folder = root / "runs/transfer"
    data = root / "data/synthetic/v1/target_test"
    summary = json.loads((folder / "summary.json").read_text())["worlds"]
    records = {}
    with (folder / "results.csv").open(newline="") as handle:
        for row in csv.DictReader(handle):
            world, rep = row["world"], int(row["rep"])
            check(world in WORLDS and 0 <= rep <= N and (world, rep) not in records, "row key")
            check(int(row["seed"]) == SEED + rep, "seed")
            scores = {arm: float(row[arm]) for arm in NETS + LINEAR}
            check(all(0 <= c <= 1 for c in scores.values()), "concordance range")
            records[world, rep] = scores
    check(len(records) == len(WORLDS) * (N + 1), "incomplete experiment")
    x = table(data / "features.csv", [f"sim_{j:02d}" for j in range(1, 65)])
    for world in WORLDS:
        t, d = table(data / f"{world}.csv", ["observed_time", "event"]).T
        scores = predictions(folder / "checkpoints" / f"{world}.npz", x)
        for arm, c in concordance(scores, t, d).items():
            compare(c, records[world, 0][arm], f"{world} default {arm}")

        # The default cohort is excluded from these independent paired differences.
        draws = [records[world, j] for j in range(1, N + 1)]
        delta = [r["pretrained"] - r["scratch"] for r in draws]
        mean, sd = fmean(delta), stdev(delta)
        se = sd / N**0.5
        half = 1.984216951509 * se  # Student 97.5th percentile, 99 df
        expected = summary[world]["primary"]
        for name, value in (("mean", mean), ("sd", sd), ("se", se)):
            compare(value, expected[name], f"{world} {name}")
        for a, b in zip((mean - half, mean + half), expected["interval"], strict=True):
            compare(a, b, f"{world} interval")


if __name__ == "__main__":
    audit()
    print(
        "Recount matched 18 default checkpoint concordances and three paired simulation summaries."
    )
