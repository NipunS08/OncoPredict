"""Prespecified comparisons for training objectives on the same paid outcomes."""

import csv
import json
from itertools import product

import numpy as np
from scipy.stats import t as student

from .blend_stats import CELLS
from .pretraining import require
from .synthetic import ROOT

CFG = ROOT / "configs/ranking.json"
PLAN = json.loads(CFG.read_text())
N = PLAN["draws"]
POLICIES = tuple(PLAN["policies"])
BUDGETS = tuple(PLAN["budgets"])
CHECKPOINTS = (
    *((b, "prefix") for b in BUDGETS[:3]),
    *product(BUDGETS[3:-1], POLICIES),
    (BUDGETS[-1], "full"),
)
MODELS = tuple(PLAN["models"])
SCORES = (*MODELS, *("observed_" + m for m in MODELS))
SUPPORT = ("events", "pairs", "anchors", "failed")
HEADER = ["rep", "seed", "condition", "noise", "rare", "budget", "policy", *SUPPORT, *SCORES]
TARGETS = PLAN["targets"]
CRIT = float(student.ppf(1 - PLAN["alpha"] / (2 * len(TARGETS)), N - 1))


def seed_for(rep):
    require(type(rep) is int and 1 <= rep <= N, "Invalid ranking draw")
    return PLAN["offset"] + rep


def column(budget, policy="static"):
    if budget in BUDGETS[:3]:
        policy = "prefix"
    elif budget == BUDGETS[-1]:
        policy = "full"
    return CHECKPOINTS.index((budget, policy))


def read_arrays(path, *, n=N):
    """Accept exactly one row per matched subset, in draw, condition and checkpoint order."""
    shape = (n, len(CELLS), len(CHECKPOINTS))
    metrics = np.empty((*shape, len(SCORES)))
    counts = np.empty((*shape, len(SUPPORT)), dtype=int)
    with path.open(newline="") as stream:
        rows = csv.reader(stream, strict=True)
        require(next(rows, None) == HEADER, "Wrong ranking ledger header")
        for i, j, k in np.ndindex(shape):
            key = (i + 1, seed_for(i + 1), *CELLS[j], *CHECKPOINTS[k])
            row = next(rows, [])
            require(
                len(row) == len(HEADER) and row[:7] == list(map(str, key)),
                f"Mispaired ranking row {key}",
            )
            counts[i, j, k] = row[7:11]
            metrics[i, j, k] = row[11:]
        require(next(rows, None) is None, "Extra ranking rows")
    e, p, a, f = counts.transpose(3, 0, 1, 2)
    b = np.array([k[0] for k in CHECKPOINTS])
    require(
        np.all(
            (a >= 0) & (a <= e) & (e <= b) & (a < b) & (p >= a) & (p <= a * (2 * b - a - 1) // 2)
        )
        and np.array_equal(f, (e < 3) | (p == 0)),
        "Impossible training support",
    )
    require(
        np.all((metrics >= 0) & (metrics <= 1)) and np.all(metrics[f == 1] == 0.5),
        "Invalid concordance or nonconstant fallback",
    )
    return metrics, counts


def differences(metrics):
    """Compute contrasts per condition before averaging within each independent draw."""
    require(metrics.shape[1:] == (len(CELLS), len(CHECKPOINTS), len(SCORES)), "Wrong metric axes")
    static, random, pooled, full = (
        metrics[:, :, k, :5]
        for k in (column(38), column(38, "random"), column(38, "pooled"), column(62))
    )
    c, u, b, nc, nr = np.moveaxis(static, -1, 0)
    idx = [column(k) for k in BUDGETS]
    curve = metrics[:, :, idx, 2] - metrics[:, :, idx, 0]
    widths = np.diff(BUDGETS)
    area = (curve[..., :-1] + curve[..., 1:]) @ widths / (2 * widths.sum())
    diffs = {
        "primary": b - c,
        "uniform": b - u,
        "neural": nr - nc,
        "capacity": nr - b,
        "neural_vs_cox": nr - c,
        "area": area,
        "random": b - random[:, :, 2],
        "full": b - full[:, :, 2],
        "pooled": pooled[:, :, 2] - pooled[:, :, 0],
        "interaction": (b - c) - (random[:, :, 2] - random[:, :, 0]),
        "full_cox": b - full[:, :, 0],
    }
    require(diffs.keys() == TARGETS.keys(), "Incomplete family of comparisons")
    return {k: v.mean(axis=1) for k, v in diffs.items()}


def interval(name, values):
    require(
        name in TARGETS and values.shape == (N,) and np.isfinite(values).all(),
        "Expected one difference per draw",
    )
    mean, sd = float(values.mean()), float(values.std(ddof=1))
    se = sd / np.sqrt(N)
    low, high = mean - CRIT * se, mean + CRIT * se
    target = TARGETS[name]
    return {
        "contrast": name,
        "threshold": target,
        "mean": mean,
        "sd": sd,
        "se": float(se),
        "low": float(low),
        "high": float(high),
        "verdict": "above" if low > target else "below" if high < target else "unclear",
    }


def decisions(rows):
    passed = {r["contrast"] for r in rows if r["verdict"] == "above"}
    require(
        len(rows) == len(TARGETS) and {r["contrast"] for r in rows} == TARGETS.keys(),
        "Incomplete decisions",
    )
    return {
        "advance_linear": {"primary", "area"} <= passed,
        "advance_neural": {"neural", "capacity", "neural_vs_cox"} <= passed,
        "review_savings": {"random", "full", "full_cox"} <= passed,
        "selection_interaction": "interaction" in passed,
    }
