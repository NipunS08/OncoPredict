"""Locked neural candidate selection and paired evaluation on independent simulation draws."""

import csv
import json
from statistics import fmean

import numpy as np
from scipy.stats import t as student

from .blend_stats import CELLS
from .pretraining import require
from .synthetic import ROOT

CFG = ROOT / "configs/hybrid.json"
PLAN = json.loads(CFG.read_text())
STAGES = PLAN["stages"]
DEV, EVAL = "development", "evaluation"
N = STAGES[EVAL]["draws"]
BUDGETS = tuple(STAGES[EVAL]["budgets"])
B = BUDGETS.index(PLAN["primary_budget"])
MODELS = tuple(PLAN["models"])
NEURAL = MODELS[2:]
TARGETS = PLAN["targets"]
CRIT = float(student.ppf(1 - PLAN["alpha"] / (2 * len(TARGETS)), N - 1))
SUPPORT = ("events", "pairs", "anchors", "failed", "eligible", "epochs")
SCORES = (*MODELS, *("observed_" + m for m in MODELS))
HEADER = ["rep", "seed", "condition", "noise", "rare", "budget", *SUPPORT, *SCORES]


def seed_for(stage, rep):
    require(
        stage in STAGES and type(rep) is int and 1 <= rep <= STAGES[stage]["draws"], "Invalid draw"
    )
    return STAGES[stage]["offset"] + rep


def read_arrays(path, stage):
    """Validate every key, count, endpoint and fallback before comparisons."""
    budgets = STAGES[stage]["budgets"]
    shape = (STAGES[stage]["draws"], len(CELLS), len(budgets))
    scores = np.empty((*shape, len(SCORES)))
    counts = np.empty((*shape, len(SUPPORT)), dtype=int)
    with path.open(newline="") as f:
        reader = csv.reader(f, strict=True)
        require(next(reader, None) == HEADER, "Unexpected capacity study header")
        for i, j, k in np.ndindex(shape):
            r = next(reader, [])
            key = (i + 1, seed_for(stage, i + 1), *CELLS[j], budgets[k])
            require(len(r) == len(HEADER) and r[:6] == list(map(str, key)), f"Mispaired row {key}")
            counts[i, j, k] = r[6:12]
            scores[i, j, k] = r[12:]
        require(next(reader, None) is None, "Extra capacity scores")
    e, p, a, f, ok, epochs = np.moveaxis(counts, -1, 0)
    b = np.asarray(budgets)
    require(
        np.all(
            (a >= 0)
            & (a < b)
            & (e <= b)
            & (e >= a)
            & (e - a <= 1)
            & (p >= a * (a + 1) // 2)
            & (p <= a * (2 * b - a - 1) // 2)
        )
        and np.array_equal(f, (e < 3) | (p == 0)),
        "Incorrect training support",
    )
    require(
        np.isin(ok, (0, 1)).all()
        and np.all(ok[f == 1] == 0)
        and np.all(epochs[f == 1] == 0)
        and np.all(epochs[(f == 0) & (ok == 0)] == 48)
        and np.isin(epochs[ok == 1], range(8, 49, 8)).all(),
        "Incorrect early stopping",
    )
    require(
        np.all((scores >= 0) & (scores <= 1)) and np.all(scores[f == 1] == 0.5),
        "Invalid concordance",
    )
    for prefix in ("", "observed_"):
        require(
            np.array_equal(
                scores[..., SCORES.index(prefix + "early")][ok == 0],
                scores[..., SCORES.index(prefix + "original")][ok == 0],
            ),
            "Incorrect stopping fallback",
        )
    return scores, counts


def select(scores):
    require(
        scores.shape == (STAGES[DEV]["draws"], len(CELLS), 1, len(SCORES))
        and np.all((scores >= 0) & (scores <= 1)),
        "Expected development validation scores only",
    )
    means = {m: fmean(scores[..., k].ravel()) for k, m in enumerate(MODELS)}
    return {"selected": max(NEURAL, key=means.get), "means": means}


def differences(scores, selected):
    require(
        selected in NEURAL and scores.shape == (N, len(CELLS), len(BUDGETS), len(SCORES)),
        "Expected evaluation draws and a frozen neural method",
    )
    complete = scores[..., : len(MODELS)]
    focus = {m: complete[:, :, B, k] for k, m in enumerate(MODELS)}
    s = focus[selected]
    curve = complete[..., MODELS.index(selected)] - complete[..., 0]
    widths = np.diff(BUDGETS)
    area = (curve[..., :-1] + curve[..., 1:]) @ widths / (2 * widths.sum())
    baseline = focus["original"]
    pairs = {
        "primary": s - focus["cox"],
        "area": area,
        "recovery": s - baseline,
        "linear": s - focus["balanced"],
        "penalty": focus["strong"] - baseline,
        "width": focus["narrow"] - baseline,
        "compact": focus["compact"] - focus["strong"],
        "dropout": focus["dropout"] - baseline,
        "early": focus["early"] - baseline,
        "depth": focus["deep"] - focus["compact"],
        "skip": focus["residual"] - focus["deep"],
        "ensemble": focus["ensemble"] - focus["strong"],
        "full": s - complete[:, :, -1, 0],
    }
    require(pairs.keys() == TARGETS.keys(), "Missing paired contrasts")
    return {name: values.mean(axis=1) for name, values in pairs.items()}


def interval(name, values):
    require(
        name in TARGETS and values.shape == (N,) and np.isfinite(values).all(),
        "Expected paired draw means",
    )
    mean, sd = float(values.mean()), float(values.std(ddof=1))
    se = sd / N**0.5
    low, high = mean - CRIT * se, mean + CRIT * se
    target = TARGETS[name]
    return {
        "contrast": name,
        "threshold": target,
        "mean": mean,
        "sd": sd,
        "se": se,
        "low": low,
        "high": high,
        "verdict": "above" if low > target else "below" if high < target else "unclear",
    }


def comparisons(scores, selected):
    return [interval(k, v) for k, v in differences(scores, selected).items()]


def decisions(rows):
    require(
        len(rows) == len(TARGETS) and {r["contrast"] for r in rows} == TARGETS.keys(),
        "Incomplete decisions",
    )
    passed = {r["contrast"] for r in rows if r["verdict"] == "above"}
    return {
        "advance": {"primary", "area", "linear", "recovery"} <= passed,
        "full_margin": "full" in passed,
    }
