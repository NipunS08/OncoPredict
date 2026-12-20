"""Frozen design and paired decision statistics for the synthetic validation study."""

import csv
import json
from itertools import product

import numpy as np
from scipy.stats import t as student

from .pretraining import require
from .synthetic import ROOT

CFG = ROOT / "configs/blend.json"
PLAN = json.loads(CFG.read_text())
N = PLAN["draws"]
CONDITIONS = tuple(PLAN["conditions"])
CELLS = tuple(product(CONDITIONS, (0, 1), (0, 1)))
POLICIES = tuple(PLAN["policies"])
BUDGETS = tuple(PLAN["budgets"])
ACTIVE = BUDGETS[3:-1]
CHECKPOINTS = (
    *((b, "prefix") for b in BUDGETS[:3]),
    *product(ACTIVE, POLICIES),
    (BUDGETS[-1], "full"),
)
THRESHOLDS = PLAN["thresholds"]
PARTS = ("rare_within", "common_within", "cross")
FIELDS = (
    "truth",
    "observed",
    "events",
    "failed",
    "rare_pool",
    "rare_paid",
    "rare_test",
    *PARTS,
    "overlap_pooled",
    "mean_alpha",
    "fallback",
)


def seed_for(rep):
    require(type(rep) is int and 1 <= rep <= N, "Invalid validation draw")
    return PLAN["seed_offset"] + rep


def area(delta):
    """Actual-budget trapezoid mean, with both differences zero at 13 and 62."""
    y = np.asarray(delta, float)
    require(y.ndim >= 1 and y.shape[-1] == 3 and np.isfinite(y).all(), "Invalid area inputs")
    return (25 * y[..., 0] + 25 * y[..., 1] + 24 * y[..., 2]) / 98


def interval(name, values):
    x = np.asarray(values, float)
    require(
        name in THRESHOLDS and x.shape == (N,) and np.isfinite(x).all(),
        "Expected one paired value per draw and a prespecified contrast",
    )
    avg = float(x.mean())
    sd = float(x.std(ddof=1))
    se = sd / N**0.5
    cutoff = float(student.ppf(1 - PLAN["alpha"] / (2 * len(THRESHOLDS)), N - 1))
    low, high = avg - cutoff * se, avg + cutoff * se
    threshold = THRESHOLDS[name]
    return {
        "contrast": name,
        "threshold": threshold,
        "mean": avg,
        "sd": sd,
        "se": se,
        "low": low,
        "high": high,
        "verdict": "above" if low > threshold else "below" if high < threshold else "unclear",
    }


def column(budget, policy):
    """The common prefix and final fits are stored only once per condition."""
    if budget in BUDGETS[:3]:
        return CHECKPOINTS.index((budget, "prefix"))
    if budget == BUDGETS[-1]:
        return CHECKPOINTS.index((budget, "full"))
    return CHECKPOINTS.index((budget, policy))


def read_arrays(path, *, n=N):
    """Check exact row keys before any paired subtraction. Missing cells are never zero-filled."""
    arrays = {k: np.empty((n, len(CELLS), len(CHECKPOINTS))) for k in FIELDS}
    with path.open(newline="") as f:
        reader = csv.DictReader(f)
        for i in range(n):
            seed = seed_for(i + 1)
            for j, (key, noise, rare) in enumerate(CELLS):
                for k, (b, p) in enumerate(CHECKPOINTS):
                    r = next(reader, None)
                    require(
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
                        == (i + 1, seed, key, noise, rare, b, p),
                        "Missing or reordered score row",
                    )
                    require(
                        (r["mean_alpha"] != "") == (p == "blend")
                        and (r["overlap_pooled"] != "") == (b in ACTIVE)
                        and all((r[field] != "") == bool(rare) for field in PARTS),
                        "Missing or misplaced score component",
                    )
                    for field, v in arrays.items():
                        v[i, j, k] = float(r[field]) if r[field] else np.nan
        require(next(reader, None) is None, "Extra score rows")
    for field in ("truth", "observed", *PARTS, "mean_alpha"):
        values = arrays[field]
        if field in PARTS:
            values = values[:, 1::2, :]
        if field == "mean_alpha":
            values = values[:, :, [column(b, "blend") for b in ACTIVE]]
        require(np.all((values >= 0) & (values <= 1)), "Invalid score or weight")
    require(
        np.array_equal(arrays["failed"], arrays["events"] < 3)
        and np.all(arrays["truth"][arrays["failed"] == 1] == 0.5)
        and np.all(arrays["observed"][arrays["failed"] == 1] == 0.5),
        "Incorrect unsupported fit",
    )
    return arrays


def contrasts(arrays):
    """Reduce repeated conditions to a single paired observation per independent draw."""
    v = arrays["truth"]
    require(v.shape == (N, len(CELLS), len(CHECKPOINTS)), "Unexpected paired design")
    b = PLAN["primary_budget"]
    idx = column(b, "blend")
    delta = {p: v[:, :, idx] - v[:, :, column(b, p)] for p in POLICIES if p != "blend"}
    paired = {p: d.mean(axis=1) for p, d in delta.items()}
    paired["full"] = (v[:, :, idx] - v[:, :, -1]).mean(axis=1)
    paired["selective"] = delta["individual"][:, CELLS.index(("selective", 0, 0))]
    paired["joint"] = delta["individual"][:, CELLS.index(("selective", 1, 1))]
    curve = np.stack(
        [v[:, :, column(k, "blend")] - v[:, :, column(k, "pooled")] for k in ACTIVE], axis=-1
    )
    paired["area"] = area(curve).mean(axis=1)
    subgroup = arrays["rare_within"][:, [j for j, cell in enumerate(CELLS) if cell[2]], :]
    paired["subgroup"] = (subgroup[:, :, idx] - subgroup[:, :, column(b, "pooled")]).mean(axis=1)
    require(paired.keys() == THRESHOLDS.keys(), "Missing comparison")
    return [interval(name, paired[name]) for name in THRESHOLDS]


def decisions(records):
    passed = {r["contrast"] for r in records if r["verdict"] == "above"}
    return {
        "preferred": {"pooled", "static", "area", "subgroup"} <= passed,
        "replication": "selective" in passed,
        "combined": {"selective", "joint"} <= passed,
        "budget": {"random", "full"} <= passed,
    }
