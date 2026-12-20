"""Verification and paired inference for the masked-reconstruction and budget experiments."""

import csv
import json
from pathlib import Path

import numpy as np

from .pretraining import (
    ARMS,
    BUDGETS,
    COUNTS,
    OUT,
    PLAN,
    SETTINGS,
    N,
    checkpoint,
    csv_bytes,
    evaluate,
    fit_rep,
    inputs,
    load_weights,
    require,
    seed_for,
    sha,
    source_features,
    supported,
    training_order,
)
from .pretraining_net import draw_mask, reconstruct
from .synthetic import ROOT, WORLDS, generate
from .transfer_analysis import paired

AREA = np.array([0.0, 0.0, 1.0, 2.0, 2.0, 2.0, 1.0]) / 8


def read_rows():
    with (OUT / "results.csv").open(newline="") as stream:
        return [
            {k: (v if k == "world" else float(v) if k in ARMS else int(v)) for k, v in row.items()}
            for row in csv.DictReader(stream)
        ]


def summarize(rows):
    """For one scenario take paired contrasts across draws, excluding the saved example."""
    require(
        [(r["rep"], r["budget"]) for r in rows] == [(i, b) for i in range(N + 1) for b in BUDGETS],
        "Broken budget or replicate order",
    )
    example = rows[: len(BUDGETS)]
    fresh = rows[len(BUDGETS) :]

    def column(key):
        return np.array([r[key] for r in fresh]).reshape(N, len(BUDGETS))

    supported_rows = column("supported").astype(bool)
    values = {a: column(a) for a in ARMS}
    m = values["masked"]
    budgets = {}
    for j, pct in enumerate(BUDGETS):
        ok = supported_rows[:, j]
        budgets[str(pct)] = {
            "means": {k: float(v[:, j].mean()) for k, v in values.items()},
            "mean_events": float(column("events")[:, j].mean()),
            "supported": int(ok.sum()),
            "supported_means": {
                k: float(v[ok, j].mean()) if ok.any() else None for k, v in values.items()
            },
            "vs_full_ridge": paired(m[:, j] - values["ridge"][:, -1]),
            # Post hoc context only. It cannot identify a minimum budget.
            "pca_vs_full_ridge": paired(values["pca"][:, j] - values["ridge"][:, -1]),
            "differences": {
                k: paired(m[:, j] - v[:, j]) for k, v in values.items() if k != "masked"
            },
        }
    return {
        "example": example,
        "budgets": budgets,
        "primary": paired(m[:, -1] - values["random_encoder"][:, -1]),
        "area": paired((m - values["pca"]) @ AREA),
        "areas": {k: float((v @ AREA).mean()) for k, v in values.items()},
    }


def check_log(rep, log):
    seed = seed_for(rep)
    ids = training_order(seed)
    require(
        log["seed"] == seed and log["order"] == ids.tolist() and len(set(ids)) == 62,
        "Non-reproducible or duplicate reviews",
    )
    _, labels = generate("target_train", seed)
    for world in WORLDS:
        t, d = labels[world]
        expected = []
        for pct, n in zip(BUDGETS, COUNTS, strict=True):
            idx = ids[:n]
            expected.append(
                {
                    "budget": pct,
                    "paid": n,
                    "events": int(d[idx].sum()),
                    "supported": int(supported(t[idx], d[idx])),
                }
            )
        require(expected == log["target"][world], "Wrong paid count, event count or support")
        trace = log["supervised"][world]
        require(
            len(trace["loss"]) == SETTINGS["source_steps"]
            and np.isfinite(trace["loss"]).all()
            and trace["best_step"] == 1 + np.argmin(trace["loss"]),
            "Invalid supervised checkpoint",
        )
    auto = log["reconstruction"]
    curve = auto["epochs"]
    require(
        len(curve) == PLAN["autoencoder"]["epochs"]
        and np.isfinite(curve).all()
        and auto["best_epoch"] == 1 + np.argmin(curve),
        "Invalid autoencoder checkpoint",
    )


def replay(rep, log, refit):
    check_log(rep, log)
    require(log["sha256"] == sha(checkpoint(rep)), "Changed weights")
    weights = load_weights(rep)
    seed = seed_for(rep)
    val = source_features("source_valid", seed)
    mask = draw_mask(np.random.default_rng([seed + PLAN["initialization_offset"], 173]), len(val))
    auto = tuple(weights[f"masked_{i}"] for i in range(6))
    error = (reconstruct(auto, val, mask) - val)[mask]
    require(
        abs(float(np.mean(error**2)) - min(log["reconstruction"]["epochs"])) < 1e-12,
        "Saved encoder does not reproduce reconstruction score",
    )
    if refit:
        new, details = fit_rep(rep)
        require(
            details == {k: v for k, v in log.items() if k != "sha256"}
            and new.keys() == weights.keys()
            and all(np.array_equal(new[k], v) for k, v in weights.items()),
            "Training replay failed",
        )
    return evaluate(rep, weights, log)


def crosscheck_example(rows):
    # Published table from an earlier, independently executed runner, not used in training.
    with (ROOT / "reports/transfer_results.csv").open(newline="") as stream:
        previous = {r["world"]: r for r in csv.DictReader(stream) if r["rep"] == "0"}
    names = {
        "scratch": "scratch",
        "supervised": "pretrained",
        "ridge": "ridge_target",
        "source_only": "source_only",
        "ridge_source": "ridge_source",
    }
    for row in rows:
        if row["rep"] == 0 and row["budget"] == 100:
            require(
                all(
                    abs(row[k] - float(previous[row["world"]][old])) < 1e-12
                    for k, old in names.items()
                ),
                "Default full-budget controls changed",
            )


def analyze(verify=False):
    path = OUT / "manifest.json"
    manifest = json.loads(path.read_text())
    logs = manifest["logs"]
    require(
        manifest["inputs"] == inputs()
        and manifest["results"] == sha(OUT / "results.csv")
        and len(logs) == N + 1,
        "Study inputs, rows or checkpoint list changed",
    )
    rows = read_rows()
    if verify:
        recalculated = []
        for rep, log in enumerate(logs):
            recalculated.extend(replay(rep, log, rep in (0, 1, N)))
        require(csv_bytes(recalculated) == (OUT / "results.csv").read_bytes(), "Rescoring mismatch")
    else:
        for i, log in enumerate(logs):
            check_log(i, log)
            require(log["sha256"] == sha(checkpoint(i)), "Missing or changed model")
    crosscheck_example(rows)
    fresh = [log["reconstruction"] for log in logs[1:]]
    return {
        "hashes": {
            "manifest": sha(path),
            "analysis": sha(Path(__file__)),
            "report": sha(Path(__file__).with_name("pretraining_report.py")),
            "prior_scores": sha(ROOT / "reports/transfer_results.csv"),
        },
        "retries": {str(i): r["retries"] for i, r in enumerate(logs) if r["retries"]},
        "reconstruction": {
            "initial": float(np.mean([v["initial"] for v in fresh])),
            "zero": float(np.mean([v["zero"] for v in fresh])),
            "selected": float(np.mean([min(v["epochs"]) for v in fresh])),
            "median_epoch": float(np.median([v["best_epoch"] for v in fresh])),
        },
        "worlds": {w: summarize([r for r in rows if r["world"] == w]) for w in WORLDS},
    }
