"""Recompute synthetic transfer summaries from saved models and evaluation data."""

import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import t as student

from .synthetic import SEED, SPLITS, WORLDS
from .transfer import (
    ARMS,
    OUT,
    PLAN,
    N,
    check,
    checkpoint,
    digest,
    evaluate,
    fit_one,
    inputs,
    jobs,
    read_weights,
    split_data,
)


def paired(values):
    x = np.asarray(values, float)
    check(x.ndim == 1 and len(x) > 1 and np.isfinite(x).all(), "Invalid paired sample")
    sd = float(x.std(ddof=1))
    se = sd / np.sqrt(len(x))
    half = float(student.ppf(0.975, len(x) - 1)) * se
    m = float(x.mean())
    return {
        "mean": m,
        "sd": sd,
        "se": float(se),
        "interval": [float(m - half), float(m + half)],
        "wins": int((x > 0).sum()),
        "losses": int((x < 0).sum()),
        "ties": int((x == 0).sum()),
    }


def summarize(rows):
    check(len(rows) == N + 1 and [r["rep"] for r in rows] == list(range(N + 1)), "Bad pairing")
    draws = rows[1:]
    a = {p: np.asarray([r[p] for r in draws]) for p in ARMS}
    inside = {p: np.asarray([r["training"][p] for r in draws]) for p in ARMS}
    return {
        "example": rows[0],
        "means": {p: float(arr.mean()) for p, arr in a.items()},
        "training_means": {p: float(arr.mean()) for p, arr in inside.items()},
        "improved_train_lost_test": int(
            np.sum(
                (inside["pretrained"] > inside["source_only"])
                & (a["pretrained"] < a["source_only"])
            )
        ),
        "primary": paired(a["pretrained"] - a["scratch"]),
        "adaptation": paired(a["pretrained"] - a["source_only"]),
        "slow_adaptation": paired(a["slow_tune"] - a["source_only"]),
        "versus_ridge": paired(a["pretrained"] - a["ridge_target"]),
        "source_comparison": paired(a["source_only"] - a["ridge_source"]),
        "target_events": [
            int(min(r["target_events"] for r in draws)),
            float(np.mean([r["target_events"] for r in draws])),
            int(max(r["target_events"] for r in draws)),
        ],
        "median_step": float(np.median([r["source_step"] for r in draws])),
    }


def read_rows():
    with (OUT / "results.csv").open(newline="") as f:
        rows = [
            {
                k: (v if k == "world" else float(v) if k in (*ARMS, "validation_loss") else int(v))
                for k, v in row.items()
            }
            for row in csv.DictReader(f)
        ]
    check([(r["rep"], r["world"]) for r in rows] == jobs(), "Missing or duplicate training run")
    return rows


def verify_row(row, trace, replay):
    rep, world = row["rep"], row["world"]
    path = checkpoint(rep, world)
    hist = trace["validation"]
    step = row["source_step"]
    check(
        trace["sha256"] == digest(path) and row["seed"] == SEED + rep, "Changed checkpoint or seed"
    )
    check(
        len(hist) == PLAN["source_steps"]
        and np.isfinite(hist).all()
        and step == 1 + int(np.argmin(hist))
        and hist[step - 1] == row["validation_loss"],
        "Validation checkpoint selection mismatch",
    )
    weights = read_weights(path)
    for field, split in zip(
        ("source_events", "validation_events", "target_events", "test_events"), SPLITS, strict=True
    ):
        check(0 < row[field] <= SPLITS[split], "Invalid recorded event count")
    if replay:
        fitted, best, losses, counts = fit_one(rep, world)
        check(
            all(np.allclose(weights[k], a, atol=1e-12, rtol=0) for k, a in fitted.items())
            and best == step
            and np.allclose(hist, losses, atol=1e-12, rtol=0)
            and counts == [row[k] for k in ("source_events", "validation_events", "target_events")],
            "Training did not reproduce",
        )
    test = split_data(rep, world, "target_test")
    values = evaluate(weights, test)
    check(
        row["test_events"] == int(test[2].sum()) and all(row[k] == v for k, v in values.items()),
        "Checkpoint did not reproduce test performance",
    )
    # Post hoc training-set diagnostic. Never used to choose weights or steps.
    target = split_data(rep, world, "target_train")
    check(row["target_events"] == int(target[2].sum()), "Changed target cohort")
    return evaluate(weights, target)


def analyze(verify=False):
    manifest_path = OUT / "manifest.json"
    manifest = json.loads(manifest_path.read_text())
    check(
        manifest["inputs"] == inputs() and manifest["results"] == digest(OUT / "results.csv"),
        "Training code, data or scores changed",
    )
    checkpoints = manifest["checkpoints"]
    check(
        set(checkpoints) == {checkpoint(*job).name for job in jobs()}, "Incomplete checkpoint list"
    )
    rows = read_rows()
    for row in rows:
        key = checkpoint(row["rep"], row["world"]).name
        row["training"] = verify_row(row, checkpoints[key], verify and row["rep"] in (0, 1, N))
    return {
        "hashes": {
            "manifest": digest(manifest_path),
            "analysis": digest(Path(__file__)),
            "report": digest(Path(__file__).with_name("transfer_report.py")),
        },
        "worlds": {w: summarize([r for r in rows if r["world"] == w]) for w in WORLDS},
    }, rows
