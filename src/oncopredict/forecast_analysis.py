"""Recount both Step 14 ledgers, check the blend algebra and replay saved choices."""

import csv
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

import numpy as np

from .ablation import observations
from .ablation_policy import select as ablation_select
from .acquisition import Vault
from .active import csv_bytes, features
from .forecast import (
    BUDGET,
    CASES,
    EXTRA,
    OUT,
    PLAN,
    PREFIX,
    STAGES,
    archive,
    check_equal,
    evaluate,
    fit_rep,
    load_weights,
    read_stage,
    seed_for,
)
from .forecast_oracle import feature_probabilities, latent_probabilities
from .forecast_policy import diagnostic_select, select
from .pretraining import require, sha, training_order

DENSE = (1, 200, 400, 600, 800)
REFITS = {"oracle": DENSE, "pilot": (1, 50, 100, 150, 200)}


def sequence_check(p, r, alpha, forecast, y):
    """Independent cumulative regression on a batch of paid trajectories."""
    p, r, alpha, forecast, y = map(np.asarray, (p, r, alpha, forecast, y))
    require(
        p.ndim == 2
        and p.size
        and all(
            x.shape == p.shape and np.all((x >= 0) & (x <= 1)) for x in (p, r, alpha, forecast, y)
        )
        and np.isin(y, (0, 1)).all(),
        "Invalid trace probabilities",
    )
    gap = r - p
    cov = np.cumsum(gap * (y - p), axis=1)
    precision = 1 + np.cumsum(gap**2, axis=1)
    comparator = np.clip(cov / precision, 0, 1)
    target = np.column_stack((np.zeros(len(p)), comparator[:, :-1]))
    require(
        np.allclose(alpha, target, rtol=0, atol=1e-13)
        and np.allclose(forecast, (1 - alpha) * p + alpha * r, rtol=0, atol=1e-13),
        "Forecast issued with incorrect or future evidence",
    )
    # Deterministic bound on this logged path only. The hindsight comparator is never deployed.
    best = comparator[:, -1]
    oracle_loss = best**2 + np.sum((y - p - best[:, None] * gap) ** 2, axis=1)
    err = (forecast - y) ** 2
    excess = err.sum(axis=1) - oracle_loss
    bound = np.sum(err * gap**2 / precision, axis=1)
    require(
        np.all(excess >= -1e-11)
        and np.all(excess <= bound + 1e-11)
        and np.all(bound <= np.log(precision[:, -1]) + 1e-11),
        "Invalid logged Brier bound",
    )
    return {
        "mean_alpha": float(alpha.mean()),
        "mean_by_review": alpha.mean(axis=0).tolist(),
        "zero_decisions": int((alpha == 0).sum()),
        "all_zero": int((alpha == 0).all(axis=1).sum()),
        "pooled_brier": float(np.mean((y - p) ** 2)),
        "individual_brier": float(np.mean((y - r) ** 2)),
        "blend_brier": float(err.mean()),
        "mean_excess": float(excess.mean()),
        "mean_bound": float(bound.mean()),
    }


def traces(records, rows):
    n = PLAN["pilot"]["draws"]
    expected = [
        (rep, key, j)
        for rep in range(1, n + 1)
        for key in CASES
        for j in range(PREFIX + 1, BUDGET + 1)
    ]
    require(len(records) == len(expected), "Missing pilot decisions")
    for r, (i, key, j) in zip(records, expected, strict=True):
        require(
            (int(r["rep"]), int(r["seed"]), r["condition"], int(r["review"]))
            == (i, seed_for("pilot", i), key, j),
            "Changed pilot order",
        )
    result = {}
    for key in CASES:
        subset = [r for r in records if r["condition"] == key]
        fields = ("pooled", "individual", "alpha", "weight", "event")
        p, r, a, q, y = [np.array([float(v[f]) for v in subset]).reshape(n, EXTRA) for f in fields]
        method = [v for v in rows if v["condition"] == key and v["policy"] == "blend"]
        prefix = np.array([int(v["events"]) for v in method]) - y.sum(axis=1)
        prior = np.cumsum(y, axis=1) - y + prefix[:, None]
        require(
            np.all((prefix >= 0) & (prefix <= PREFIX))
            and np.allclose(
                p, (prior + 0.5) / np.arange(PREFIX + 1, BUDGET + 1), rtol=0, atol=1e-14
            ),
            "Incorrect prefix event counts",
        )
        result[key] = sequence_check(p, r, a, q, y)
    return result


def summarize_methods(stage, rows):
    result = {}
    for key in CASES:
        result[key] = {}
        for p in PLAN[stage]["policies"]:
            subset = [r for r in rows if r["condition"] == key and r["policy"] == p]
            require(len(subset) == PLAN[stage]["draws"], "Missing paired run")
            means = {}
            for field in (
                "truth",
                "observed",
                "events",
                "overlap_pooled",
                "overlap_individual",
                "initial_brier",
            ):
                if field == "initial_brier" and p == "static":
                    require(all(r[field] == "" for r in subset), "Unexpected feature-only forecast")
                    continue
                values = np.array([float(r[field]) for r in subset])
                require(np.isfinite(values).all(), "Invalid score")
                means[field] = float(values.mean())
            means["failed"] = sum(int(r["failed"]) for r in subset)
            means["fallback"] = sum(int(r["fallback"]) for r in subset)
            means["equal_pooled"] = sum(int(r["overlap_pooled"]) == EXTRA for r in subset)
            result[key][p] = means
    return result


def sensitivity(rep):
    """Compare probability error and all 25 decisions using a denser quadrature rule."""
    params = load_weights("oracle", rep)
    seed = seed_for("oracle", rep)
    x, labels = observations("target_train", seed)
    z = features(params, x, "pca")
    order = training_order(seed)
    dense = {
        "oracle": feature_probabilities(z, params, 11, 128),
        "latent": latent_probabilities(seed, 128),
    }
    records = []
    for key in CASES:
        for method, control in dense.items():
            j = PLAN["oracle"]["policies"].index(method)
            original = params[key + "_ids"][j]
            new, _ = diagnostic_select(z, Vault(*labels[key]), order, BUDGET, control[key])
            records.append(
                {
                    "rep": rep,
                    "condition": key,
                    "policy": method,
                    "max_absolute_difference": float(
                        np.max(np.abs(control[key] - params[key + "_" + method]))
                    ),
                    "different_positions": int(np.sum(original != new)),
                    "different_purchases": len(set(new) - set(original)),
                }
            )
    return records


def replay(log, *, stage):
    rep = log["rep"]
    params = load_weights(stage, rep)
    if rep in REFITS[stage]:
        new, retries = fit_rep(stage, rep)
        check_equal(new, params)
        require(retries == log["retries"], "Changed solver retry")
    if rep in REFITS[stage] or stage == "pilot":
        seed = seed_for(stage, rep)
        x, labels = observations("target_train", seed)
        z, order = features(params, x, "pca"), training_order(seed)
        for key in CASES:
            original = params[key + "_ids"]
            if rep in REFITS[stage]:
                for j, name in enumerate(("0000", "pooled", "1111")):
                    ids, _ = ablation_select(z, Vault(*labels[key]), order, BUDGET, name)
                    require(np.array_equal(ids, original[j]), "Changed Step 13 control")
            if stage == "pilot":
                ids, path = select(z, Vault(*labels[key]), order, BUDGET, "blend")
                forecasts = [
                    [r[k] for k in ("alpha", "pooled", "individual", "weight")] for r in path
                ]
                require(
                    np.array_equal(ids, original[-1])
                    and np.array_equal(forecasts, params[key + "_trace"]),
                    "Changed adaptive blend order or forecasts",
                )
    return evaluate(stage, rep, params, verify=True)


def analyze(verify=False, workers=5):
    require(1 <= workers <= 10, "Choose 1 to 10 workers")
    data = {"contrasts": [], "hashes": {"analysis": sha(Path(__file__))}}
    for stage in STAGES:
        folder = OUT / stage
        manifest, rows, contrasts = read_stage(stage)
        logs = manifest["logs"]
        for i, log in enumerate(logs, 1):
            require(
                log["rep"] == i
                and log["seed"] == seed_for(stage, i)
                and log["sha256"] == sha(archive(stage, i)),
                "Invalid model archive",
            )
        if verify:
            scores, record = [], []
            with ProcessPoolExecutor(max_workers=workers) as pool:
                for values, tr in pool.map(partial(replay, stage=stage), logs):
                    scores.extend(values)
                    record.extend(tr)
            require(
                csv_bytes(scores) == (folder / "results.csv").read_bytes(), "Score replay differs"
            )
            if stage == "pilot":
                require(
                    csv_bytes(record) == (folder / "trace.csv").read_bytes(), "Blend replay differs"
                )
        data["hashes"][stage] = sha(folder / "manifest.json")
        data[stage] = {
            "methods": summarize_methods(stage, rows),
            "rows": len(rows),
            "retries": sum(len(log["retries"]) for log in logs),
        }
        data["contrasts"].extend(contrasts)
        if stage == "pilot":
            with (folder / "trace.csv").open(newline="") as f:
                data["trace"] = traces(list(csv.DictReader(f)), rows)
    data["sensitivity"] = [v for i in DENSE for v in sensitivity(i)]
    return data
