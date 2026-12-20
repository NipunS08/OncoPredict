"""Develop one neural choice, lock it and evaluate all prespecified arms on new draws."""

import argparse
import json
import os
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path
from time import perf_counter

import numpy as np

from .acquisition import Vault
from .active import csv_bytes, features, fit_head, representation
from .active_policy import PREFIX
from .active_policy import select as select_static
from .adaptivity import check_equal
from .adaptivity_data import truth_scores
from .blend import pool_for
from .hybrid_net import SIZES, fit_networks, predict
from .hybrid_stats import (
    CELLS,
    CFG,
    DEV,
    EVAL,
    MODELS,
    PLAN,
    SCORES,
    STAGES,
    SUPPORT,
    comparisons,
    read_arrays,
    seed_for,
    select,
)
from .pretraining import require, sha, training_order
from .ranking import inputs as previous_inputs
from .ranking_rank import fit_linear, pairs
from .simulation import strict_c
from .synthetic import ROOT

OUT = ROOT / "runs/hybrid"
LOCK = OUT / "selection.json"
M = len(CELLS)


def inputs():
    protocol = ROOT / "docs/hybrid_protocol.md"
    require(
        sha(CFG) == "910770157ad1dbb40c0b955aa358ee00a254c24492248117e18d1bb5e7ff9f75"
        and sha(protocol) == "4cbd5439a3708ddd3b013a3fd3823b2441ec998c74ae3e84f7742cdddbc227c7"
        and PLAN == json.loads(CFG.read_text())
        and PLAN["external_scoring"] is False,
        "Changed Step 19 design",
    )
    files = [
        CFG,
        protocol,
        Path(__file__),
        Path(__file__).with_name("hybrid_stats.py"),
        Path(__file__).with_name("hybrid_net.py"),
        ROOT / "scripts/audit_hybrid.py",
    ]
    return previous_inputs() | {str(p.relative_to(ROOT)): sha(p) for p in files}


def review_path(x, order, stop):
    """Even the interface to the feature-only policy gets no real outcomes."""
    vault = Vault(np.ones(len(order)), np.zeros(len(order), bool))
    ids, log = select_static(x, vault, order, stop, "static")
    require(
        vault.paid == ids.tolist()
        and ids[PREFIX:].tolist() == [r["id"] for r in log]
        and len(set(ids)) == stop
        and np.array_equal(ids[:PREFIX], order[:PREFIX]),
        "Broken acquisition",
    )
    return ids


def paid_sets(path, budgets):
    for b in budgets:
        yield np.arange(62) if b == 62 else np.sort(path[:b])


def fit_linear_heads(x, t, d, ids, retries):
    z, time, event = x[ids], t[ids], d[ids]
    i, _, _ = pairs(time, event)
    require(len(np.unique(time)) == len(ids), "Tied follow-up")
    cox, failed = fit_head(z, time, event, np.arange(len(ids)), retries)
    require(failed == int(event.sum() < 3 or not len(i)), "Inconsistent support")
    counts = (int(event.sum()), len(i), len(np.unique(i)), failed)
    if failed:
        return counts, np.zeros((2, 8)), None
    return counts, np.stack([cox, fit_linear(z, time, event)]), (z, time, event)


def fit_rep(stage, rep):
    """Use only source measurements and paid training outcomes. No evaluation profiles."""
    seed = seed_for(stage, rep)
    budgets = STAGES[stage]["budgets"]
    stop = max(b for b in budgets if b < 62)
    params, _ = representation(seed, False)
    order = training_order(seed)
    shape = (M, len(budgets))
    paths = np.empty((M, stop), int)
    counts = np.zeros((*shape, len(SUPPORT)), int)
    beta = np.zeros((*shape, 2, 8))
    used, datasets, retries = [], [], []
    for j, cell in enumerate(CELLS):
        train = pool_for("target_train", seed, *cell)
        z = features(params, train.x, "pca")
        paths[j] = review_path(z, order, stop)
        for k, ids in enumerate(paid_sets(paths[j], budgets)):
            counts[j, k, :4], beta[j, k], data = fit_linear_heads(
                z, train.time, train.event, ids, retries
            )
            if data is not None:
                used.append(j * len(budgets) + k)
                datasets.append(data)
    models, eligible, epochs = fit_networks(
        datasets, beta.reshape(-1, 2, 8)[used, 0], seed, PLAN["network"]
    )
    for name, size in SIZES.items():
        dest = np.zeros((*shape, size))
        dest.reshape(-1, size)[used] = models[name]
        params[name] = dest
    counts.reshape(-1, len(SUPPORT))[used, 4] = eligible
    counts.reshape(-1, len(SUPPORT))[used, 5] = epochs
    return params | {"counts": counts, "beta": beta, "paths": paths}, retries


def risk_scores(params, j, x):
    linear = params["beta"][j] @ x.T
    pred = {name: predict(params[name][j], x) for name in SIZES}
    pred["cox"], pred["balanced"] = linear[:, 0], linear[:, 1]
    pred["residual"] += pred["cox"]
    pred["ensemble"] = (pred["strong"] + pred["member1"] + pred["member2"]) / 3
    scores = np.stack([pred[k] for k in MODELS], axis=1)
    require(np.isfinite(scores).all(), "Nonfinite predictor")
    return scores.reshape(-1, len(x))


def evaluate(stage, rep, params):
    seed = seed_for(stage, rep)
    budgets = STAGES[stage]["budgets"]
    shape = (len(budgets), len(MODELS))
    rows = []
    for j, (condition, noise, rare) in enumerate(CELLS):
        test = pool_for("target_test", seed, condition, noise, rare)
        scores = risk_scores(params, j, features(params, test.x, "pca"))
        complete = truth_scores(test.truth, scores).reshape(shape)
        obs = strict_c(test.time, test.event, scores).reshape(shape)
        results = np.concatenate([complete, obs], axis=1)
        require(np.all((results >= 0) & (results <= 1)), "Unscorable test")
        for k, b in enumerate(budgets):
            row = {
                "rep": rep,
                "seed": seed,
                "condition": condition,
                "noise": noise,
                "rare": rare,
                "budget": b,
            }
            row.update(zip(SUPPORT, params["counts"][j, k].tolist(), strict=True))
            row.update(zip(SCORES, results[k].tolist(), strict=True))
            rows.append(row)
    return rows


def score_bytes(stage, rep, params):
    raw = csv_bytes(evaluate(stage, rep, params))
    return raw if rep == 1 else raw.split(b"\n", 1)[1]


def archive(stage, rep):
    return OUT / stage / "weights" / f"{rep:03d}.npz"


def load_weights(stage, rep):
    with np.load(archive(stage, rep), allow_pickle=False) as handle:
        params = dict(handle)
    shape = (M, len(STAGES[stage]["budgets"]))
    require(
        all(np.isfinite(v).all() for v in params.values())
        and params["counts"].shape == (*shape, len(SUPPORT))
        and params["beta"].shape == (*shape, 2, 8)
        and all(params[k].shape == (*shape, n) for k, n in SIZES.items()),
        "Invalid archive",
    )
    return params


def run_one(rep, *, stage):
    params, retries = fit_rep(stage, rep)
    path = archive(stage, rep)
    tmp = path.with_suffix(f".{os.getpid()}.npz")
    np.savez(tmp, **params)
    tmp.replace(path)
    frozen = load_weights(stage, rep)
    check_equal(params, frozen)
    log = {"rep": rep, "seed": seed_for(stage, rep), "sha256": sha(path), "retries": retries}
    return score_bytes(stage, rep, frozen), log


def json_bytes(obj):
    return (json.dumps(obj, sort_keys=True, allow_nan=False, indent=2) + "\n").encode()


def selection_record():
    path = OUT / DEV / "results.csv"
    manifest = OUT / DEV / "manifest.json"
    meta = json.loads(manifest.read_text())
    require(
        meta["inputs"] == inputs()
        and meta["results"] == sha(path)
        and len(meta["logs"]) == STAGES[DEV]["draws"],
        "Development evidence changed",
    )
    scores, _ = read_arrays(path, DEV)
    return select(scores) | {"development_sha256": sha(path), "manifest_sha256": sha(manifest)}


def locked_choice():
    require(LOCK.is_file(), "Complete development before evaluation")
    record = selection_record()
    require(LOCK.read_bytes() == json_bytes(record), "Development selection changed")
    return record["selected"], sha(LOCK)


def run(stage, workers):
    require(stage in STAGES and 1 <= workers <= 10, "Invalid stage or worker count")
    frozen = inputs()
    choice, lock_hash = locked_choice() if stage == EVAL else (None, None)
    folder = OUT / stage
    (folder / "weights").mkdir(parents=True, exist_ok=True)
    path = folder / "results.csv"
    tmp = path.with_suffix(".partial")
    n = STAGES[stage]["draws"]
    logs = []
    start = perf_counter()
    with tmp.open("wb") as stream, ProcessPoolExecutor(max_workers=workers) as pool:
        for raw, log in pool.map(partial(run_one, stage=stage), range(1, n + 1)):
            stream.write(raw)
            logs.append(log)
            if len(logs) % 20 == 0:
                print(f"{stage} {len(logs)}/{n} in {perf_counter() - start:.1f}s", flush=True)
    require(inputs() == frozen and len(logs) == n, "Incomplete or changed study")
    scores, _ = read_arrays(tmp, stage)
    if stage == EVAL:
        require(locked_choice() == (choice, lock_hash), "Choice changed during evaluation")
        (folder / "contrasts.csv").write_bytes(csv_bytes(comparisons(scores, choice)))
    tmp.replace(path)
    meta = {"inputs": frozen, "logs": logs, "results": sha(path), "selection": lock_hash}
    (folder / "manifest.json").write_bytes(json_bytes(meta))
    if stage == DEV:
        record = selection_record()
        LOCK.write_bytes(json_bytes(record))
        print("Development selection locked", record["selected"], sha(LOCK), flush=True)
    else:
        print("Completed held-out comparisons for", choice, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=tuple(STAGES))
    parser.add_argument("--workers", type=int, default=5)
    args = parser.parse_args()
    run(args.stage, args.workers)
