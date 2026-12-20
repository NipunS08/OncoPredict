"""Fit and archive five survival models per reviewed subset, using fictional data only."""

import argparse
import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from time import perf_counter

import numpy as np

from .acquisition import Vault
from .active import csv_bytes, features, fit_head, representation
from .active_policy import PREFIX
from .active_policy import select as static_select
from .adaptivity import check_equal
from .adaptivity_data import truth_scores
from .blend import inputs as previous_inputs
from .blend import pool_for
from .forecast_policy import select as pooled_select
from .pretraining import SETTINGS, require, sha, training_order
from .ranking_rank import fit_linear, init, pairs, predict, train_networks
from .ranking_stats import (
    BUDGETS,
    CELLS,
    CFG,
    CHECKPOINTS,
    PLAN,
    POLICIES,
    SCORES,
    SUPPORT,
    N,
    differences,
    interval,
    read_arrays,
    seed_for,
)
from .simulation import strict_c
from .synthetic import ROOT

OUT = ROOT / "runs/ranking"
LAST = BUDGETS[-2]
M, K = len(CELLS), len(CHECKPOINTS)


def inputs():
    """Pin the decision rules and reuse the validated synthetic generator and policies."""
    protocol = ROOT / "docs/ranking_protocol.md"
    require(
        sha(CFG) == "6746e34f806101f1a66bd1bdb0951477dc1ea4ba5092c9785d3d0c4bc926ce38"
        and sha(protocol) == "a2aac21006cdfbcf2134cdae17984f1b82d26ee8eca7957fea92d4358022d748"
        and PLAN == json.loads(CFG.read_text())
        and SETTINGS["ridge"] == PLAN["penalty"] == 1
        and PLAN["external_scoring"] is False
        and (M, K, PREFIX, LAST) == (12, 13, 13, 50),
        "Unexpected Step 18 design",
    )
    files = [
        CFG,
        protocol,
        Path(__file__),
        Path(__file__).with_name("ranking_rank.py"),
        Path(__file__).with_name("ranking_stats.py"),
    ]
    return previous_inputs() | {str(p.relative_to(ROOT)): sha(p) for p in files}


def acquire(z, t, d, order):
    """Finish each purchase path once. The downstream objectives cannot change selection."""
    paths = []
    for policy in POLICIES:
        vault = Vault(t, d)
        selector = pooled_select if policy == "pooled" else static_select
        idx, log = selector(z, vault, order, LAST, policy)
        require(
            idx.tolist() == vault.paid
            and len(set(idx)) == LAST
            and np.array_equal(idx[:PREFIX], order[:PREFIX])
            and [r["id"] for r in log] == idx[PREFIX:].tolist(),
            "Broken review chronology",
        )
        paths.append(idx)
    require(np.array_equal(paths[0], order[:LAST]), "Random review order changed")
    return np.stack(paths)


def subsets(paths, order):
    for budget, policy in CHECKPOINTS:
        path = order if policy in ("prefix", "full") else paths[POLICIES.index(policy)]
        yield np.sort(path[:budget])


def fit_subset(z, t, d, ids, retries):
    """Build all three objectives from the same paid data, then queue supported neural fits."""
    x, time, event = z[ids], t[ids], d[ids]
    require(len(np.unique(time)) == len(ids), "Cox requires distinct follow-up times")
    i, _, _ = pairs(time, event)
    beta = np.zeros((3, 8))
    beta[0], failed = fit_head(x, time, event, np.arange(len(ids)), retries)
    require(failed == int(event.sum() < 3 or not len(i)), "Support differs between objectives")
    counts = [int(event.sum()), len(i), len(np.unique(i)), failed]
    if failed:
        return counts, beta, None
    for k, balanced in enumerate((False, True), 1):
        beta[k] = fit_linear(x, time, event, balanced, PLAN["penalty"])
    return counts, beta, (x, time, event)


def fit_rep(rep):
    seed = seed_for(rep)
    params, _ = representation(seed, False)
    order = training_order(seed)
    paths = np.empty((M, len(POLICIES), LAST), int)
    counts = np.empty((M, K, len(SUPPORT)), int)
    beta = np.empty((M, K, 3, 8))
    nets = np.zeros((2, M * K, 80))
    datasets, used, retries = [], [], []
    for j, cell in enumerate(CELLS):
        train = pool_for("target_train", seed, *cell)
        z = features(params, train.x, "pca")
        paths[j] = acquire(z, train.time, train.event, order)
        for k, ids in enumerate(subsets(paths[j], order)):
            counts[j, k], beta[j, k], data = fit_subset(z, train.time, train.event, ids, retries)
            if data is not None:
                used.append(j * K + k)
                datasets.append(data)
    nets[:, used, :] = train_networks(datasets, init(seed), **PLAN["network"])
    params.update(paths=paths, counts=counts, beta=beta, nets=nets.reshape(2, M, K, 80))
    return params, retries


def archive(rep):
    return OUT / "weights" / f"{rep:03d}.npz"


def load_weights(rep):
    with np.load(archive(rep), allow_pickle=False) as handle:
        params = dict(handle)
    require(
        all(np.isfinite(v).all() for v in params.values())
        and params["paths"].shape == (M, len(POLICIES), LAST)
        and params["counts"].shape == (M, K, 4)
        and params["beta"].shape == (M, K, 3, 8)
        and params["nets"].shape == (2, M, K, 80),
        "Invalid archived ranking fits",
    )
    return params


def evaluate(rep, params):
    seed = seed_for(rep)
    rows = []
    for j, (condition, noise, rare) in enumerate(CELLS):
        test = pool_for("target_test", seed, condition, noise, rare)
        z = features(params, test.x, "pca")
        linear = params["beta"][j] @ z.T
        neural = predict(params["nets"][:, j], z).transpose(1, 0, 2)
        scores = np.concatenate((linear, neural), axis=1).reshape(-1, len(z))
        require(np.isfinite(scores).all(), "Nonfinite ranking score")
        complete = truth_scores(test.truth, scores).reshape(K, 5)
        observed = strict_c(test.time, test.event, scores).reshape(K, 5)
        result = np.concatenate((complete, observed), axis=1)
        require(np.all((result >= 0) & (result <= 1)), "Unscorable ranking test")
        for k, (budget, policy) in enumerate(CHECKPOINTS):
            row = {
                "rep": rep,
                "seed": seed,
                "condition": condition,
                "noise": noise,
                "rare": rare,
                "budget": budget,
                "policy": policy,
            }
            row.update(zip(SUPPORT, params["counts"][j, k].tolist(), strict=True))
            row.update(zip(SCORES, result[k].tolist(), strict=True))
            rows.append(row)
    return rows


def score_bytes(rep, params):
    raw = csv_bytes(evaluate(rep, params))
    return raw if rep == 1 else raw.split(b"\n", 1)[1]


def run_one(rep):
    params, retries = fit_rep(rep)
    path = archive(rep)
    tmp = path.with_suffix(f".{os.getpid()}.npz")
    np.savez(tmp, **params)
    tmp.replace(path)
    frozen = load_weights(rep)
    check_equal(params, frozen)
    log = {"rep": rep, "seed": seed_for(rep), "retries": retries, "sha256": sha(path)}
    return score_bytes(rep, frozen), log


def run(workers):
    require(1 <= workers <= 10, "Choose 1 to 10 workers")
    locked = inputs()
    (OUT / "weights").mkdir(parents=True, exist_ok=True)
    start = perf_counter()
    path = OUT / "results.csv"
    tmp = path.with_suffix(".partial")
    logs = []
    with tmp.open("wb") as f, ProcessPoolExecutor(max_workers=workers) as pool:
        for raw, log in pool.map(run_one, range(1, N + 1)):
            f.write(raw)
            logs.append(log)
            if len(logs) % 20 == 0:
                print(f"{len(logs)}/{N} draws in {perf_counter() - start:.1f}s", flush=True)
    require(len(logs) == N and inputs() == locked, "Incomplete or modified ranking experiment")
    metrics, _ = read_arrays(tmp)
    paired = [interval(k, v) for k, v in differences(metrics).items()]
    tmp.replace(path)
    (OUT / "contrasts.csv").write_bytes(csv_bytes(paired))
    meta = {
        "inputs": locked,
        "logs": logs,
        "results": sha(path),
        "contrasts": sha(OUT / "contrasts.csv"),
    }
    (OUT / "manifest.json").write_text(json.dumps(meta, sort_keys=True, allow_nan=False) + "\n")
    print(f"Saved {N * M * K:,} reviewed subsets and {len(paired)} comparisons.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=5)
    run(parser.parse_args().workers)
