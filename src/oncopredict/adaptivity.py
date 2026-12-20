"""Step 12. Matched stress experiment with frozen Step 11 policies and models."""

import argparse
import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from time import perf_counter

import numpy as np

from .acquisition import Vault
from .active import csv_bytes, features, fit_head, representation
from .active import inputs as prior_inputs
from .active_analysis import check_head
from .active_policy import PREFIX, select
from .adaptivity_data import CFG, PLAN, SCENARIOS, make_pool, subgroup_scores, truth_scores
from .pretraining import require, sha, training_order
from .simulation import strict_c
from .synthetic import ROOT, SPLITS

OUT = ROOT / "runs/adaptivity"
N = PLAN["replications"]
POLICIES = tuple(PLAN["policies"])
BUDGET = PLAN["reviews"]
SIZE = SPLITS["target_train"]
FACTORS = tuple(PLAN["factors"])
REFITS = (1, 400, 401, 800)


def inputs():
    require(
        PLAN == json.loads(CFG.read_text())
        and PLAN["version"] == "stress-v1"
        and PLAN["base_seed"] == 961700
        and N == 800
        and PLAN["prefix"] == PREFIX == 13
        and SIZE == PLAN["pool"] == 62
        and BUDGET == 38
        and SPLITS["target_test"] == PLAN["test"] == 2000
        and POLICIES == ("random", "static", "proposed", "full")
        and FACTORS == ("noise", "selective", "rare")
        and (PLAN["noise_sd"], PLAN["selectivity"]) == (1.5, 1.6)
        and (PLAN["rare_probability"], PLAN["rare_shift"], PLAN["rare_log_hazard"])
        == (0.05, 1.75, 1.5)
        and PLAN["primary"] == "truth"
        and (PLAN["minimum_gain"], PLAN["large_loss"]) == (0.005, 0.02)
        and PLAN["family_alpha"] == 0.05
        and PLAN["contrasts"] == len(SCENARIOS) + len(FACTORS) == 11
        and PLAN["external_scoring"] is False,
        "Unexpected Step 12 protocol",
    )
    paths = [
        CFG,
        ROOT / "docs/adaptivity_protocol.md",
        Path(__file__),
        Path(__file__).with_name("adaptivity_data.py"),
        Path(__file__).with_name("active_analysis.py"),
    ]
    return prior_inputs() | {str(p.relative_to(ROOT)): sha(p) for p in paths}


def seed_for(rep):
    require(type(rep) is int and 1 <= rep <= N, "Invalid draw")
    return PLAN["base_seed"] + rep


def checkpoint(rep):
    return OUT / "weights" / f"{rep:03d}.npz"


def load_weights(rep):
    with np.load(checkpoint(rep), allow_pickle=False) as handle:
        params = dict(handle)
    require(all(np.isfinite(v).all() for v in params.values()), "Invalid archive")
    return params


def fit_condition(z, time, event, order, retries):
    """Selection receives only the feature matrix, a paid query interface and the order."""
    sequences, betas, fallback = [], [], []
    for policy in POLICIES[:-1]:
        vault = Vault(time, event)
        ids, history = select(z, vault, order, BUDGET, policy)
        require(
            vault.paid == ids.tolist()
            and np.array_equal(ids[:PREFIX], order[:PREFIX])
            and [x["id"] for x in history] == ids[PREFIX:].tolist(),
            "Invalid review chronology",
        )
        sequences.append(ids)
        fallback.append([step["fallback"] for step in history])
    failed = []
    for ids in [*sequences, order]:
        beta, unsupported = fit_head(z, time, event, ids, retries)
        betas.append(beta)
        failed.append(unsupported)
    return {
        "ids": np.stack(sequences),
        "fallback": np.array(fallback),
        "coef": np.stack(betas),
        "failed": np.array(failed),
    }


def fit_rep(rep):
    seed = seed_for(rep)
    params, _ = representation(seed, False)
    order = training_order(seed)
    retries = []
    for key in SCENARIOS:
        pool = make_pool("target_train", seed, key)
        z = features(params, pool.x, "pca")
        hist = fit_condition(z, pool.time, pool.event, order, retries)
        params.update({key + "_" + name: value for name, value in hist.items()})
    return params, retries


def histories(params, key, order):
    """A full review sees the entire permutation. The prefix counts against every budget."""
    ids, flags = params[key + "_ids"], params[key + "_fallback"]
    require(
        ids.shape == (len(POLICIES) - 1, BUDGET)
        and np.issubdtype(ids.dtype, np.integer)
        and np.all((0 <= ids) & (ids < SIZE))
        and all(len(set(row)) == BUDGET for row in ids)
        and np.all(ids[:, :PREFIX] == order[:PREFIX])
        and np.array_equal(ids[0], order[:BUDGET])
        and flags.shape == (len(POLICIES) - 1, BUDGET - PREFIX)
        and flags.dtype == bool
        and not flags[0].any()
        and params[key + "_coef"].shape == (len(POLICIES), 8)
        and params[key + "_failed"].shape == (len(POLICIES),)
        and np.isin(params[key + "_failed"], (0, 1)).all(),
        "Invalid saved orders or coefficients",
    )
    # Flipping follow-up alone cannot change either outcome-blind order.
    counterpart = key[0] + "0" + key[2]
    require(np.array_equal(ids[:2], params[counterpart + "_ids"][:2]), "Static order changed")
    return [*ids, order]


def evaluate(rep, params, *, verify=False):
    """Only called after all orders and fits for this draw have been saved."""
    seed = seed_for(rep)
    order = training_order(seed)
    rows = []
    for key in SCENARIOS:
        ids = histories(params, key, order)
        beta, failed = params[key + "_coef"], params[key + "_failed"]
        train = make_pool("target_train", seed, key)
        if verify:
            z = features(params, train.x, "pca")
            for i, paid in enumerate(ids):
                check_head(z, train.time, train.event, paid, beta[i], failed[i])
        test = make_pool("target_test", seed, key)
        pred = beta @ features(params, test.x, "pca").T
        require(np.isfinite(pred).all(), "Nonfinite test rankings")
        truth = truth_scores(test.truth, pred)
        observed = strict_c(test.time, test.event, pred)
        require(np.all((0 <= observed) & (observed <= 1)), "Unscorable test follow-up")
        groups = None
        if key[2] == "1":
            groups = subgroup_scores(test.truth, test.rare, pred, overall=truth)
        n = len(test.time)
        require(len(np.unique(test.time)) == n, "Tied follow-up times")
        pairs = int(test.event[np.argsort(test.time)] @ np.arange(n - 1, -1, -1))
        for i, (policy, paid) in enumerate(zip(POLICIES, ids, strict=True)):
            limited = policy != "full"
            rows.append(
                {
                    "rep": rep,
                    "seed": seed,
                    "scenario": key,
                    "policy": policy,
                    "budget": len(paid),
                    "truth": float(truth[i]),
                    "observed": float(observed[i]),
                    "events": int(train.event[paid].sum()),
                    "failed": int(failed[i]),
                    "rare_pool": int(train.rare.sum()),
                    "rare_paid": int(train.rare[paid].sum()),
                    "rare_test": int(test.rare.sum()),
                    "rare_within": float(groups[0][i]) if groups else "",
                    "common_within": float(groups[1][i]) if groups else "",
                    "cross": float(groups[2][i]) if groups else "",
                    "observed_pairs": pairs,
                    "fallback": int(params[key + "_fallback"][i].sum()) if limited else 0,
                    "overlap_static": len(set(paid[PREFIX:]) & set(ids[1][PREFIX:]))
                    if limited
                    else "",
                }
            )
    return rows


def run_one(rep):
    params, retries = fit_rep(rep)
    path = checkpoint(rep)
    tmp = path.with_suffix(f".{os.getpid()}.npz")
    np.savez(tmp, **params)
    tmp.replace(path)
    saved = load_weights(rep)
    check_equal(params, saved)
    log = {"rep": rep, "seed": seed_for(rep), "retries": retries, "sha256": sha(path)}
    return evaluate(rep, saved), log


def check_equal(params, saved):
    require(
        params.keys() == saved.keys()
        and all(np.array_equal(saved[k], v) for k, v in params.items()),
        "Saved parameters or review orders differ",
    )


def run(workers):
    require(1 <= workers <= 10, "Choose 1 to 10 workers")
    locked = inputs()
    (OUT / "weights").mkdir(parents=True, exist_ok=True)
    start = perf_counter()
    rows, logs = [], []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for results, log in pool.map(run_one, range(1, N + 1)):
            rows.extend(results)
            logs.append(log)
            if len(logs) % 50 == 0:
                print(f"{len(logs)}/{N} paired draws in {perf_counter() - start:.1f}s", flush=True)
    require(
        len(rows) == len(POLICIES) * N * len(SCENARIOS) and len(logs) == N and inputs() == locked,
        "Incomplete or changed experiment",
    )
    (OUT / "results.csv").write_bytes(csv_bytes(rows))
    manifest = {"inputs": locked, "logs": logs, "results": sha(OUT / "results.csv")}
    (OUT / "manifest.json").write_text(json.dumps(manifest, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=5)
    run(parser.parse_args().workers)
