"""Matched synthetic decomposition of the Step 11 review selector, with frozen checkpoints."""

import argparse
import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.special import ndtr

from .ablation_policy import (
    ADAPTIVE,
    ADDITIONAL,
    BLIND,
    FACTORS,
    POLICIES,
    STATIC,
    select,
    static_precision,
)
from .acquisition import Vault
from .active import csv_bytes, features, fit_head, representation
from .active_analysis import check_head
from .active_policy import PREFIX, fit_clock
from .adaptivity import BUDGET, SIZE, check_equal
from .adaptivity import inputs as prior_inputs
from .adaptivity_data import PLAN as STRESS
from .adaptivity_data import make_pool, truth_scores
from .pretraining import require, sha, training_order
from .simulation import strict_c
from .synthetic import ROOT, SPLITS

OUT = ROOT / "runs/ablation"
CFG = ROOT / "configs/ablation.json"
PLAN = json.loads(CFG.read_text())
CASES = tuple(PLAN["conditions"])
CHECKS = tuple(PLAN["diagnostics"])
N = PLAN["draws"]
A = POLICIES.index(ADAPTIVE)
S = POLICIES.index(STATIC)


def inputs():
    require(
        PLAN == json.loads(CFG.read_text())
        and PLAN["version"] == "factorial-v1"
        and PLAN["base_seed"] == 981700
        and N == 800
        and CASES == ("base", "independent", "selective")
        and PLAN["factors"] == list(FACTORS)
        and PLAN["additional"] == list(ADDITIONAL)
        and len(POLICIES) == 21
        and PLAN["prefix"] == PREFIX == 13
        and PLAN["reviews"] == BUDGET == 38
        and PLAN["pool"] == SIZE == 62
        and PLAN["test"] == SPLITS["target_test"] == 2000
        and CHECKS == (13, 25, 37)
        and PLAN["endpoint"] == "truth"
        and PLAN["contrasts"] == len(CASES) * (len(FACTORS) + 1) == 15
        and PLAN["family_alpha"] == 0.05
        and PLAN["external_scoring"] is False,
        "Unexpected Step 13 protocol",
    )
    paths = [
        CFG,
        ROOT / "docs/ablation_protocol.md",
        Path(__file__),
        Path(__file__).with_name("ablation_policy.py"),
    ]
    return prior_inputs() | {str(p.relative_to(ROOT)): sha(p) for p in paths}


def seed_for(rep):
    require(type(rep) is int and 1 <= rep <= N, "Invalid draw")
    return PLAN["base_seed"] + rep


def observations(split, seed):
    """All three censoring mechanisms share X and true times within each split."""
    pool = make_pool(split, seed, "000")
    selective = make_pool(split, seed, "010")
    require(
        np.array_equal(pool.truth, selective.truth) and np.array_equal(pool.x, selective.x),
        "Changed profiles across conditions",
    )
    index = list(SPLITS).index(split)
    z = np.random.default_rng([seed, index, 20]).normal(size=len(pool.x))
    censor = pool.censor / (1 + np.exp(STRESS["selectivity"] * z))
    labels = {
        "base": (pool.time, pool.event),
        "independent": (np.minimum(pool.truth, censor), pool.truth <= censor),
        "selective": (selective.time, selective.event),
    }
    return pool.x, labels


def acquire(z, t, d, order, retries):
    """Each limited policy has its own paid records. A different set changes future queries."""
    orders, flags, coefs, failed = [], [], [], []
    for policy in POLICIES[:-1]:
        vault = Vault(t, d)
        paid, history = select(z, vault, order, BUDGET, policy)
        require(
            vault.paid == paid.tolist() and [q["id"] for q in history] == paid[PREFIX:].tolist(),
            "Changed payment order",
        )
        orders.append(paid)
        flags.append([q["fallback"] for q in history])
    for paid in [*orders, order]:
        b, fail = fit_head(z, t, d, paid, retries)
        coefs.append(b)
        failed.append(fail)
    return {
        "ids": np.stack(orders),
        "flags": np.array(flags),
        "coef": np.stack(coefs),
        "failed": np.array(failed),
    }


def fit_rep(rep):
    seed = seed_for(rep)
    params, _ = representation(seed, False)
    x, labels = observations("target_train", seed)
    z, order = features(params, x, "pca"), training_order(seed)
    retries = []
    for key in CASES:
        hist = acquire(z, *labels[key], order, retries)
        params.update({key + "_" + name: value for name, value in hist.items()})
    return params, retries


def checkpoint(rep):
    return OUT / "weights" / f"{rep:03d}.npz"


def load_weights(rep):
    with np.load(checkpoint(rep), allow_pickle=False) as weights:
        params = dict(weights)
    require(all(np.isfinite(v).all() for v in params.values()), "Invalid parameters")
    return params


def histories(params, key, order):
    ids, flags = params[key + "_ids"], params[key + "_flags"]
    require(
        ids.shape == (len(POLICIES) - 1, BUDGET)
        and np.issubdtype(ids.dtype, np.integer)
        and np.all((0 <= ids) & (ids < SIZE))
        and all(len(set(row)) == BUDGET for row in ids)
        and np.all(ids[:, :PREFIX] == order[:PREFIX])
        and np.array_equal(ids[POLICIES.index("random")], order[:BUDGET])
        and flags.shape == (len(ids), BUDGET - PREFIX)
        and flags.dtype == bool
        and not flags[POLICIES.index("random")].any()
        and params[key + "_coef"].shape == (len(POLICIES), 8)
        and params[key + "_failed"].shape == (len(POLICIES),)
        and np.isin(params[key + "_failed"], (0, 1)).all(),
        "Invalid saved review histories",
    )
    idx = [POLICIES.index(p) for p in BLIND]
    require(np.array_equal(ids[idx], params["base_ids"][idx]), "Changed feature-only order")
    return [*ids, order]


def complete_test(seed):
    """Evaluator only. Reconstruct the latent log rate and check it against generated times."""
    index = list(SPLITS).index("target_test")
    n = SPLITS["target_test"]
    factors = np.random.default_rng([seed, index, 0]).normal(size=(n, 8))
    a, b, c, d = factors[:, :4].T
    eta = 0.7 * a - 0.4 * b + 0.8 * np.tanh(c) * np.tanh(d)
    event = np.random.default_rng([seed, index, 4]).exponential(size=n) * np.exp(-eta)
    require(
        np.array_equal(event, make_pool("target_test", seed, "000").truth)
        and np.all(eta[::2] != eta[1::2]),
        "Invalid simulated test rates",
    )
    return event, eta


def brier(probability, outcome):
    p, y = np.asarray(probability), np.asarray(outcome)
    require(
        p.shape == y.shape and p.size and np.all((p >= 0) & (p <= 1)) and np.isin(y, (0, 1)).all(),
        "Invalid Brier inputs",
    )
    return float(np.mean((p - y.astype(float)) ** 2))


def diagnostics(train, t, d, test, event, eta):
    """Only the paid prefix supplies estimates. Test labels and latent rates enter scoring."""
    x = np.column_stack((np.ones(len(train)), train))
    z = np.column_stack((np.ones(len(test)), test))
    beta, h = fit_clock(x, t, d)
    gamma, _ = fit_clock(x, t, ~d)
    rates = np.exp(z @ beta)
    q = rates / (rates + np.exp(z @ gamma))
    pooled = (float(d.sum()) + 0.5) / (len(d) + 1)
    diff = z[::2] - z[1::2]
    higher = eta[::2] > eta[1::2]

    def score(precision):
        variance = np.sum((diff @ np.linalg.inv(precision)) * diff, axis=1)
        require(np.all(variance > 0), "Nonpositive pair variance")
        return brier(ndtr((diff @ beta) / np.sqrt(variance)), higher)

    return {
        "paid_events": int(d.sum()),
        "test_events": int(event.sum()),
        "forecast_mean": float(q.mean()),
        "pooled_mean": pooled,
        "event_brier": brier(q, event),
        "pooled_brier": brier(np.full(len(test), pooled), event),
        "pair_brier": score(h),
        "static_brier": score(static_precision(x)),
    }


def evaluate(rep, params, *, verify=False):
    seed = seed_for(rep)
    order = training_order(seed)
    x, train = observations("target_train", seed)
    xt, test = observations("target_test", seed)
    z = features(params, x, "pca")
    held = features(params, xt, "pca")
    truth, eta = complete_test(seed)
    rows, checks = [], []
    for key in CASES:
        ids = histories(params, key, order)
        beta, failed, flags = (params[key + "_" + k] for k in ("coef", "failed", "flags"))
        t, d = train[key]
        pred = beta @ held.T
        require(np.isfinite(pred).all(), "Invalid predictions")
        full_c, observed = truth_scores(truth, pred), strict_c(*test[key], pred)
        require(np.all((observed >= 0) & (observed <= 1)), "Unscorable observed test set")
        header = {"rep": rep, "seed": seed, "condition": key}
        for i, (policy, paid) in enumerate(zip(POLICIES, ids, strict=True)):
            if verify:
                check_head(z, t, d, paid, beta[i], failed[i])
            limited = policy != "full"
            bought = set(paid[PREFIX:])
            rows.append(
                {
                    **header,
                    "policy": policy,
                    "budget": len(paid),
                    "truth": float(full_c[i]),
                    "observed": float(observed[i]),
                    "events": int(d[paid].sum()),
                    "failed": int(failed[i]),
                    "fallback": int(flags[i].sum()) if limited else 0,
                    "overlap_static": len(bought.intersection(ids[S][PREFIX:])) if limited else "",
                    "overlap_adaptive": len(bought.intersection(ids[A][PREFIX:]))
                    if limited
                    else "",
                }
            )
        for n in CHECKS:
            paid = ids[A][:n]
            errors = diagnostics(z[paid], t[paid], d[paid], held, test[key][1], eta)
            checks.append({**header, "reviews": n, **errors})
    return rows, checks


def run_one(rep):
    params, retries = fit_rep(rep)
    path = checkpoint(rep)
    tmp = path.with_suffix(f".{os.getpid()}.npz")
    np.savez(tmp, **params)
    tmp.replace(path)
    saved = load_weights(rep)
    check_equal(params, saved)
    log = {"rep": rep, "seed": seed_for(rep), "retries": retries, "sha256": sha(path)}
    return *evaluate(rep, saved), log


def run(workers):
    require(1 <= workers <= 10, "Choose 1 to 10 workers")
    locked = inputs()
    (OUT / "weights").mkdir(parents=True, exist_ok=True)
    start = perf_counter()
    rows, checks, logs = [], [], []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for scores, errors, log in pool.map(run_one, range(1, N + 1)):
            rows.extend(scores)
            checks.extend(errors)
            logs.append(log)
            if len(logs) % 25 == 0:
                print(f"{len(logs)}/{N} draws in {perf_counter() - start:.1f}s", flush=True)
    require(
        len(rows) == len(POLICIES) * N * len(CASES)
        and len(checks) == len(CHECKS) * N * len(CASES)
        and len(logs) == N
        and inputs() == locked,
        "Incomplete or changed study",
    )
    manifest = {"inputs": locked, "logs": logs}
    for name, table in (("results", rows), ("diagnostics", checks)):
        path = OUT / (name + ".csv")
        path.write_bytes(csv_bytes(table))
        manifest[name] = sha(path)
    (OUT / "manifest.json").write_text(json.dumps(manifest, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=5)
    run(parser.parse_args().workers)
