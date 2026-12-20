"""Out-of-development synthetic validation of the frozen Step 14 selector."""

import argparse
import json
import os
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path
from time import perf_counter

import numpy as np

from .acquisition import Vault
from .active import csv_bytes, features, fit_head, representation
from .active_analysis import check_head
from .active_policy import PREFIX
from .active_policy import select as select_reference
from .adaptivity import check_equal
from .adaptivity_data import PLAN as STRESS
from .adaptivity_data import make_pool, subgroup_scores, truth_scores
from .blend_stats import (
    ACTIVE,
    BUDGETS,
    CELLS,
    CFG,
    CHECKPOINTS,
    CONDITIONS,
    PLAN,
    POLICIES,
    THRESHOLDS,
    N,
    contrasts,
    read_arrays,
    seed_for,
)
from .forecast import inputs as previous_inputs
from .forecast_analysis import sequence_check
from .forecast_policy import RIDGE, select
from .pretraining import require, sha, training_order
from .simulation import strict_c
from .synthetic import ROOT, SPLITS

OUT = ROOT / "runs/blend"
LAST = ACTIVE[-1]
STEPS = LAST - PREFIX
TRACE = ("pooled", "individual", "alpha", "weight")
BLEND = POLICIES.index("blend")
POOLED = POLICIES.index("pooled")


def inputs():
    previous = previous_inputs()
    require(
        PLAN == json.loads(CFG.read_text())
        and PLAN["version"] == "frozen-validation-v1"
        and PLAN["seed_offset"] == 1011700
        and N == 800
        and CONDITIONS == ("base", "independent", "selective")
        and PLAN["noise"] == PLAN["rare"] == [0, 1]
        and len(CELLS) == 12
        and POLICIES == ("random", "static", "pooled", "individual", "blend")
        and BUDGETS == (4, 7, 13, 25, 38, 50, 62)
        and len(CHECKPOINTS) == 19
        and PLAN["prefix"] == PREFIX == 13
        and PLAN["primary_budget"] == 38
        and PLAN["pool"] == SPLITS["target_train"] == 62
        and PLAN["test"] == SPLITS["target_test"] == 2000
        and PLAN["primary_reference"] == "pooled"
        and PLAN["endpoint"] == "truth"
        and THRESHOLDS
        == {
            "pooled": 0.005,
            "static": 0.005,
            "random": 0.005,
            "individual": 0,
            "full": -0.01,
            "selective": 0,
            "joint": 0,
            "area": 0,
            "subgroup": -0.01,
        }
        and (PLAN["alpha"], PLAN["large_loss"], RIDGE) == (0.05, 0.02, 1.0)
        and PLAN["blend_sha256"] == previous["src/oncopredict/forecast_policy.py"]
        and PLAN["oracle"] is False
        and PLAN["external_scoring"] is False,
        "Unexpected design or modified Step 14 blend",
    )
    files = [
        CFG,
        ROOT / "docs/blend_protocol.md",
        Path(__file__),
        Path(__file__).with_name("blend_stats.py"),
        Path(__file__).with_name("forecast_analysis.py"),
    ]
    return previous | {str(p.relative_to(ROOT)): sha(p) for p in files}


def pool_for(split, seed, condition, noise, rare):
    """Cross Step 12 shifts with the Step 13 independent shortening clock."""
    require(
        condition in CONDITIONS
        and type(noise) is int
        and noise in (0, 1)
        and type(rare) is int
        and rare in (0, 1),
        "Unexpected validation condition",
    )
    pool = make_pool(split, seed, f"{noise}{int(condition == 'selective')}{rare}")
    if condition != "independent":
        return pool
    index = list(SPLITS).index(split)
    z = np.random.default_rng([seed, index, 20]).normal(size=len(pool.x))
    censor = pool.censor / (1 + np.exp(STRESS["selectivity"] * z))
    return replace(
        pool, censor=censor, time=np.minimum(pool.truth, censor), event=pool.truth <= censor
    )


def subsets(paths, order):
    """The three initial fits and full review are common, counted once each."""
    return [
        order[:budget] if name in ("prefix", "full") else paths[POLICIES.index(name), :budget]
        for budget, name in CHECKPOINTS
    ]


def acquire(z, t, d, order, retries):
    """Only features and paid outcomes enter selection. Fit each nested subset independently."""
    paths, flags = [], []
    for p in POLICIES:
        vault = Vault(t, d)
        choose = select_reference if p in ("static", "random") else select
        ids, log = choose(z, vault, order, LAST, p)
        require(
            vault.paid == ids.tolist()
            and [r["id"] for r in log] == ids[PREFIX:].tolist()
            and np.array_equal(ids[:PREFIX], order[:PREFIX])
            and len(set(ids)) == LAST,
            "Review chronology failed",
        )
        paths.append(ids)
        flags.append([r["fallback"] for r in log])
        if p == "blend":
            trace = np.array([[r[f] for f in TRACE] for r in log])
    paths = np.stack(paths)
    require(paths[POOLED, PREFIX] == paths[BLEND, PREFIX], "Blend must start pooled")
    fitted = [fit_head(z, t, d, paid, retries) for paid in subsets(paths, order)]
    return {
        "paths": paths,
        "flags": np.array(flags),
        "trace": trace,
        "coef": np.stack([b for b, _ in fitted]),
        "failed": np.array([fail for _, fail in fitted]),
    }


def fit_rep(rep):
    """Finish every acquisition path in this draw before reading any test profiles."""
    seed = seed_for(rep)
    params, _ = representation(seed, False)
    order = training_order(seed)
    retries = []
    records = []
    for cell in CELLS:
        train = pool_for("target_train", seed, *cell)
        records.append(
            acquire(features(params, train.x, "pca"), train.time, train.event, order, retries)
        )
    for key in records[0]:
        params[key] = np.stack([rec[key] for rec in records])
    return params, retries


def archive(rep):
    return OUT / "weights" / f"{rep:03d}.npz"


def load_weights(rep):
    with np.load(archive(rep), allow_pickle=False) as handle:
        params = dict(handle)
    require(all(np.isfinite(v).all() for v in params.values()), "Invalid validation archive")
    return params


def check_paths(params, order, events):
    """Rebuild the evidence available before each of the 37 blend decisions."""
    ids = params["paths"]
    m = len(CELLS)
    require(
        ids.shape == (m, len(POLICIES), LAST)
        and np.issubdtype(ids.dtype, np.integer)
        and np.all((ids >= 0) & (ids < len(order)))
        and np.all(np.diff(np.sort(ids, axis=-1), axis=-1) > 0)
        and np.all(ids[:, :, :PREFIX] == order[:PREFIX])
        and np.all(ids[:, 0] == order[:LAST])
        and np.all(ids[:, BLEND, PREFIX] == ids[:, POOLED, PREFIX])
        and params["flags"].shape == (m, len(POLICIES), STEPS)
        and params["flags"].dtype == bool
        and not params["flags"][:, 0].any()
        and params["trace"].shape == (m, STEPS, len(TRACE))
        and params["coef"].shape == (m, len(CHECKPOINTS), 8)
        and params["failed"].shape == (m, len(CHECKPOINTS))
        and np.isin(params["failed"], (0, 1)).all(),
        "Corrupt checkpoint or order",
    )
    for j, (_, noise, rare) in enumerate(CELLS):
        ref = CELLS.index(("base", noise, rare))
        require(np.array_equal(ids[j, 1], ids[ref, 1]), "Feature-only order changed with follow-up")
    y = np.take_along_axis(events, ids[:, BLEND], axis=1)
    p, r, a, q = params["trace"].transpose(2, 0, 1)
    expected = (np.cumsum(y, axis=1)[:, PREFIX - 1 : -1] + 0.5) / np.arange(PREFIX + 1, LAST + 1)
    require(np.array_equal(p, expected), "Wrong paid event count")
    sequence_check(p, r, a, q, y[:, PREFIX:].astype(float))


def evaluate(rep, params, *, verify=False):
    seed = seed_for(rep)
    order = training_order(seed)
    trains = [pool_for("target_train", seed, *cell) for cell in CELLS]
    check_paths(params, order, np.stack([p.event for p in trains]))
    rows = []
    for j, (condition, noise, rare) in enumerate(CELLS):
        train = trains[j]
        test = pool_for("target_test", seed, condition, noise, rare)
        ids = params["paths"][j]
        beta, failed = params["coef"][j], params["failed"][j]
        paid = subsets(ids, order)
        if verify:
            z = features(params, train.x, "pca")
            for i, chosen in enumerate(paid):
                check_head(z, train.time, train.event, chosen, beta[i], failed[i])
        pred = beta @ features(params, test.x, "pca").T
        require(np.isfinite(pred).all(), "Nonfinite test score")
        truth = truth_scores(test.truth, pred)
        obs = strict_c(test.time, test.event, pred)
        require(np.all((obs >= 0) & (obs <= 1)), "Unscorable observed pairs")
        if rare:
            parts = subgroup_scores(test.truth, test.rare, pred, overall=truth)
        size, test_size = int(train.rare.sum()), int(test.rare.sum())
        for i, (b, p) in enumerate(CHECKPOINTS):
            chosen = paid[i]
            overlap = fallback = 0
            if b in ACTIVE:
                overlap = len(set(chosen[PREFIX:]).intersection(ids[POOLED, PREFIX:b]))
                fallback = int(params["flags"][j, POLICIES.index(p), : b - PREFIX].sum())
            rows.append(
                {
                    "rep": rep,
                    "seed": seed,
                    "condition": condition,
                    "noise": noise,
                    "rare": rare,
                    "budget": b,
                    "policy": p,
                    "truth": float(truth[i]),
                    "observed": float(obs[i]),
                    "events": int(train.event[chosen].sum()),
                    "failed": int(failed[i]),
                    "rare_pool": size,
                    "rare_paid": int(train.rare[chosen].sum()),
                    "rare_test": test_size,
                    "rare_within": float(parts[0][i]) if rare else "",
                    "common_within": float(parts[1][i]) if rare else "",
                    "cross": float(parts[2][i]) if rare else "",
                    "overlap_pooled": overlap if b in ACTIVE else "",
                    "mean_alpha": float(params["trace"][j, : b - PREFIX, 2].mean())
                    if p == "blend"
                    else "",
                    "fallback": fallback,
                }
            )
    return rows


def score_bytes(rep, params, *, verify=False):
    raw = csv_bytes(evaluate(rep, params, verify=verify))
    return raw if rep == 1 else raw.split(b"\n", 1)[1]


def run_one(rep):
    params, retries = fit_rep(rep)
    path = archive(rep)
    tmp = path.with_suffix(f".{os.getpid()}.npz")
    np.savez(tmp, **params)
    tmp.replace(path)
    frozen = load_weights(rep)
    check_equal(params, frozen)
    log = {"rep": rep, "seed": seed_for(rep), "sha256": sha(path), "retries": retries}
    return score_bytes(rep, frozen), log


def run(workers):
    require(1 <= workers <= 10, "Choose 1 to 10 workers")
    locked = inputs()
    (OUT / "weights").mkdir(parents=True, exist_ok=True)
    start = perf_counter()
    path = OUT / "results.csv"
    tmp = path.with_suffix(".partial")
    logs = []
    with tmp.open("wb") as file, ProcessPoolExecutor(max_workers=workers) as pool:
        for raw, log in pool.map(run_one, range(1, N + 1)):
            file.write(raw)
            logs.append(log)
            if len(logs) % 25 == 0:
                print(f"{len(logs)}/{N} draws in {perf_counter() - start:.1f}s", flush=True)
    require(len(logs) == N and inputs() == locked, "Incomplete or changed experiment")
    paired = contrasts(read_arrays(tmp))
    tmp.replace(path)
    (OUT / "contrasts.csv").write_bytes(csv_bytes(paired))
    meta = {
        "inputs": locked,
        "logs": logs,
        "results": sha(path),
        "contrasts": sha(OUT / "contrasts.csv"),
    }
    (OUT / "manifest.json").write_text(json.dumps(meta, sort_keys=True, allow_nan=False) + "\n")
    print(f"Saved {N * len(CELLS) * len(CHECKPOINTS):,} scores and {len(paired)} paired contrasts.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=5)
    run(parser.parse_args().workers)
