"""Step 11. Matched synthetic acquisition, frozen before independent target evaluation."""

import argparse
import csv
import io
import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from time import perf_counter

import numpy as np

from .acquisition import Vault, kernel
from .active_policy import POLICIES, PREFIX, select
from .pretraining import CFG as EARLIER
from .pretraining import (
    SUP,
    head,
    learn_features,
    require,
    sha,
    source_features,
    supported,
    training_order,
)
from .pretraining_net import encode
from .simulation import strict_c
from .synthetic import ROOT, generate

OUT = ROOT / "runs/active"
CFG = ROOT / "configs/active.json"
PLAN = json.loads(CFG.read_text())
N = PLAN["primary_replications"]
MATCH = PLAN["matched_replications"]
BUDGETS = (25, 38)
KEYS = (
    "pca/nonlinear",
    "pca/linear",
    "pca/null",
    "masked/nonlinear",
    "masked/linear",
    "masked/null",
)


def inputs():
    require(
        PLAN == json.loads(CFG.read_text())
        and PLAN["primary"] == ["pca", "nonlinear", "proposed", 38]
        and PLAN["budgets"] == [25, 38, 62]
        and PLAN["policies"] == list(POLICIES)
        and PLAN["prefix"] == PREFIX == 13
        and (N, MATCH) == (400, 100)
        and PLAN["base_seed"] == 951700
        and (PLAN["minimum_gain"], PLAN["mean_loss_margin"], PLAN["large_loss"])
        == (0.005, 0.01, 0.02)
        and PLAN["external_scoring"] is False,
        "Unexpected study settings",
    )
    paths = [
        CFG,
        EARLIER,
        SUP,
        ROOT / "docs/active_protocol.md",
        ROOT / "uv.lock",
        *(
            Path(__file__).with_name(k + ".py")
            for k in (
                "active",
                "active_policy",
                "ordering_policy",
                "pretraining",
                "pretraining_net",
                "transfer_net",
                "simulation",
                "synthetic",
                "acquisition",
                "survival",
            )
        ),
    ]
    return {str(p.relative_to(ROOT)): sha(p) for p in paths}


def seed_for(rep):
    require(type(rep) is int and 1 <= rep <= N, "Invalid replication")
    return PLAN["base_seed"] + rep


def settings(rep):
    return KEYS if rep <= MATCH else KEYS[:1]


def representation(seed, paired):
    """Fit both encoders on features alone when required. PCA is identical on either route."""
    raw = source_features("source_train", seed)
    if paired:
        valid = source_features("source_valid", seed)
        weights, trace = learn_features(raw, valid, seed + 4_000_000)
        return {k: v for k, v in weights.items() if not k.startswith("random_encoder")}, trace
    center = raw.mean(axis=0)
    x = raw - center
    _, vectors = np.linalg.eigh(x.T @ x)
    components = vectors[:, -8:]
    z = x @ components
    return {
        "center": center,
        "components": components,
        "pca_mean": z.mean(axis=0),
        "pca_sd": z.std(axis=0),
    }, None


def features(params, x, kind):
    require(
        kind in ("pca", "masked") and x.ndim == 2 and x.shape[1] == 64, "Invalid representation"
    )
    if kind == "pca":
        raw = (x - params["center"]) @ params["components"]
    else:
        raw = encode(tuple(params[f"masked_{k}"] for k in range(4)), x)
    return (raw - params[kind + "_mean"]) / params[kind + "_sd"]


def fit_head(x, t, d, ids, retries):
    """Canonical row order and only paid rows at this budget."""
    idx = np.sort(ids)
    if not supported(t[idx], d[idx]):
        return np.zeros(8), 1
    return head(x[idx], t[idx], d[idx], retries), 0


def acquire(x, t, d, order, retries):
    coefficients = []
    decisions = {}
    k = kernel(x)
    for p in POLICIES:
        vault = Vault(t, d)
        ids, log = select(x, vault, order, 38, p)
        require(
            ids.tolist() == vault.paid
            and [q["id"] for q in log] == ids[PREFIX:].tolist()
            and np.array_equal(order[:PREFIX], ids[:PREFIX])
            and len(set(ids)) == 38,
            "Payment chronology failed",
        )
        info = {"order": ids.tolist(), "fallback": [r["fallback"] for r in log]}
        for n in BUDGETS:
            reviewed = ids[:n]
            beta, fail = fit_head(x, t, d, reviewed, retries)
            info[f"events{n}"] = int(d[reviewed].sum())
            info[f"fail{n}"] = fail
            info[f"coverage{n}"] = float(k[:, reviewed].max(axis=1).mean())
            coefficients.append(beta)
        decisions[p] = info
    beta, failed = fit_head(x, t, d, np.arange(len(t)), retries)
    coefficients.append(beta)
    return np.stack(coefficients), {
        "policies": decisions,
        "full_failed": failed,
        "full_events": int(d.sum()),
    }


def fit_rep(rep):
    seed = seed_for(rep)
    params, trace = representation(seed, rep <= MATCH)
    x, labels = generate("target_train", seed)
    x = x.round(7)
    order = training_order(seed)
    log = {"rep": rep, "seed": seed, "settings": {}, "retries": [], "reconstruction": trace}
    for key in settings(rep):
        kind, world = key.split("/")
        train = features(params, x, kind)
        params[key.replace("/", "_")], log["settings"][key] = acquire(
            train, *labels[world], order, log["retries"]
        )
    return params, log


def checkpoint(rep):
    return OUT / "weights" / f"{rep:03d}.npz"


def load_weights(rep):
    with np.load(checkpoint(rep), allow_pickle=False) as handle:
        weights = dict(handle)
    require(all(np.isfinite(v).all() for v in weights.values()), "Invalid fitted parameters")
    return weights


def rows_for(rep, key, log, cs):
    kind, world = key.split("/")
    history = log["settings"][key]
    group = history["policies"]
    rows = []
    for j, p in enumerate(POLICIES):
        item = group[p]
        row = {
            "rep": rep,
            "seed": seed_for(rep),
            "representation": kind,
            "world": world,
            "policy": p,
        }
        for s, n in enumerate(BUDGETS):
            ids = set(item["order"][PREFIX:n])
            proposed = set(group["proposed"]["order"][PREFIX:n])
            row.update(
                {
                    f"c{n}": float(cs[2 * j + s]),
                    f"events{n}": item[f"events{n}"],
                    f"fail{n}": item[f"fail{n}"],
                    f"coverage{n}": item[f"coverage{n}"],
                    f"fallback{n}": sum(item["fallback"][: n - PREFIX]),
                    f"overlap{n}": len(ids & proposed) / (n - PREFIX),
                }
            )
        row.update(
            full=float(cs[-1]),
            full_events=history["full_events"],
            full_failed=history["full_failed"],
        )
        rows.append(row)
    return rows


def evaluate(rep, params, log):
    # The target test set enters only here, after all acquisition and fitting is complete.
    x, labels = generate("target_test", seed_for(rep))
    x = x.round(7)
    rows = []
    for key in settings(rep):
        kind, world = key.split("/")
        z = features(params, x, kind)
        coef = params[key.replace("/", "_")]
        require(coef.shape == (2 * len(POLICIES) + 1, 8), "Missing predictions")
        pred = coef @ z.T
        require(np.isfinite(pred).all(), "Nonfinite predictions")
        cs = strict_c(*labels[world], pred)
        require(np.isfinite(cs).all() and ((cs >= 0) & (cs <= 1)).all(), "Unscorable test cohort")
        rows.extend(rows_for(rep, key, log, cs))
    return rows


def run_one(rep):
    params, log = fit_rep(rep)
    path = checkpoint(rep)
    tmp = path.with_suffix(f".{os.getpid()}.npz")
    np.savez(tmp, **params)
    tmp.replace(path)
    saved = load_weights(rep)
    require(
        saved.keys() == params.keys()
        and all(np.array_equal(saved[k], a) for k, a in params.items()),
        "Saved weights mismatch",
    )
    log["sha256"] = sha(path)
    return evaluate(rep, saved, log), log


def csv_bytes(rows):
    stream = io.StringIO()
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode("ascii")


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
            if len(logs) % 20 == 0:
                print(
                    f"{len(logs)}/{N} draws, {len(rows):,} trajectories in {perf_counter() - start:.1f}s",
                    flush=True,
                )
    require(
        len(rows) == len(POLICIES) * (N + MATCH * (len(KEYS) - 1))
        and len(logs) == N
        and inputs() == locked,
        "Incomplete or changed study",
    )
    (OUT / "results.csv").write_bytes(csv_bytes(rows))
    manifest = {"inputs": locked, "logs": logs, "results": sha(OUT / "results.csv")}
    (OUT / "manifest.json").write_text(json.dumps(manifest, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=5)
    run(parser.parse_args().workers)
