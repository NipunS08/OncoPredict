"""Train and save eight survival comparators at seven nested synthetic label budgets."""

import argparse
import csv
import hashlib
import io
import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.optimize import minimize

from .acquisition import Vault
from .pretraining_net import encode, initialize_auto, pretrain
from .simulation import strict_c
from .synthetic import ROOT, SEED, SPLITS, WORLDS, generate
from .transfer_net import _order, _sorted_loss, initialize, predict, train

OUT = ROOT / "runs/pretraining"
CFG = ROOT / "configs/pretraining.json"
SUP = ROOT / "configs/transfer.json"
PLAN = json.loads(CFG.read_text())
SETTINGS = json.loads(SUP.read_text())
N = PLAN["replicates"]
BUDGETS = tuple(PLAN["budgets"])
COUNTS = tuple((62 * b + 99) // 100 for b in BUDGETS)
REPS = ("masked", "random_encoder", "pca")
ARMS = (*REPS, "ridge", "scratch", "supervised", "source_only", "ridge_source")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inputs():
    require(
        PLAN == json.loads(CFG.read_text())
        and SETTINGS == json.loads(SUP.read_text())
        and PLAN["primary"] == ["nonlinear", "masked", "random_encoder", 100]
        and PLAN["secondary_area"] == ["nonlinear", "masked", "pca", 20, 100]
        and PLAN["real_records"] == 0
        and N == 100
        and COUNTS == (4, 7, 13, 25, 38, 50, 62)
        and BUDGETS == (5, 10, 20, 40, 60, 80, 100)
        and PLAN["minimum_events"] == 3
        and SPLITS["target_train"] == 62,
        "Invalid study settings",
    )
    paths = [
        CFG,
        SUP,
        ROOT / "uv.lock",
        ROOT / "docs/pretraining_protocol.md",
        *(
            Path(__file__).with_name(k + ".py")
            for k in (
                "pretraining",
                "pretraining_net",
                "synthetic",
                "transfer_net",
                "simulation",
                "acquisition",
                "survival",
            )
        ),
    ]
    return {str(p.relative_to(ROOT)): sha(p) for p in paths}


def seed_for(rep):
    require(type(rep) is int and 0 <= rep <= N, "Invalid study replicate")
    return SEED if rep == 0 else PLAN["seed_offset"] + rep


def source_features(split, seed):
    """Recreate only the two feature streams of synthetic v1, with no event draws."""
    require(split in ("source_train", "source_valid"), "Expected a synthetic source split")
    index = list(SPLITS).index(split)
    n = SPLITS[split]
    factors = np.random.default_rng([seed, index, 0]).normal(size=(n, 8))
    noise = np.random.default_rng([seed, index, 1]).normal(size=(n, 64))
    return (0.8 * np.repeat(factors, 8, axis=1) + np.sqrt(1 - 0.8**2) * noise).round(7)


def base_features(weights, x):
    """No survival outcomes are consumed here. Raw features are never masked at use time."""

    def net(name):
        return encode([weights[f"{name}_{i}"] for i in range(4)], x)

    return {
        "masked": net("masked"),
        "random_encoder": net("random_encoder"),
        "pca": (x - weights["center"]) @ weights["components"],
    }


def representations(weights, x):
    return {
        name: (a - weights[name + "_mean"]) / weights[name + "_sd"]
        for name, a in base_features(weights, x).items()
    }


def learn_features(x, valid, init_seed):
    trained, trace = pretrain(x, valid, init_seed, **PLAN["autoencoder"])
    random = initialize_auto(init_seed)[:4]
    center = x.mean(axis=0)
    a = x - center
    _, vectors = np.linalg.eigh(a.T @ a)
    weights = {"center": center, "components": vectors[:, -8:]}
    for name, params in (("masked", trained), ("random_encoder", random)):
        weights.update({f"{name}_{i}": p for i, p in enumerate(params)})
    for name, values in base_features(weights, x).items():
        sd = values.std(axis=0)
        require(np.all(sd > 1e-10), "Degenerate frozen features")
        weights[name + "_mean"] = values.mean(axis=0)
        weights[name + "_sd"] = sd
    return weights, trace


def head(x, t, d, retries=None):
    """Shared ridge Cox fit, retrying a failed line search on the same objective."""
    order, event = _order(t, d)
    x = x[order]
    penalty = SETTINGS["ridge"]

    def loss(beta):
        value, grad = _sorted_loss(x @ beta, event)
        return value + 0.5 * penalty * (beta @ beta), x.T @ grad + penalty * beta

    opt = minimize(
        loss,
        np.zeros(x.shape[1]),
        jac=True,
        method="L-BFGS-B",
        options={"gtol": 1e-8, "ftol": 1e-13},
    )
    if not opt.success or np.abs(opt.jac).max() > 1e-5:
        if retries is not None:
            retries.append(
                {
                    "rows": len(x),
                    "columns": x.shape[1],
                    "max_gradient": float(np.abs(opt.jac).max()),
                }
            )
        opt = minimize(loss, np.zeros(x.shape[1]), jac=True, method="BFGS", options={"gtol": 1e-7})
    if not opt.success or not np.isfinite(opt.jac).all() or np.abs(opt.jac).max() > 1e-5:
        raise ArithmeticError("Unresolved ridge Cox fit")
    return opt.x


def supported(t, d):
    return bool(d.sum() >= PLAN["minimum_events"] and t[d].min() < t.max())


def training_order(seed):
    return np.random.default_rng([seed, 910]).permutation(SPLITS["target_train"])


def target_fits(x, z, vault, order, init, retries=None):
    """Use nested paid prefixes. The first five methods see no source labels."""
    weights = {}
    records = []
    paid = []
    for pct, n in zip(BUDGETS, COUNTS, strict=True):
        ids = order[len(paid) : n]
        t, d = vault.query(ids)
        paid.extend(ids.tolist())
        idx = np.argsort(paid)
        t, d = t[idx], d[idx]
        subset = np.asarray(paid)[idx]
        data = (x[subset], t, d)
        ok = supported(t, d)
        records.append({"budget": pct, "paid": n, "events": int(d.sum()), "supported": int(ok)})
        if not ok:
            continue
        for name in REPS:
            weights[f"{pct}_{name}"] = head(z[name][subset], t, d, retries)
        weights[f"{pct}_ridge"] = head(*data, retries)
        params = adapt(init, data)
        for i, w in enumerate(params):
            weights[f"{pct}_scratch_{i}"] = w
    return weights, records


def adapt(init, data):
    return train(
        init, data, steps=SETTINGS["target_steps"], lr=SETTINGS["target_lr"], l2=SETTINGS["l2"]
    )[0]


def supervised_fits(source, valid, x, vault, order, init, retries=None):
    """Additional labelled controls, fitted after all feature-only routes are frozen."""
    network, step, trace = train(
        init,
        source,
        steps=SETTINGS["source_steps"],
        lr=SETTINGS["source_lr"],
        l2=SETTINGS["l2"],
        valid=valid,
    )
    weights = {"ridge_source": head(*source, retries)}
    weights.update({f"source_only_{i}": p for i, p in enumerate(network)})
    previous = 0
    for pct, n in zip(BUDGETS, COUNTS, strict=True):
        t, d = vault.query(order[previous:n])
        previous = n
        if supported(t, d):
            idx = np.argsort(order[:n])
            params = adapt(network, (x[order[:n][idx]], t[idx], d[idx]))
            weights.update({f"{pct}_supervised_{i}": p for i, p in enumerate(params)})
    return weights, {"best_step": step, "loss": trace}


def fit_rep(rep):
    seed = seed_for(rep)
    init_seed = seed + PLAN["initialization_offset"]
    source = source_features("source_train", seed)
    valid = source_features("source_valid", seed)
    weights, trace = learn_features(source, valid, init_seed)
    init = initialize(init_seed)
    order = training_order(seed)
    x, labels = generate("target_train", seed)
    x = x.round(7)
    z = representations(weights, x)
    log = {
        "seed": seed,
        "order": order.tolist(),
        "reconstruction": trace,
        "target": {},
        "supervised": {},
        "retries": [],
    }
    for world in WORLDS:
        extra, records = target_fits(x, z, Vault(*labels[world]), order, init, log["retries"])
        weights.update({world + "_" + k: v for k, v in extra.items()})
        log["target"][world] = records
    # Only now generate the extra source follow-up required by the labelled comparators.
    sx, sy = generate("source_train", seed)
    vx, vy = generate("source_valid", seed)
    require(
        np.array_equal(source, sx.round(7)) and np.array_equal(valid, vx.round(7)),
        "Unlabelled and supervised source features disagree",
    )
    for world in WORLDS:
        extra, history = supervised_fits(
            (source, *sy[world]),
            (valid, *vy[world]),
            x,
            Vault(*labels[world]),
            order,
            init,
            log["retries"],
        )
        weights.update({world + "_" + k: v for k, v in extra.items()})
        log["supervised"][world] = history
    return weights, log


def checkpoint(rep):
    return OUT / "weights" / f"{rep:03d}.npz"


def load_weights(rep):
    with np.load(checkpoint(rep), allow_pickle=False) as bundle:
        weights = dict(bundle)
    require(all(np.isfinite(a).all() for a in weights.values()), "Non-finite fitted weights")
    return weights


def scores(weights, x, world, pct):
    """Return a dictionary of test scores for one budget, without consulting outcomes."""
    require(world in WORLDS and pct in BUDGETS, "Invalid model or budget")

    def net(key):
        return predict([weights[f"{world}_{key}_{i}"] for i in range(5)], x)

    prefix = f"{world}_{pct}_"
    values = {
        "source_only": net("source_only"),
        "ridge_source": x @ weights[f"{world}_ridge_source"],
    }
    if prefix + "ridge" in weights:
        for name, features in representations(weights, x).items():
            values[name] = features @ weights[prefix + name]
        values["ridge"] = x @ weights[prefix + "ridge"]
        values["scratch"] = net(f"{pct}_scratch")
        values["supervised"] = net(f"{pct}_supervised")
    else:
        for name in ARMS[:5]:
            values[name] = np.zeros(len(x))
        values["supervised"] = values["source_only"]
    return {name: values[name] for name in ARMS}


def evaluate(rep, weights, log):
    seed = seed_for(rep)
    test, labels = generate("target_test", seed)
    test = test.round(7)
    rows = []
    for world in WORLDS:
        t, d = labels[world]
        for rec in log["target"][world]:
            pct = rec["budget"]
            require((f"{world}_{pct}_ridge" in weights) == bool(rec["supported"]), "Bad support")
            values = scores(weights, test, world, pct)
            stack = np.stack(list(values.values()))
            require(np.isfinite(stack).all(), "Invalid predictions")
            c = strict_c(t, d, stack)
            require(np.isfinite(c).all(), "Unscorable test draw")
            rows.append(
                {
                    "rep": rep,
                    "world": world,
                    "seed": seed,
                    **rec,
                    **dict(zip(ARMS, c.tolist(), strict=True)),
                }
            )
    return rows


def run_one(rep):
    weights, log = fit_rep(rep)
    path = checkpoint(rep)
    tmp = path.with_suffix(f".{os.getpid()}.npz")
    np.savez(tmp, **weights)
    tmp.replace(path)
    frozen = load_weights(rep)
    require(
        frozen.keys() == weights.keys()
        and all(np.array_equal(v, frozen[k]) for k, v in weights.items()),
        "Weight archive failed round trip",
    )
    log["sha256"] = sha(path)
    return evaluate(rep, frozen, log), log


def csv_bytes(rows):
    buf = io.StringIO()
    writer = csv.DictWriter(
        buf,
        fieldnames=["rep", "world", "seed", "budget", "paid", "events", "supported", *ARMS],
        lineterminator="\n",
    )
    writer.writeheader()
    writer.writerows(rows)
    return buf.getvalue().encode("ascii")


def run(workers):
    require(1 <= workers <= 10, "Choose one to ten workers")
    locked = inputs()
    (OUT / "weights").mkdir(parents=True, exist_ok=True)
    start = perf_counter()
    records = []
    logs = []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for rows, log in pool.map(run_one, range(N + 1)):
            records.extend(rows)
            logs.append(log)
            if len(logs) % 10 == 0 or len(logs) == N + 1:
                print(f"{len(logs)}/{N + 1} cohorts in {perf_counter() - start:.1f}s", flush=True)
    require(
        len(records) == (N + 1) * len(WORLDS) * len(BUDGETS) and inputs() == locked,
        "Study changed or incomplete",
    )
    (OUT / "results.csv").write_bytes(csv_bytes(records))
    manifest = {"inputs": locked, "results": sha(OUT / "results.csv"), "logs": logs}
    (OUT / "manifest.json").write_text(json.dumps(manifest, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=5)
    run(parser.parse_args().workers)
