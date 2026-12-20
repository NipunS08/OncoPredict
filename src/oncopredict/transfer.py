"""Matched training and evaluation of six models on fictional profiles only."""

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

from .simulation import strict_c
from .synthetic import OUT as DATA
from .synthetic import ROOT, SEED, SPLITS, WORLDS, generate, load_split
from .transfer_net import initialize, predict, ridge, train

OUT = ROOT / "runs/transfer"
CONFIG = ROOT / "configs/transfer.json"
PLAN = json.loads(CONFIG.read_text())
NETS = ("scratch", "pretrained", "source_only", "slow_tune")
ARMS = NETS + ("ridge_target", "ridge_source")
N = PLAN["replicates"]


def check(ok, message):
    if not ok:
        raise ValueError(message)


def digest(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def inputs():
    manifest = DATA / "v1/manifest.json"
    specs = json.loads(manifest.read_text())
    check(
        PLAN == json.loads(CONFIG.read_text())
        and PLAN["primary"] == ["nonlinear", "pretrained", "scratch"]
        and PLAN["architecture"] == [64, 32, 8, 1]
        and PLAN["base_seed"] == SEED == specs["seed"] == 931701
        and PLAN["real_records"] == specs["real_participants"] == 0
        and specs["worlds"] == list(WORLDS)
        and specs["splits"] == SPLITS
        and N == 100,
        "Invalid synthetic study inputs",
    )
    files = [
        CONFIG,
        manifest,
        ROOT / "docs/transfer_protocol.md",
        ROOT / "uv.lock",
        *(
            Path(__file__).with_name(p + ".py")
            for p in ("transfer", "transfer_net", "synthetic", "simulation", "survival")
        ),
    ]
    return {str(p.relative_to(ROOT)): digest(p) for p in files}


def split_data(rep, world, split):
    check(0 <= rep <= N and world in WORLDS and split in SPLITS, "Unknown experiment")
    if rep == 0:
        return load_split(split, world)
    features, labels = generate(split, seed=SEED + rep)
    return features.round(7), *labels[world]


def train_models(source, valid, target, seed):
    """The test set is unavailable here. All target fits use the same 62 labels."""
    init = initialize(seed + PLAN["initialization_offset"])
    pre, step, losses = train(
        init, source, steps=PLAN["source_steps"], lr=PLAN["source_lr"], l2=PLAN["l2"], valid=valid
    )

    def adapt(params, lr):
        return train(params, target, steps=PLAN["target_steps"], lr=lr, l2=PLAN["l2"])[0]

    nets = {
        "scratch": adapt(init, PLAN["target_lr"]),
        "pretrained": adapt(pre, PLAN["target_lr"]),
        "source_only": pre,
        "slow_tune": adapt(pre, PLAN["slow_lr"]),
    }
    arrays = {f"{arm}_{k}": a for arm, params in nets.items() for k, a in enumerate(params)}
    arrays["ridge_target"] = ridge(target, PLAN["ridge"])
    arrays["ridge_source"] = ridge(source, PLAN["ridge"])
    return arrays, step, losses


def checkpoint(rep, world):
    check(0 <= rep <= N and world in WORLDS, "Bad checkpoint key")
    filename = f"{world}.npz" if rep == 0 else f"{rep:03d}-{world}.npz"
    return OUT / "checkpoints" / filename


def read_weights(path):
    with np.load(path, allow_pickle=False) as raw:
        weights = dict(raw)
    shapes = {f"{arm}_{i}": z.shape for arm in NETS for i, z in enumerate(initialize(0))}
    shapes.update(ridge_target=(64,), ridge_source=(64,))
    check(
        weights.keys() == shapes.keys()
        and all(a.shape == shapes[k] and np.isfinite(a).all() for k, a in weights.items()),
        "Incomplete or invalid trained weights",
    )
    return weights


def scores(weights, x):
    """Produce one relative-risk score per arm and profile, in the fixed arm order."""
    check(x.ndim == 2 and x.shape[1] == 64 and np.isfinite(x).all(), "Invalid synthetic features")
    pred = [predict(tuple(weights[f"{arm}_{k}"] for k in range(5)), x) for arm in NETS]
    pred.extend(x @ weights[arm] for arm in ARMS[len(NETS) :])
    check(np.isfinite(pred).all(), "Nonfinite predictions")
    return np.stack(pred)


def evaluate(weights, test):
    x, t, d = test
    values = strict_c(t, d, scores(weights, x))
    check(
        np.isfinite(values).all() and np.all((values >= 0) & (values <= 1)),
        "Invalid test concordance",
    )
    return dict(zip(ARMS, values.tolist(), strict=True))


def fit_one(rep, world):
    train_data = [
        split_data(rep, world, split) for split in ("source_train", "source_valid", "target_train")
    ]
    weights, step, losses = train_models(*train_data, SEED + rep)
    counts = [int(d.sum()) for _, _, d in train_data]
    return weights, step, losses, counts


def run_one(job):
    rep, world = job
    weights, step, losses, counts = fit_one(rep, world)
    path = checkpoint(rep, world)
    tmp = path.with_suffix(f".{os.getpid()}.npz")
    np.savez(tmp, **weights)
    tmp.replace(path)
    frozen = read_weights(path)
    check(all(np.array_equal(weights[k], v) for k, v in frozen.items()), "Serialization error")
    # No test features or outcomes are read or generated by the training code.
    test = split_data(rep, world, "target_test")
    row = {
        "rep": rep,
        "world": world,
        "seed": SEED + rep,
        "source_events": counts[0],
        "validation_events": counts[1],
        "target_events": counts[2],
        "test_events": int(test[2].sum()),
        "source_step": step,
        "validation_loss": losses[step - 1],
        **evaluate(frozen, test),
    }
    return row, {"sha256": digest(path), "validation": losses}


def jobs():
    return [(r, w) for r in range(N + 1) for w in WORLDS]


def csv_bytes(rows):
    # Dict order may change when reloading JSON. Keep an explicit schema.
    stream = io.StringIO()
    fields = [
        "rep",
        "world",
        "seed",
        "source_events",
        "validation_events",
        "target_events",
        "test_events",
        "source_step",
        "validation_loss",
        *ARMS,
    ]
    writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode("ascii")


def run(workers):
    check(1 <= workers <= 10, "Choose 1 to 10 workers")
    locked = inputs()
    (OUT / "checkpoints").mkdir(parents=True, exist_ok=True)
    start = perf_counter()
    rows = []
    traces = {}
    planned = jobs()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for (rep, world), (row, info) in zip(planned, pool.map(run_one, planned), strict=True):
            rows.append(row)
            traces[checkpoint(rep, world).name] = info
            if len(rows) % 30 == 0 or len(rows) == len(planned):
                print(
                    f"{len(rows)}/{len(planned)} synthetic comparisons in {perf_counter() - start:.1f}s",
                    flush=True,
                )
    check(locked == inputs() and len(traces) == len(planned), "Study changed or incomplete")
    (OUT / "results.csv").write_bytes(csv_bytes(rows))
    manifest = {"inputs": locked, "results": digest(OUT / "results.csv"), "checkpoints": traces}
    (OUT / "manifest.json").write_text(json.dumps(manifest, sort_keys=True, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=5)
    run(parser.parse_args().workers)
