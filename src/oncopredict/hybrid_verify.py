"""Replay both stages using archived parameters and reconstructed paid follow-up."""

import json
from concurrent.futures import ProcessPoolExecutor
from functools import partial

import numpy as np
from scipy.special import expit

from .active import features
from .active_analysis import check_head
from .adaptivity import check_equal
from .blend import pool_for
from .hybrid import (
    LOCK,
    OUT,
    archive,
    fit_rep,
    inputs,
    load_weights,
    locked_choice,
    paid_sets,
    review_path,
    score_bytes,
)
from .hybrid_net import SIZES, early_choices
from .hybrid_stats import CELLS, DEV, EVAL, PLAN, STAGES, seed_for
from .pretraining import require, sha, training_order

REFITS = {DEV: (1, 50, 100), EVAL: (1, 100, 200, 300, 400)}


def verify_subset(z, t, d, ids, beta, counts):
    """Independently check both linear gradients via sorted risk sets on reviewed records."""
    x, time, event = z[ids], t[ids], d[ids]
    order = np.argsort(time)
    anchors = np.flatnonzero(event[order][:-1])
    later = len(ids) - 1 - anchors
    failed = int(event.sum() < 3 or not len(anchors))
    require(
        np.array_equal(counts[:4], [event.sum(), later.sum(), len(anchors), failed]),
        "Paid counts differ",
    )
    check_head(z, t, d, ids, beta[0], failed)
    if failed:
        require(not beta.any() and not counts[4:].any(), "Incorrect constant case")
        return None
    s = x[order] @ beta[1]
    mass = expit(s[None, :] - s[anchors, None]) * (np.arange(len(ids)) > anchors[:, None])
    mass /= len(anchors) * later[:, None]
    ds = mass.sum(axis=0)
    ds[anchors] -= mass.sum(axis=1)
    require(np.max(np.abs(x[order].T @ ds + beta[1])) < 1e-7, "Incorrect ranking coefficients")
    return x, time, event


def check_training(params, seed, stage):
    budgets = STAGES[stage]["budgets"]
    stop = max(b for b in budgets if b < 62)
    order = training_order(seed)
    datasets = []
    counts = params["counts"]
    failed = counts[..., 3].astype(bool)
    require(all(not params[name][failed].any() for name in SIZES), "Nonzero constant prediction")
    for j, cell in enumerate(CELLS):
        train = pool_for("target_train", seed, *cell)
        x = features(params, train.x, "pca")
        path = review_path(x, order, stop)
        require(np.array_equal(path, params["paths"][j]), "Different feature-only purchase order")
        for k, ids in enumerate(paid_sets(path, budgets)):
            data = verify_subset(
                x, train.time, train.event, ids, params["beta"][j, k], counts[j, k]
            )
            if data is not None:
                datasets.append(data)
    eligible, epochs = early_choices(datasets, seed, PLAN["network"])
    require(
        np.array_equal(counts[~failed, 4:], np.column_stack([eligible, epochs])),
        "Validation split or stopping point changed",
    )
    unchanged = counts[..., 5] == PLAN["network"]["steps"]
    require(
        np.array_equal(params["early"][unchanged], params["original"][unchanged]),
        "Full-duration refit differs from the baseline",
    )


def replay(log, *, stage):
    rep = log["rep"]
    params = load_weights(stage, rep)
    check_training(params, log["seed"], stage)
    if rep in REFITS[stage]:
        fitted, retries = fit_rep(stage, rep)
        check_equal(fitted, params)
        require(log["retries"] == retries, "Cox retries changed")
    return score_bytes(stage, rep, params)


def verify_archives(verify, workers):
    require(1 <= workers <= 10, "Choose 1 to 10 workers")
    _, selection = locked_choice()
    retries = {}
    for stage in (DEV, EVAL):
        folder = OUT / stage
        path = folder / "results.csv"
        meta = json.loads((folder / "manifest.json").read_text())
        logs = meta["logs"]
        require(
            meta["inputs"] == inputs()
            and meta["results"] == sha(path)
            and meta["selection"] == (None if stage == DEV else selection)
            and len(logs) == STAGES[stage]["draws"],
            "Changed stage manifest",
        )
        for i, log in enumerate(logs, 1):
            require(
                log["rep"] == i
                and log["seed"] == seed_for(stage, i)
                and log["sha256"] == sha(archive(stage, i)),
                f"Bad archive {stage} {i}",
            )
        retries[stage] = sum(len(log["retries"]) for log in logs)
        if verify:
            with ProcessPoolExecutor(max_workers=workers) as pool, path.open("rb") as stream:
                for i, raw in enumerate(pool.map(partial(replay, stage=stage), logs), 1):
                    require(stream.read(len(raw)) == raw, f"Different scores {stage} draw {i}")
                    if i % 50 == 0:
                        print(f"Replayed {stage} {i}/{len(logs)}", flush=True)
                require(not stream.read(1), "Extra scores")
    require(sha(LOCK) == selection, "Choice changed during verification")
    return retries
