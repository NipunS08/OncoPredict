"""Paired random and coverage review curves plus a controlled test-time shift."""

import argparse
import csv
import io
import json
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .acquisition import Vault, cover_sequence, kernel
from .centered_design import (
    AT,
    BUDGETS,
    COUNTS,
    DESIGN,
    MODELS,
    PLAN,
    SHIFT,
    SHIFT_MODELS,
    SHUFFLES,
    SIZES,
    WORLDS,
    N,
    build,
    conditions,
    draw,
    offset,
    remove_mean,
    residual_inputs,
)
from .cohort import ROOT, require, score_ranks
from .foundation import save
from .foundation_model import compress
from .foundation_sources import digest
from .survival import concordance_counts, fit, standardize, strict_pairs

CURVE_HEADER = [
    "replicate",
    "world",
    "policy",
    "budget",
    "paid",
    "events",
    "constant",
    "pairs",
    *MODELS,
]
SHIFT_HEADER = [
    "replicate",
    "world",
    "train_rho",
    "test_rho",
    "paid",
    "events",
    "constant",
    "pairs",
    *SHIFT_MODELS,
]
AXES = ("rav", *SHUFFLES)


def code_digests():
    files = [
        Path(__file__).with_name(f"{name}.py")
        for name in (
            "centered",
            "centered_design",
            "foundation",
            "foundation_sources",
            "foundation_metadata",
            "foundation_model",
            "cohort",
            "acquisition",
            "comparators",
            "survival",
        )
    ]
    files.extend([ROOT / "uv.lock", ROOT / "data/sources.tsv"])
    return {str(p.relative_to(ROOT)): digest(p) for p in files}


def check_close(a, b, key):
    require(np.shape(a) == np.shape(b) and np.max(np.abs(a - b)) < PLAN["tolerance"], key)


def projected_inputs(design, sample):
    """Project shared noise once. A row permutation of W is an inverse permutation of X."""
    w = design.encoder
    inv = [np.argsort(perm) for perm in design.permutations]

    def project_all(x):
        return [x @ w, *(x[:, ix] @ w for ix in inv)]

    noise = project_all(sample.noise)
    for world in WORLDS:
        d = design.bases[world]
        latent = residual_inputs(sample.factors, world)
        residual = sample.noise + latent @ d.T
        require(np.max(np.abs(residual.mean(axis=1))) < 1e-12, "Unremoved common shift")
        parts = project_all(d.T)
        axes = {
            name: error + latent @ part
            for name, error, part in zip(AXES, noise, parts, strict=True)
        }
        yield world, residual, axes


def features(train, test, name):
    if name == "mean":
        return standardize(train, test)
    return compress(train, test, "rav" if name in AXES else name)


def learning_features(design, sample, residual, axes):
    """Every fitted transform sees training rows only. Mean alone sees the uncentered shift."""
    ranks = score_ranks(residual)
    hall = np.column_stack([ranks[:, ids].mean(axis=1) for ids in design.groups])
    mean = offset(sample.factors, 0)[:, None] / np.sqrt(residual.shape[1])
    original = {
        **axes,
        "pca": residual,
        "hallmark": hall,
        "gaussian": residual @ design.gaussian,
        "mean": mean,
    }
    require(tuple(original) == MODELS, "Unexpected design")
    return {name: features(x[:N], x[N:], name) for name, x in original.items()}


def check_projections(design, sample, residual, axes):
    """Direct calculations on the first generated draw guard the optimized path."""
    p = len(design.encoder)
    for rho in (-0.8, 0.0, 0.4, 0.8):
        mean = offset(sample.factors, rho)[:, None] / np.sqrt(p)
        x = residual + mean
        check_close(remove_mean(x), residual, "Offset removal")
        check_close(x.mean(axis=1, keepdims=True), mean, "Incorrect mean-only feature")
    # Verify both original and every fixed shuffle, on train and test examples.
    sub = np.array([0, N - 1, N, N + 1, len(residual) - 1])
    for j, name in enumerate(AXES):
        w = design.encoder if j == 0 else design.encoder[design.permutations[j - 1]]
        check_close(residual[sub] @ w, axes[name][sub], "Factorized projection")
        check_close(
            x[sub] @ w,
            axes[name][sub] + mean[sub] * design.encoder.sum(axis=0),
            "Shift or permutation identity",
        )
    # Changing a test profile must leave transforms on all other rows unchanged.
    train, test = features(axes["rav"][:N], axes["rav"][N:], "rav")
    altered = axes["rav"][N:].copy()
    altered[0] += np.linspace(-23, 15, altered.shape[1])
    train2, test2 = features(axes["rav"][:N], altered, "rav")
    check_close(train, train2, "Held-out row affected training transform")
    check_close(test[1:], test2[1:], "Held-out row affected other profiles")
    require(np.linalg.norm(test[0] - test2[0]) > 1e-6, "Ineffective held-out perturbation")


@dataclass
class Paid:
    ids: np.ndarray
    time: np.ndarray
    event: np.ndarray


def reviews(t, event, order):
    """Reveal each record once. Sort only the paid prefix for numerical reproducibility."""
    require(
        len(t) == len(event) == N and sorted(order) == list(range(N)), "Nonunique training order"
    )
    vault = Vault(t, event)
    result = []
    for n in SIZES:
        times, status = vault.query(order[len(vault.paid) : n])
        ids = np.asarray(vault.paid)
        require(np.array_equal(ids, order[:n]), "Unpaired reviews")
        ix = np.argsort(ids)
        result.append(Paid(ids[ix], times[ix], status[ix]))
    return result


def schedules(index, train_hallmark, sample):
    require(len(train_hallmark) == N, "Test features in acquisition")
    order = np.random.default_rng([PLAN["seed"], index, 2, 0]).permutation(N)
    coverage = np.asarray(
        cover_sequence(kernel(train_hallmark), order, SIZES[2], np.ones(N) / N, N)
    )
    require(np.array_equal(order[: SIZES[2]], coverage[: SIZES[2]]), "Initial reviews differ")
    return {
        name: reviews(sample.time[:N], sample.event[:N], seq)
        for name, seq in zip(PLAN["policies"], (order, coverage), strict=True)
    }


def prediction(model_inputs, paid):
    x, xt = model_inputs
    require(len(x) == N, "Unexpected training population")
    model = fit(x[paid.ids], paid.time, paid.event, PLAN["ridge"])
    require(model.reason in ("", "no_pair", "under_three_events"), "Cox optimization failed")
    score = model.predict(xt)
    require(np.isfinite(score).all(), "Invalid risk score")
    return score, bool(model.reason)


def count(score, pairs, constant):
    c, n = concordance_counts(score, pairs)
    require(n > 0 and (not constant or 2 * c == n), "Invalid comparable or tied pairs")
    return int(2 * c)


def learning_rows(index, world, models, orders, pairs):
    shared = {}
    for policy, sequence in orders.items():
        for j, paid in enumerate(sequence):
            predictions = [prediction(models[name], paid) for name in MODELS]
            score, fail = zip(*predictions, strict=True)
            require(len(set(fail)) == 1, "Different event support for identical paid records")
            if j in (0, 1, 2, len(SIZES) - 1):
                values = np.stack(score)
                require(
                    np.array_equal(shared.setdefault(j, values), values), "Shared boundary changed"
                )
            counts = [count(pred, pairs, fail[0]) for pred in score]
            yield [
                index,
                world,
                policy,
                BUDGETS[j],
                len(paid.ids),
                int(paid.event.sum()),
                int(fail[0]),
                len(pairs[0]),
                *counts,
            ]


def shift_rows(index, world, sample, axes, encoder, paid, pairs):
    """Train once per correlation. Predict all paired test conditions with the same fit."""
    colsum = encoder.sum(axis=0)

    def means(rho):
        return offset(sample.factors, rho)[:, None] / np.sqrt(len(encoder))

    for rho, targets in conditions():
        means_train = means(rho)[:N]
        means_test = [means(level)[N:] for level in targets]
        counts = []
        failed = set()
        for name in SHIFT_MODELS:
            if name == "mean":
                train, test = means_train, np.vstack(means_test)
            else:
                train = axes[name][:N] + means_train * colsum
                test = np.vstack([axes[name][N:] + mu * colsum for mu in means_test])
            pred, failure = prediction(features(train, test, name), paid)
            failed.add(failure)
            counts.append([count(score, pairs, failure) for score in np.split(pred, len(targets))])
        require(len(failed) == 1, "Different shift review sets")
        for level, values in zip(targets, zip(*counts, strict=True), strict=True):
            yield [
                index,
                world,
                rho,
                level,
                len(paid.ids),
                int(paid.event.sum()),
                int(failure),
                len(pairs[0]),
                *values,
            ]


def simulate(index, design):
    sample = draw(index, len(design.encoder))
    pairs = strict_pairs(sample.time[N:], sample.event[N:])
    curves, shift = [], []
    for world, residual, axes in projected_inputs(design, sample):
        if index == 0:
            check_projections(design, sample, residual, axes)
        data = learning_features(design, sample, residual, axes)
        plans = schedules(index, data["hallmark"][0], sample)
        curves.extend(learning_rows(index, world, data, plans, pairs))
        shift.extend(
            shift_rows(index, world, sample, axes, design.encoder, plans["random"][AT], pairs)
        )
    return curves, shift


def init(design):
    global _design
    _design = design


def worker(index):
    return simulate(index, _design)


def outputs(design, workers):
    require(1 <= workers <= PLAN["cohorts"], "Invalid workers")
    first, second = io.StringIO(), io.StringIO()
    writers = [csv.writer(f, lineterminator="\n") for f in (first, second)]
    for writer, header in zip(writers, (CURVE_HEADER, SHIFT_HEADER), strict=True):
        writer.writerow(header)
    n = PLAN["cohorts"]
    with ProcessPoolExecutor(max_workers=workers, initializer=init, initargs=(design,)) as pool:
        for i, tables in enumerate(pool.map(worker, range(n)), 1):
            for writer, rows in zip(writers, tables, strict=True):
                writer.writerows(rows)
            if i == 1 or i % 20 == 0:
                print(f"Replayed {i}/{n} independent synthetic train/test pairs", flush=True)
    return {COUNTS: first.getvalue(), SHIFT: second.getvalue()}


def run(workers, verify):
    design, record = build()
    print("Verified frozen design. Training and testing on simulated data only.", flush=True)
    record["code"] = code_digests()
    files = outputs(design, workers)
    record["direct_projection_checked"] = record["test_perturbation_checked"] = True
    files[DESIGN] = json.dumps(record, indent=2, sort_keys=True, allow_nan=False) + "\n"
    save(files, verify)
    print("Verified" if verify else "Wrote", "Step 21 simulation counts and design")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--workers", type=int, default=4)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    run(args.workers, args.verify)
