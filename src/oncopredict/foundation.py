"""Test a frozen transfer pipeline on simulated profiles after the platform veto."""

import argparse
import csv
import io
import json
from concurrent.futures import ProcessPoolExecutor
from itertools import islice

import numpy as np

from . import benchmark as bench
from .acquisition import Vault, kernel
from .cohort import ROOT, SETS, require, score_ranks, sources
from .foundation_model import REPORTS, compress, prepare
from .foundation_sources import PLAN
from .survival import concordance_counts, strict_pairs

SIM = json.loads((ROOT / "configs/foundation_rehearsal.json").read_text())
MODELS = tuple(PLAN["models"])
POLICIES = tuple(PLAN["policies"])
SETTINGS = tuple(SIM["settings"])
COUNTS = REPORTS / "foundation_counts.csv"
CHECKS = REPORTS / "foundation_checks.json"
LOSSES = REPORTS / "foundation_loading_loss.csv"
HEADER = [
    "simulation",
    "setting",
    "partition",
    "start",
    "policy",
    "model",
    "budget",
    "twice_concordant",
    "comparable",
    "paid",
    "events",
    "failures",
]


def pathway_indices(symbols):
    lookup = {gene: i for i, gene in enumerate(symbols)}
    with sources()["h.all.v2025.1.Hs.symbols.gmt"].open() as f:
        pathways = {
            name: sorted({lookup[g] for g in members if g in lookup})
            for name, _, *members in csv.reader(f, delimiter="\t")
            if name in SETS
        }
    groups = [np.asarray(pathways[name]) for name in SETS]
    require(all(len(indices) >= 20 for indices in groups), "Incomplete pathway reference")
    return groups


def signal_basis(length, idx, weights, groups):
    """Choose the two leading left singular vectors using a smaller right Gram matrix."""
    normalized = weights / np.linalg.norm(weights, axis=0)
    values, vectors = np.linalg.eigh(normalized.T @ normalized)
    require(values[-2] > 1e-10, "Need two signal directions")
    basis = (normalized @ vectors[:, -2:])[:, ::-1] / np.sqrt(values[-2:][::-1])
    basis *= np.sign(basis[abs(basis).argmax(axis=0), np.arange(2)])
    require(np.allclose(basis.T @ basis, np.eye(2)), "Signal basis mismatch")
    directions = np.zeros((length, 4))
    directions[idx, :2] = basis
    for j, indices in enumerate(groups):
        directions[indices, 2 + j] = 1 / np.sqrt(len(indices))
    return directions


def generate(index, basis):
    """Construct entirely fictional expression and follow-up under three hazard functions."""
    require(SIM["scope"] == "invented_profiles_and_times_only", "Unexpected study scope")
    n = SIM["profiles"]

    def stream(key):
        return np.random.default_rng([SIM["seed"], index, key])

    factors = stream(0).normal(size=(n, 4))
    x = stream(1).normal(size=(n, len(basis))) + SIM["signal_strength"] * factors @ basis.T
    eta = (factors[:, :2] @ SIM["log_hazard"], factors[:, 2:] @ SIM["log_hazard"], np.zeros(n))
    labels = {}
    for k, setting in enumerate(SETTINGS):
        event = stream(2 + 2 * k).exponential(size=n) * np.exp(-eta[k])
        censor = stream(3 + 2 * k).exponential(scale=SIM["censoring_scale"], size=n)
        labels[setting] = (np.minimum(event, censor), event <= censor)
    return x, labels


def experiments(design):
    require(
        not design.checks["patient_scoring"]
        and not design.checks["external_scoring"]
        and not all(design.checks["gates"].values()),
        "Expected a technical fallback only",
    )
    groups = pathway_indices(design.symbols)
    idx, w = design.indices, design.weights
    basis = signal_basis(len(design.symbols), idx, w, groups)
    gaussian = np.random.default_rng(PLAN["gaussian_seed"]).normal(size=(len(idx), 2))
    shuffle = np.random.default_rng(PLAN["shuffle_seed"]).permutation(len(idx))
    shuffled = w[shuffle]
    for index in range(SIM["cohorts"]):
        x, labels = generate(index, basis)
        ranks = score_ranks(x)
        measured = x[:, idx]
        raw = {
            "hallmark": np.column_stack([ranks[:, ids].mean(axis=1) for ids in groups]),
            "rav": measured @ w,
            "pca": measured,
            "gaussian": measured @ gaussian,
            "shuffled": measured @ shuffled,
        }
        yield index, raw, labels


def fold_counts(raw, t, event, partition, fold, train, test):
    """Run exactly the benchmark review sequence on every representation."""
    require(len(np.intersect1d(train, test)) == 0, "Overlapping folds")
    features = {name: compress(raw[name][train], raw[name][test], name) for name in MODELS}
    k = kernel(features["hallmark"][0])
    pairs = strict_pairs(t[test], event[test])
    counts = np.zeros(
        (len(SIM["starts"]), len(POLICIES), len(MODELS), len(bench.BUDGET), 5), dtype=np.int64
    )
    full = {}
    for s, start in enumerate(SIM["starts"]):
        perm = bench.permutation(len(train), partition, start, fold)
        prefix = int(bench.sizes(len(train))[2])
        early = {}
        for p, policy in enumerate(POLICIES):
            reference = None
            for m, name in enumerate(MODELS):
                a, b = features[name]
                scores, ledger, order = bench.replay(
                    policy,
                    a,
                    b,
                    k,
                    None,
                    Vault(t[train], event[train]),
                    perm,
                    None,
                    bench.SPEC["ridge"],
                )
                if reference is None:
                    reference = order
                require(
                    reference == order
                    and sorted(order) == list(range(len(train)))
                    and np.array_equal(order[:prefix], perm[:prefix])
                    and (policy != "random" or np.array_equal(order, perm)),
                    "Unpaired or duplicate reviews",
                )
                require(np.isfinite(scores).all(), "Non-finite score")
                require(
                    np.array_equal(full.setdefault(name, scores[-1]), scores[-1])
                    and np.array_equal(early.setdefault(name, scores[:3]), scores[:3]),
                    "Shared review predictions differ",
                )
                for j, (prediction, item) in enumerate(zip(scores, ledger, strict=True)):
                    c, n = concordance_counts(prediction, pairs)
                    require(
                        item["fit_failure"] in ("", "no_pair", "under_three_events"),
                        "Numerical fit failure",
                    )
                    require(not item["fit_failure"] or 2 * c == n, "Dropped fallback prediction")
                    counts[s, p, m, j] = (
                        int(2 * c),
                        int(n),
                        item["paid"],
                        item["events"],
                        bool(item["fit_failure"]),
                    )
    return counts


def evaluate(task):
    index, raw, labels = task
    require(tuple(raw) == MODELS and tuple(labels) == SETTINGS, "Unexpected simulation matrix")
    rows = []
    seeds = bench.SPEC["partitions"]
    seed = seeds[index % len(seeds)]
    for setting, (time, event) in labels.items():
        splits = list(bench.split_indices(event, seed))
        tests = np.concatenate([test for _, test in splits])
        require(sorted(tests) == list(range(len(time))), "Repeated or missing held-out profile")
        counts = sum(
            fold_counts(raw, time, event, seed, fold, train, test)
            for fold, (train, test) in enumerate(splits)
        )
        require((counts[..., 1] > 0).all(), "No comparable pairs")
        for s, p, m, j in np.ndindex(counts.shape[:-1]):
            rows.append(
                [
                    index,
                    setting,
                    seed,
                    SIM["starts"][s],
                    POLICIES[p],
                    MODELS[m],
                    int(bench.BUDGET[j]),
                    *counts[s, p, m, j].tolist(),
                ]
            )
    return rows


def table(design, workers):
    require(workers >= 1 and SIM["starts"] == bench.SPEC["starts"], "Invalid run settings")
    stream = io.StringIO()
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(HEADER)
    tasks = experiments(design)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        done = 0
        while batch := list(islice(tasks, workers)):
            for rows in pool.map(evaluate, batch):
                writer.writerows(rows)
                done += 1
            print(f"Completed {done}/{SIM['cohorts']} fictional cohorts", flush=True)
    return stream.getvalue()


def save(outputs, verify):
    for path, value in outputs.items():
        if verify:
            require(path.read_text() == value, f"Reproduction mismatch for {path.name}")
        else:
            path.write_text(value)


def run(workers, verify):
    design = prepare()
    print("Patient analysis stopped at platform coverage. Running simulations only.", flush=True)
    counts = table(design, workers)
    save(
        {
            CHECKS: json.dumps(design.checks, sort_keys=True, indent=2, allow_nan=False) + "\n",
            LOSSES: design.losses,
            COUNTS: counts,
        },
        verify,
    )
    print("Verified" if verify else "Saved", counts.count("\n") - 1, "aggregate rows")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    run(args.workers, args.verify)
