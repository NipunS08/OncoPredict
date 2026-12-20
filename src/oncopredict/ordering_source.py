"""Descriptive source check once the independent synthetic experiment is complete."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from .benchmark import SPEC, fingerprint, permutation, sizes, split_indices
from .cohort import ROOT, load, require
from .ordering import OUT, POLICIES, digest, lock, store, train_pool
from .survival import standardize, strict_pairs

LEDGER = OUT / "source.json"
PRIMARY = ROOT / "runs/primary.json"


def inputs():
    manifest = OUT / "simulation.json"
    obj = json.loads(manifest.read_text())
    require(obj["inputs"] == lock() and obj["real_records"] == 0, "Run Step 8 simulations first")
    require(json.loads(PRIMARY.read_text())["hashes"] == fingerprint(), "Verify original study")
    return {
        "simulation": digest(manifest),
        "source_code": digest(Path(__file__)),
        "earlier_primary": digest(PRIMARY),
    }


def jobs(data):
    for partition in SPEC["partitions"]:
        for start in SPEC["starts"]:
            for f, (train, test) in enumerate(split_indices(data.event, partition)):
                yield partition, start, f, train, test, data.features[:, :2], data.time, data.event


def trajectory(job):
    partition, start, f, train, test, x, t, d = job
    a, b = standardize(x[train], x[test])
    perm = permutation(len(train), partition, start, f)
    rng = np.random.default_rng([partition, start, f, 738])
    coefs, curves, fail = train_pool(a, t[train], d[train], perm, rng)
    # The audit can recover event indicators from the original checked source.
    del curves["proposed"]["labels"]
    return {
        "partition": partition,
        "start": start,
        "fold": f,
        "train": train.tolist(),
        "test": test.tolist(),
        "policies": curves,
        "scores": (coefs @ b.T).tolist(),
        "full_fail": fail,
    }


def aggregate(data, rows):
    """Accumulate strict pair counts within one fold, then average across starts and splits."""
    seeds, starts, folds = SPEC["partitions"], SPEC["starts"], SPEC["folds"]
    require(len(rows) == len(seeds) * len(starts) * folds, "Incomplete source study")
    width = 3 * len(POLICIES) + 1
    wins = np.zeros((len(seeds), len(starts), width))
    pairs = np.zeros(wins.shape[:2])
    overlap = {p: [] for p in POLICIES}
    fail = {p: [] for p in POLICIES}
    events = {p: [] for p in POLICIES}
    changed = {p: [] for p in POLICIES}
    fallback = {p: [] for p in POLICIES}
    full = {}
    for row, job in zip(rows, jobs(data)):
        partition, start, f, train, test, _, t, d = job
        require(
            (row["partition"], row["start"], row["fold"]) == (partition, start, f)
            and row["train"] == train.tolist()
            and row["test"] == test.tolist()
            and not np.intersect1d(train, test).size
            and len(np.union1d(train, test)) == 62,
            "Bad participant grouping",
        )
        a, b = seeds.index(partition), starts.index(start)
        i, j, _ = strict_pairs(t[test], d[test])
        require(len(i) > 0, "No held-out pair")
        sc = np.asarray(row["scores"])
        require(sc.shape == (width, len(test)) and np.isfinite(sc).all(), "Invalid held-out scores")
        if (partition, f) in full:
            require(np.array_equal(full[partition, f], sc[-1]), "Full fit depends on start")
        full[partition, f] = sc[-1]
        require(row["full_fail"] == 0, "Full source fit failed")
        diff = sc[:, i] - sc[:, j]
        wins[a, b] += (diff > 0).sum(axis=1) + 0.5 * (diff == 0).sum(axis=1)
        pairs[a, b] += len(i)
        sizes_here = sizes(len(train))[2:6]
        prefix, _, mid, stop = sizes_here
        perm = permutation(len(train), partition, start, f)
        policies = row["policies"]
        require(set(policies) == set(POLICIES), "Missing source control")
        base = set(policies["coverage"]["order"][prefix:mid])
        for m, p in enumerate(POLICIES):
            item = policies[p]
            order = np.asarray(item["order"])
            require(
                len(order) == len(set(order)) == stop
                and np.isin(order, perm).all()
                and np.array_equal(order[:prefix], perm[:prefix])
                and (p != "random" or np.array_equal(order, perm[:stop])),
                "Source budget or prefix error",
            )
            for k, limit in enumerate(sizes_here[1:]):
                ids = train[order[:limit]]
                ev = d[ids]
                failed = ev.sum() < 3 or t[ids][ev].min() >= t[ids].max()
                require(
                    item["events"][k] == int(ev.sum())
                    and item["fail"][k] == int(failed)
                    and (not failed or (sc[m * 3 + k] == 0).all()),
                    "Source support error",
                )
            overlap[p].append(len(set(order[prefix:mid]) & base) / (mid - prefix))
            fail[p].append(item["fail"][1])
            events[p].append(item["events"][1])
            changed[p].append(item["changed"] / (mid - prefix))
            fallback[p].append(item["fallback"] / (mid - prefix))
    require((pairs > 0).all(), "Unscorable source partition")
    curves = wins / pairs[:, :, None]
    avg = curves.mean(axis=(0, 1))
    old = json.loads(PRIMARY.read_text())["policies"]["random"]["curve"]
    require(
        np.allclose(avg[:3], old[3:6], atol=1e-12, rtol=0) and abs(avg[-1] - old[-1]) < 1e-12,
        "Prior random or full ranking changed",
    )
    idx = 3 * POLICIES.index("proposed") + 1
    other = 3 * POLICIES.index("coverage") + 1
    shifts = (curves[:, :, idx] - curves[:, :, other]).mean(axis=1)
    methods = {}
    for k, p in enumerate(POLICIES):
        methods[p] = {
            "curve": avg[3 * k : 3 * k + 3].tolist(),
            "area": float(avg[3 * k : 3 * k + 3] @ [0.25, 0.5, 0.25]),
            "overlap": float(np.mean(overlap[p])),
            "fallback": float(np.mean(fallback[p])),
            "changed": float(np.mean(changed[p])),
            "events": float(np.mean(events[p])),
            "failures": sum(fail[p]),
        }
    return {
        "full": float(avg[-1]),
        "methods": methods,
        "shift": shifts.tolist(),
        "pairs": [int(pairs.min()), int(pairs.max())],
        "trajectories": len(rows),
    }


def read(verify=False):
    bundle = json.loads(LEDGER.read_text())
    require(bundle["inputs"] == inputs(), "Stale source result")
    data = load()
    rows = bundle["rows"]
    require(bundle["summary"] == aggregate(data, rows), "Source report mismatch")
    if verify:
        for i, job in enumerate(jobs(data)):
            if i in (0, 74, 149):
                require(rows[i] == trajectory(job), "Source refit mismatch")
    return bundle["summary"]


def run(workers):
    pre = inputs()
    data = load()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows = list(pool.map(trajectory, jobs(data)))
    summary = aggregate(data, rows)
    require(pre == inputs(), "Inputs changed")
    store(LEDGER, {"inputs": pre, "rows": rows, "summary": summary})
    print("Completed 150 source trajectories per policy. No external scoring.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=5)
    args = parser.parse_args()
    require(1 <= args.workers <= 10, "Invalid worker count")
    run(args.workers)
