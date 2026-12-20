"""Replay the primary contrast inside patient resamples and check full-budget signal."""

import argparse
import hashlib
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from time import perf_counter

import numpy as np

from .acquisition import cover_sequence, kernel
from .benchmark import AREA, SPEC, fingerprint, permutation, sizes, split_indices
from .cohort import ROOT, load, require
from .survival import concordance_counts, fit, standardize, strict_pairs


def paired(x, t, d, weights, partitions=None, starts=None):
    """Only score the three checkpoints that contribute to the primary area.

    Each row represents one distinct person. A copy is never eligible for
    a second review, nor can it appear on the opposite side of a split.
    """
    partitions = SPEC["partitions"] if partitions is None else partitions
    starts = SPEC["starts"] if starts is None else starts
    if min(d.sum(), (~d).sum()) < SPEC["folds"]:
        return None
    checkpoint = np.flatnonzero(AREA)
    diffs = []
    for seed in partitions:
        counts = np.zeros((len(starts), 2, len(checkpoint), 2))
        for fold, (tr, te) in enumerate(split_indices(d, seed)):
            w = weights[tr]
            a, b = standardize(x[tr], x[te], w)
            k = kernel(a)
            pairs = strict_pairs(t[te], d[te], weights[te])
            ns = sizes(len(tr))
            for s, start in enumerate(starts):
                perm = permutation(len(tr), seed, start, fold)
                cov = cover_sequence(k, perm, ns[2], w / w.sum(), ns[checkpoint[-1]])
                for j, order in enumerate((perm, cov)):
                    for m, index in enumerate(checkpoint):
                        take = np.sort(order[: ns[index]])
                        ids = tr[take]
                        model = fit(a[take], t[ids], d[ids], SPEC["ridge"], w[take])
                        counts[s, j, m] += concordance_counts(model.predict(b), pairs)
        if np.any(counts[..., 1] <= 0):
            return None
        area = (counts[..., 0] / counts[..., 1]) @ AREA[checkpoint]
        diffs.append((area[:, 1] - area[:, 0]).mean())
    return float(np.mean(diffs))


def full_signal(x, t, d):
    """Starts and policies coincide at 100%."""
    values = []
    for seed in SPEC["partitions"]:
        counts = np.zeros(2)
        for tr, te in split_indices(d, seed):
            a, b = standardize(x[tr], x[te])
            score = fit(a, t[tr], d[tr], SPEC["ridge"]).predict(b)
            counts += concordance_counts(score, strict_pairs(t[te], d[te]))
        require(counts[1] > 0, "Permutation produced no pairs")
        values.append(counts[0] / counts[1])
    return float(np.mean(values))


def replicate(args):
    mode, i, x, t, d = args
    if mode == "perm":
        perm = np.random.default_rng([SPEC["permutation_seed"], i]).permutation(len(t))
        return full_signal(x, t[perm], d[perm])
    if mode == "delete":
        keep = np.arange(len(t)) != i
        return paired(x[keep], t[keep], d[keep], np.ones(len(t) - 1, int))
    rng = np.random.default_rng([SPEC["bootstrap_seed"], i])
    ids, w = np.unique(rng.integers(len(t), size=len(t)), return_counts=True)
    return [len(ids), int(d[ids].sum()), paired(x[ids], t[ids], d[ids], w)]


def interval(values):
    return np.quantile(values, [0.025, 0.975]).tolist()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument("--bootstrap", type=int, default=1000)
    parser.add_argument("--permutations", type=int, default=999)
    args = parser.parse_args()
    require(min(vars(args).values()) >= 1, "All parameters must be positive")
    begin = perf_counter()
    data = load()
    x, t, d = data.features[:, :2], data.time, data.event
    path = ROOT / "runs"
    primary = json.loads((path / "primary.json").read_text())
    require(primary["hashes"] == fingerprint(), "Stale primary run")
    delta = paired(x, t, d, np.ones(len(t), int))
    signal = full_signal(x, t, d)
    require(abs(delta - primary["policies"]["coverage"]["gain"]) < 1e-10, "Replay discrepancy")
    require(abs(signal - primary["policies"]["random"]["curve"][-1]) < 1e-10, "C discrepancy")
    print("Unweighted replay agrees.", flush=True)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:

        def batch(mode, n, offset=0):
            jobs = ((mode, i, x, t, d) for i in range(offset, offset + n))
            return list(pool.map(replicate, jobs, chunksize=2))

        boot = []
        valid = []
        while len(valid) < args.bootstrap:
            n = min(100, args.bootstrap - len(valid))
            chunk = batch("boot", n, len(boot))
            boot.extend(chunk)
            valid.extend([r[2] for r in chunk if r[2] is not None])
            print(len(valid), "valid draws at", round(perf_counter() - begin, 1), "s", flush=True)
            require(len(boot) <= 2 * args.bootstrap, "Too many unsupported resamples")
        influence = batch("delete", len(t))
        null = batch("perm", args.permutations)
    require(None not in influence, "Unsupported deletion")
    result = {
        "hashes": fingerprint(),
        "module_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "seconds": perf_counter() - begin,
        "workers": args.workers,
        "estimate": delta,
        "bootstrap_valid": len(valid),
        "attempts": len(boot),
        "distinct_n": np.mean([v[0] for v in boot]),
        "distinct_events": np.mean([v[1] for v in boot]),
        "range_n": [min(v[0] for v in boot), max(v[0] for v in boot)],
        "interval": interval(valid),
        "stability": {str(n): interval(valid[:n]) for n in [100, 500, 1000] if n <= len(valid)},
        "bootstrap_mean": float(np.mean(valid)),
        "deletions": len(influence),
        "deletion_range": [min(influence), max(influence)],
        "positive_deletions": sum(v > 0 for v in influence),
        "permutations": len(null),
        "full_signal": signal,
        "null_interval": interval(null),
        "null_mean": float(np.mean(null)),
        "null_ge": sum(v >= signal for v in null),
    }
    (path / "draws.json").write_text(
        json.dumps({"bootstrap": boot, "deletions": influence, "null": null}, allow_nan=False)
    )
    (path / "uncertainty.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print("Paired interval", result["interval"], "permutations >= observed", result["null_ge"])


if __name__ == "__main__":
    main()
