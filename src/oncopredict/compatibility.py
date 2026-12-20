"""Evaluate the fixed shared reference on the original cohort only."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

from .benchmark import BUDGET, SPEC, fingerprint, run, sizes, split_indices
from .cohort import ROOT, load, require, sources
from .resampling import interval, paired
from .shared_genes import OUT, RULES, prepare, sha, target_file
from .survival import concordance_counts, fit, standardize, strict_pairs


def hashes():
    paths = [
        ROOT / p
        for p in [
            "configs/compatibility.json",
            "configs/validation_sources.tsv",
            "docs/compatibility_protocol.md",
        ]
    ]
    paths.extend(
        Path(__file__).with_name(m + ".py") for m in ("shared_genes", "compatibility", "resampling")
    )
    return {**fingerprint(), **{str(p.relative_to(ROOT)): sha(p.read_bytes()) for p in paths}}


def full_weighted(x, t, d, w):
    """Fits use distinct people. Multiplicity weights risk sets, scaling and test pairs."""
    values = []
    for seed in SPEC["partitions"]:
        count = np.zeros(2)
        for tr, te in split_indices(d, seed):
            a, b = standardize(x[tr], x[te], w[tr])
            pred = fit(a, t[tr], d[tr], SPEC["ridge"], w[tr]).predict(b)
            count += concordance_counts(pred, strict_pairs(t[te], d[te], w[te]))
        if count[1] == 0:
            return None
        values.append(count[0] / count[1])
    return float(np.mean(values))


def draw(args):
    i, original, common, time, event = args
    rng = np.random.default_rng([SPEC["bootstrap_seed"], i])
    ids, w = np.unique(rng.integers(len(time), size=len(time)), return_counts=True)
    t = time[ids]
    d = event[ids]
    row = {"draw": i, "distinct": len(ids), "events": int(d.sum())}
    for k, x in [("original", original[ids]), ("common", common[ids])]:
        gain = paired(x, t, d, w)
        if gain is None:
            return None
        full = full_weighted(x, t, d, w)
        if full is None:
            return None
        row[k + "_gain"] = gain
        row[k + "_full"] = full
    for quantity in ("gain", "full"):
        row["delta_" + quantity] = row["common_" + quantity] - row["original_" + quantity]
    return row


def resample(original, common, t, d, workers):
    n = RULES["bootstrap_draws"]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = ((i, original, common, t, d) for i in range(n))
        rows = []
        for i, record in enumerate(pool.map(draw, jobs, chunksize=2)):
            rows.append(record)
            if (i + 1) % 200 == 0:
                print(i + 1, "paired draws completed", flush=True)
    valid = [r for r in rows if r is not None]
    require(len(valid) > 0, "All paired draws failed")
    report = {
        "attempts": n,
        "valid": len(valid),
        "mean_distinct": float(np.mean([v["distinct"] for v in valid])),
        "intervals": {
            k: interval([v[k] for v in valid]) for k in valid[0] if k.endswith(("_gain", "_full"))
        },
    }
    save_json("bootstrap.json", rows)
    return report


def save_json(name, payload):
    (OUT / name).write_text(json.dumps(payload, allow_nan=False, sort_keys=True, indent=2) + "\n")


def orders(path):
    result = {}
    with path.open() as f:
        for line in f:
            record = json.loads(line)
            key = (record["partition"], record["fold"], record["start"], record["policy"])
            require(key not in result, "Duplicate order")
            result[key] = (record["test"], record["order"])
    return result


def compare_orders(old, new):
    """Compare only within the same source fold, seed and start."""
    require(old.keys() == new.keys(), "Different study designs")
    overlaps = []
    for key, (test, ids) in old.items():
        held, other = new[key]
        require(test == held and sorted(ids) == sorted(other), "Changed fold")
        ns = sizes(len(ids))
        require(ids[: ns[2]] == other[: ns[2]], "Changed acquisition prefix")
        if key[-1] == "random":
            require(ids == other, "Changed random control")
        else:
            require(key[-1] == "coverage", "Unexpected comparison")
            overlaps.append([len(set(ids[:n]) & set(other[:n])) / n for n in ns])
    return {
        "trajectories": len(overlaps),
        "mean_intersection": np.mean(overlaps, axis=0).tolist(),
        "identical_sets": np.sum(np.asarray(overlaps) == 1, axis=0).tolist(),
    }


def study(workers):
    OUT.mkdir(exist_ok=True, mode=0o700, parents=True)
    features, reference, diagnostics = prepare()
    (OUT / "reference.json").write_text(reference.encode())
    data = load()
    old = features["original"]
    require(np.array_equal(old, data.features[:, :2]), "Baseline features changed")
    results = {}
    for label, x in features.items():
        require(x.shape == (RULES["source_baseline"], 2), "Only baseline features are allowed")
        path = OUT / f"{label}.jsonl"
        finding = run(
            x,
            data.time,
            data.event,
            np.zeros(len(x)),
            ("random", "coverage"),
            SPEC["partitions"],
            SPEC["starts"],
            SPEC["ridge"],
            save=path,
        )
        finding["feature_rho"] = [float(spearmanr(a, b).statistic) for a, b in zip(old.T, x.T)]
        finding["orders"] = compare_orders(orders(OUT / "original.jsonl"), orders(path))
        results[label] = finding
        print(
            label,
            "C",
            round(finding["policies"]["random"]["curve"][-1], 6),
            "gain",
            round(finding["policies"]["coverage"]["gain"], 6),
            flush=True,
        )
    prior = ROOT / "runs/primary.json"
    if prior.is_file():
        previous = json.loads(prior.read_text())
        require(previous["hashes"] == fingerprint(), "Stale primary artifacts")
        for policy, details in results["original"]["policies"].items():
            want = previous["policies"][policy]
            require(
                np.allclose(details["curve"], want["curve"], atol=1e-12, rtol=0), "Prior C mismatch"
            )
            require(
                np.isclose(details["gain"], want["gain"], atol=1e-12, rtol=0), "Prior area mismatch"
            )
    for label in ("original", "common"):
        x = features[label]
        w = np.ones(len(x), dtype=int)
        gain = paired(x, data.time, data.event, w)
        full = full_weighted(x, data.time, data.event, w)
        primary = results[label]["policies"]["coverage"]
        require(
            abs(gain - primary["gain"]) < 1e-12 and abs(full - primary["curve"][-1]) < 1e-12,
            "Unweighted resampling estimators do not match the benchmark",
        )
    summary = {
        "hashes": hashes(),
        "version": RULES["version"],
        "budgets": BUDGET.tolist(),
        "source_n": len(data.time),
        "source_events": int(data.event.sum()),
        "target_predictions": 0,
        "references": diagnostics["references"],
        "shift": diagnostics["shift"],
        "results": results,
    }
    save_json("points.json", summary)
    summary["bootstrap"] = resample(old, features["common"], data.time, data.event, workers)
    save_json("study.json", summary)
    print("Completed paired study", summary["bootstrap"], flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    if args.fetch:
        sources(fetch=True)
        target_file(fetch=True)
        print("Verified three primary inputs and the Taiwan expression file.")
        return
    require(args.workers > 0, "Workers must be positive")
    study(args.workers)


if __name__ == "__main__":
    main()
