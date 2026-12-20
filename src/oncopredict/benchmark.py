"""Blinded replays with paired partitions, budgets and initial reviews.

The evaluator aggregates integer concordant and comparable pairs within each
partition before averaging over partitions and initial permutations.
"""

import argparse
import hashlib
import json
import platform
from pathlib import Path
from time import perf_counter

import numpy as np
from sklearn.model_selection import KFold, StratifiedKFold

from .acquisition import Vault, choose, cover_sequence, kernel
from .cohort import ROOT, load, require
from .survival import concordance_counts, fit, standardize, strict_pairs

SPEC = json.loads((ROOT / "configs/protocol.json").read_text())
BUDGET = np.array(SPEC["budgets"])
AREA = np.array([SPEC["area_weights"].get(str(f), 0.0) for f in BUDGET])
POLICIES = (
    "random",
    "coverage",
    "diversity",
    "grade_coverage",
    "entropy",
    "filter",
    "order",
    "yield",
    "undiscounted",
    "utility",
)


def fingerprint():
    paths = [
        ROOT / p
        for p in ("configs/protocol.json", "docs/protocol.md", "data/sources.tsv", "uv.lock")
    ]
    paths.extend(
        Path(__file__).with_name(f + ".py")
        for f in ["benchmark", "survival", "cohort", "acquisition"]
    )
    return {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}


def split_indices(d, seed, balance=True):
    method = StratifiedKFold if balance else KFold
    return method(n_splits=SPEC["folds"], shuffle=True, random_state=seed).split(
        np.arange(len(d)), d
    )


def permutation(n, partition, start, fold):
    return np.random.default_rng([partition, start, fold]).permutation(n)


def sizes(n):
    return (BUDGET * n + 99) // 100


def predict_paid(x, xt, t, d, paid, penalty=1.0):
    order = np.argsort(paid)
    selected = np.asarray(paid)[order]
    model = fit(x[selected], t[order], d[order], penalty)
    return model.predict(xt), model.reason


def replay(policy, x, xt, k, grade, vault, perm, rng, penalty=1.0):
    ns = sizes(len(x))
    prefix = ns[2]
    uniform = np.ones(len(x)) / len(x)
    if policy == "coverage":
        sequence = cover_sequence(k, perm, prefix, uniform, len(x))
    else:
        sequence = perm
    scores = []
    ledger = []
    t = np.empty(0, dtype=float)
    d = np.empty(0, dtype=bool)
    available = np.ones(len(x), bool)
    for percent, n in zip(BUDGET, ns):
        fallback = 0
        while len(vault.paid) < n:
            current = len(vault.paid)
            if n <= prefix or policy in ("random", "coverage"):
                ids = sequence[current:n]
            else:
                ids, failed = choose(
                    policy,
                    x,
                    k,
                    vault.paid,
                    perm[available[perm]],
                    t,
                    d,
                    min(2, n - current),
                    rng,
                    SPEC["order_alpha"],
                    SPEC["committee"],
                    grade,
                )
                fallback += len(ids) * int(failed)
            t, d = vault.query(ids)
            available[ids] = False
        pred, reason = predict_paid(x, xt, t, d, vault.paid, penalty)
        scores.append(pred)
        ledger.append(
            {
                "budget": int(percent),
                "paid": int(n),
                "events": int(d.sum()),
                "fit_failure": reason,
                "policy_fallback": int(fallback),
            }
        )
    return np.stack(scores), ledger, vault.paid.copy()


def run(x, t, d, grade, policies, partitions, starts, penalty=1.0, balanced=True, save=None):
    shape = (len(partitions), len(starts), len(policies), len(BUDGET))
    counts = np.zeros((*shape, 2))
    fail = np.zeros(shape)
    events = np.zeros(shape)
    fallback = np.zeros(shape)
    reviews = set()
    rows = []
    unsupported = 0
    for r, seed in enumerate(partitions):
        for fold, (train, test) in enumerate(split_indices(d, seed, balanced)):
            require(not np.intersect1d(train, test).size, "Patient overlap")
            a, b = standardize(x[train], x[test])
            k = kernel(a)
            pairs = strict_pairs(t[test], d[test])
            unsupported += int(len(pairs[0]) == 0)
            reviews.add(tuple(map(int, sizes(len(train)))))
            for s, start in enumerate(starts):
                perm = permutation(len(train), seed, start, fold)
                predictions = []
                for j, policy in enumerate(policies):
                    vault = Vault(t[train], d[train])
                    score, log, order = replay(
                        policy,
                        a,
                        b,
                        k,
                        grade[train],
                        vault,
                        perm,
                        np.random.default_rng([seed, start, fold, 738]),
                        penalty,
                    )
                    require(sorted(order) == list(range(len(train))), "Unpaid or repeated query")
                    require(
                        np.array_equal(order[: sizes(len(train))[2]], perm[: sizes(len(train))[2]]),
                        "Inconsistent seed",
                    )
                    predictions.append(score)
                    for m, item in enumerate(log):
                        fail[r, s, j, m] += bool(item["fit_failure"])
                        events[r, s, j, m] += item["events"]
                        fallback[r, s, j, m] += item["policy_fallback"]
                    if save is not None:
                        rows.append(
                            {
                                "partition": seed,
                                "start": start,
                                "fold": fold,
                                "policy": policy,
                                "test": test.tolist(),
                                "order": train[order].tolist(),
                                "ledger": log,
                                "scores": score.tolist(),
                            }
                        )
                # Scores never return to a selector. Check shared prefix and full-data equality.
                predictions = np.array(predictions)
                shared = predictions[:, [0, 1, 2, -1], :]
                require(np.allclose(shared, shared[:1], rtol=0, atol=1e-12), "Boundary mismatch")
                for j, scores in enumerate(predictions):
                    for m, y in enumerate(scores):
                        counts[r, s, j, m] += concordance_counts(y, pairs)
    require(np.all(counts[..., 1] > 0), "No comparable held-out pairs in a partition")
    curves = counts[..., 0] / counts[..., 1]
    areas = curves @ AREA
    summary = {}
    for j, policy in enumerate(policies):
        means = curves[:, :, j, :].mean(axis=(0, 1))
        summary[policy] = {
            "curve": means.tolist(),
            "area": float(areas[:, :, j].mean()),
            "gain": float((areas[:, :, j] - areas[:, :, 0]).mean()),
            "fit_failure_rate": (fail[:, :, j, :].mean(axis=(0, 1)) / SPEC["folds"]).tolist(),
            "events": (events[:, :, j, :].mean(axis=(0, 1)) / SPEC["folds"]).tolist(),
            "policy_fallback_reviews": float(
                fallback[:, :, j, :].sum(axis=2).mean() / SPEC["folds"]
            ),
        }
    if save is not None:
        with save.open("w") as out:
            for row in rows:
                out.write(json.dumps(row, allow_nan=False) + "\n")
    diffs = areas[:, :, 1] - areas[:, :, 0]
    return {
        "policies": summary,
        "review_counts": [list(v) for v in sorted(reviews)],
        "partition_effects": diffs.mean(axis=1).tolist(),
        "trajectory_sd": float(diffs.std()),
        "comparable_pairs": counts[:, 0, 0, -1, 1].astype(int).tolist(),
        "unsupported_folds": unsupported,
        "partitions": len(partitions),
        "starts": len(starts),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--mode", choices=["pilot", "primary", "adaptive", "sensitivity"], default="primary"
    )
    args = parser.parse_args()
    start = perf_counter()
    data = load()
    output = ROOT / "runs"
    output.mkdir(exist_ok=True, mode=0o700)
    mode = args.mode
    partitions = SPEC["partitions"]
    starts = SPEC["starts"]
    if mode == "pilot":
        partitions, starts = partitions[:1], starts[:1]
    policies = POLICIES if mode in ("adaptive", "pilot") else POLICIES[:2]
    params = (data.features[:, :2], data.time, data.event, data.features[:, 2])
    if mode == "sensitivity":
        results = {}
        for name, ridge, balanced in [
            ("lower_penalty", 0.1, True),
            ("higher_penalty", 10.0, True),
            ("unstratified", 1.0, False),
        ]:
            results[name] = run(*params, policies, partitions, starts, ridge, balanced)
        landmark = SPEC["early_landmark_years"]
        keep = data.time > landmark
        results["landmark"] = run(
            data.features[keep, :2],
            data.time[keep] - landmark,
            data.event[keep],
            data.features[keep, 2],
            policies,
            partitions,
            starts,
        )
        results["landmark_n"] = int(keep.sum())
    else:
        results = run(
            *params, policies, partitions, starts, SPEC["ridge"], save=output / f"{mode}.jsonl"
        )
    results.update(
        mode=mode,
        audit=data.audit,
        seconds=perf_counter() - start,
        hashes=fingerprint(),
        python=platform.python_version(),
    )
    (output / f"{mode}.json").write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
    print(mode, round(results["seconds"], 2), "s")
    for p, item in results.get("policies", {}).items():
        print(p, np.round(item["curve"], 4), round(item["gain"], 5))


if __name__ == "__main__":
    main()
