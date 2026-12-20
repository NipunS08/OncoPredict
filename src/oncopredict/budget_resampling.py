"""Patient-level bootstrap of the review costs, selection and survival model together."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from time import perf_counter

import numpy as np

from .acquisition import Vault, committee_value, cover_sequence, gains, kernel
from .benchmark import SPEC, permutation, sizes, split_indices
from .budget import OUT, PLAN, POLICIES, REFS, hashes, inputs, save
from .cohort import require
from .survival import concordance_counts, fit, standardize, strict_pairs


def farthest(k, perm, prefix, limit):
    chosen = list(perm[:prefix])
    used = np.zeros(len(k), bool)
    used[chosen] = True
    seen = k[:, chosen].max(axis=1)
    while len(chosen) < limit:
        remaining = perm[~used[perm]]
        pick = remaining[np.argmax(1 - seen[remaining])]
        chosen.append(pick)
        used[pick] = True
        seen = np.maximum(seen, k[:, pick])
    return np.asarray(chosen)


def adaptive(x, k, perm, w, vault, rng):
    """Only query paid records. Keep six *distinct* paid events as the outer gate."""
    prefix, middle, n = sizes(len(x))[2:5]
    t, d = vault.query(perm[:prefix])
    mass = w / w.sum()
    seen = k[:, vault.paid].max(axis=1)
    available = np.ones(len(x), bool)
    available[vault.paid] = False
    reverted = 0
    for end in (middle, n):
        while len(vault.paid) < end:
            size = min(2, end - len(vault.paid))
            options = perm[available[perm]]
            utility = None
            if d.sum() >= 6 and len(np.unique(t[d])) >= 3:
                # Duplicates add frequency, never permission to review an ID again.
                copies = np.repeat(np.arange(len(t)), w[vault.paid])
                utility = committee_value(
                    x[vault.paid][copies],
                    t[copies],
                    d[copies],
                    x[options],
                    rng,
                    "order",
                    SPEC["committee"],
                )
            reverted += size * int(utility is None)
            left = np.arange(len(options))
            batch = []
            for _ in range(size):
                score = gains(k, mass, seen, options[left])
                if utility is not None:
                    a = SPEC["order_alpha"]
                    score = (1 - a) * score + a * utility[left] / size
                best = left[np.argmax(score)]
                pick = options[best]
                batch.append(int(pick))
                left = left[left != best]
                available[pick] = False
                seen = np.maximum(seen, k[:, pick])
            t, d = vault.query(batch)
    return np.asarray(vault.paid), int(reverted)


def replay(x, t, d, weights, with_order=True, partitions=None, starts=None):
    """Return [C40,C60,C80] for nonadaptive policies, C60 for order and common C100."""
    partitions = SPEC["partitions"] if partitions is None else partitions
    starts = SPEC["starts"] if starts is None else starts
    if min(d.sum(), (~d).sum()) < SPEC["folds"]:
        return None
    require(
        weights.shape == d.shape
        and np.issubdtype(weights.dtype, np.integer)
        and np.all(weights > 0),
        "Expected positive integer patient frequencies",
    )
    width = 11 if with_order else 10
    curves = []
    fallbacks = np.zeros(width, int)
    reverted = 0
    eligible = 0
    for seed in partitions:
        wins = np.zeros((len(starts), width))
        total = 0
        for fold, (tr, te) in enumerate(split_indices(d, seed)):
            w = weights[tr]
            a, b = standardize(x[tr], x[te], w)
            k = kernel(a)
            pairs = strict_pairs(t[te], d[te], weights[te])
            total += pairs[2].sum()
            ns = sizes(len(tr))
            base = fit(a, t[tr], d[tr], SPEC["ridge"], w)
            wins[:, 0] += concordance_counts(base.predict(b), pairs)[0]
            fallbacks[0] += int(bool(base.reason)) * len(starts)
            for j, start in enumerate(starts):
                perm = permutation(len(tr), seed, start, fold)
                coverage = cover_sequence(k, perm, ns[2], w / w.sum(), ns[5])
                diversity = farthest(k, perm, ns[2], ns[5])
                sets = [seq[:n] for seq in (perm, coverage, diversity) for n in ns[3:6]]
                if with_order:
                    ids, n_reverted = adaptive(
                        a,
                        k,
                        perm,
                        w,
                        Vault(t[tr], d[tr]),
                        np.random.default_rng([seed, start, fold, 738]),
                    )
                    sets.append(ids)
                    reverted += n_reverted
                    eligible += int(ns[4] - ns[2])
                for col, sel in enumerate(sets, start=1):
                    take = np.sort(sel)
                    idx = tr[take]
                    model = fit(a[take], t[idx], d[idx], SPEC["ridge"], w[take])
                    fallbacks[col] += int(bool(model.reason))
                    wins[j, col] += concordance_counts(model.predict(b), pairs)[0]
        if total == 0:
            return None
        curves.append((wins / total).mean(axis=0))
    c = np.mean(curves, axis=0)
    out = {"full": float(c[0]), "fit_fallbacks": fallbacks.tolist()}
    for j, p in enumerate(POLICIES[:3]):
        out[p] = c[1 + 3 * j : 4 + 3 * j].tolist()
    if with_order:
        out.update(order=float(c[-1]), order_reverted=reverted, order_eligible=eligible)
    return out


def sample_ids(n, i):
    rng = np.random.default_rng([SPEC["bootstrap_seed"], i])
    return np.unique(rng.integers(n, size=n), return_counts=True)


def draw(job):
    i, features, t, d = job
    ids, w = sample_ids(len(t), i)
    row = {"draw": i, "distinct": len(ids), "events": int(d[ids].sum())}
    for label in REFS:
        r = replay(features[label][ids], t[ids], d[ids], w, i < PLAN["adaptive_bootstraps"])
        if r is None:
            return {
                **{name: row[name] for name in ("draw", "distinct", "events")},
                "unsupported": True,
            }
        row[label] = r
    return row


def validate_point(results, features, t, d):
    """An unweighted resample must match the separately executed full benchmark."""
    for label in REFS:
        r = replay(features[label], t, d, np.ones(len(t), int))
        for p in POLICIES:
            expected = results[label]["policies"][p]["curve"]
            actual = r[p]
            target = expected[3:6] if p != "order" else expected[4]
            require(
                np.allclose(actual, target, rtol=0, atol=1e-12)
                and abs(r["full"] - expected[-1]) < 1e-12,
                f"Unweighted check failed for {label}/{p}",
            )
        print(f"{label} unweighted replay agrees.", flush=True)


def run(workers):
    require(workers > 0, "Workers must be positive")
    begin = perf_counter()
    data, features = inputs()
    points = json.loads((OUT / "points.json").read_text())
    require(points["hashes"] == hashes(), "Refresh the point results")
    validate_point(points["results"], features, data.time, data.event)
    n = PLAN["bootstraps"]
    require(0 < PLAN["adaptive_bootstraps"] <= n, "Invalid order study size")
    study_hashes = hashes("budget_resampling")
    # Interleave costly and cheap draws, avoiding stragglers at the end of a parallel run.
    queue = np.random.default_rng(1060).permutation(n).tolist()
    ordered = [None] * n
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = ((i, features, data.time, data.event) for i in queue)
        for j, row in enumerate(pool.map(draw, jobs), 1):
            ordered[row["draw"]] = row
            if j in (10, 25, 50) or j % 100 == 0:
                print(
                    j,
                    "paired draws completed in",
                    round(perf_counter() - begin, 1),
                    "s",
                    flush=True,
                )
    require(all(row is not None for row in ordered), "Incomplete bootstrap")
    require(study_hashes == hashes("budget_resampling"), "Experiment changed during replay")
    save("bootstrap.json", {"hashes": study_hashes, "rows": ordered})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=5)
    run(parser.parse_args().workers)
