"""Check matched source-only review ledgers and independently recount held-out pairs."""

import json
from itertools import combinations

import numpy as np

from .benchmark import BUDGET, SPEC, permutation, split_indices
from .cohort import require

POLICIES = ("random", "coverage", "diversity", "order")
REFERENCES = ("original", "common")
PREFIX = 2
SIXTY = 4


def read_rows(path, policies=POLICIES, prior=False):
    records = {}
    with path.open() as stream:
        for line in stream:
            row = json.loads(line)
            key = tuple(row[k] for k in ("partition", "start", "fold", "policy"))
            if prior and row["policy"] not in policies:
                continue
            require(all(type(v) is int for v in key[:3]), "Invalid trajectory identifier")
            require(key not in records, "Duplicate trajectory")
            records[key] = row
    return records


def check_prior(path, rows, policies):
    if not path.is_file():
        return 0
    previous = read_rows(path, policies, prior=True)
    expected = {k: v for k, v in rows.items() if k[-1] in policies}
    require(previous == expected, f"Prior ledger mismatch in {path.name}")
    return len(previous)


def held_out_pairs(time, event):
    """Enumerate unordered pairs explicitly, earlier event first. Tied times never count."""
    pairs = []
    for a, b in combinations(range(len(time)), 2):
        if time[b] < time[a]:
            a, b = b, a
        if time[a] < time[b] and event[a]:
            pairs.append((a, b))
    return np.asarray(pairs, dtype=int).reshape(-1, 2).T


def doubled_credit(scores, pairs):
    """Scores are budget by held-out row. Integer credits of 0, 1 or 2 avoid rounding."""
    first, last = pairs
    a, b = scores[:, first], scores[:, last]
    return 2 * (a > b).sum(axis=1) + (a == b).sum(axis=1)


def overlap(left, right, prefix, paid):
    """Set overlap with and without the initial random reviews, plus exact set equality."""
    require(0 <= prefix < paid <= len(left) == len(right), "Invalid overlap budget")
    require(np.array_equal(left[:prefix], right[:prefix]), "Different random prefix")
    a, b = set(left[:paid]), set(right[:paid])
    require(len(a) == len(b) == paid, "Repeated review")
    shared = len(a & b)
    return shared / paid, (shared - prefix) / (paid - prefix), int(a == b)


def summarize(values):
    total, tail, identical = np.asarray(values).T
    return {
        "overlap": float(total.mean()),
        "tail": float(tail.mean()),
        "identical": int(identical.sum()),
    }


def validate(row, train, test, random_order, ns, data):
    """Check review provenance, outcome counts, failure reason and fallback charges."""
    order = row["order"]
    require(all(type(i) is int for i in order + row["test"]), "Invalid patient index")
    require(np.array_equal(row["test"], test), "Held-out patient mismatch")
    require(np.array_equal(sorted(order), train), "Training pool mismatch")
    require(order[: ns[PREFIX]] == random_order[: ns[PREFIX]], "Incorrect initial prefix")
    if row["policy"] == "random":
        require(order == random_order, "Incorrect random order")
    require(len(row["ledger"]) == len(ns), "Missing budget")
    scores = np.asarray(row["scores"], dtype=float)
    require(scores.shape == (len(ns), len(test)) and np.isfinite(scores).all(), "Invalid scores")
    t, d = data.time[order], data.event[order]
    counts = np.zeros((3, len(ns)), dtype=int)
    fallback = 0
    for i, (n, log) in enumerate(zip(ns, row["ledger"])):
        for k in ("budget", "paid", "events", "policy_fallback"):
            require(type(log[k]) is int, "Invalid ledger count")
        require(log["budget"] == BUDGET[i] and log["paid"] == n, "Incorrect review cost")
        events = int(d[:n].sum())
        require(log["events"] == events, "Incorrect event count")
        reason = log["fit_failure"]
        if events < 3:
            require(reason == "under_three_events", "Missing sparse failure")
        elif t[:n][d[:n]].min() >= t[:n].max():
            require(reason == "no_pair", "Missing no-pair failure")
        else:
            require(reason in ("", "numerical_failure"), "Invalid failure reason")
        if reason:
            require(np.all(scores[i] == 0), "Failure must receive tied zero scores")
        counts[:, i] = n, int(bool(reason)), events
        charged = log["policy_fallback"]
        if row["policy"] != "order" or i <= PREFIX:
            require(charged == 0, "Ineligible fallback")
        else:
            # A fallback flag applies to a whole batch of up to two queries.
            # Fewer than six paid events or three event times forces fallback.
            minimum = 0
            for before in range(ns[i - 1], n, 2):
                seen = t[:before][d[:before]]
                if len(seen) < 6 or len(set(seen)) < 3:
                    minimum += min(2, n - before)
            width = n - ns[i - 1]
            require(minimum <= charged <= width, "Invalid order fallback count")
            require(width % 2 or charged % 2 == 0, "Partial fallback batch")
            if i <= SIXTY:
                fallback += charged
    return scores, counts, fallback


def audit(folder, data):
    """Return aggregate source-only checks. The two input ledgers use global patient indices."""
    require(BUDGET.tolist() == [5, 10, 20, 40, 60, 80, 100], "Unexpected checkpoints")
    ledgers = {ref: read_rows(folder / f"{ref}.jsonl") for ref in REFERENCES}
    keys = {
        (seed, start, fold, policy)
        for seed in SPEC["partitions"]
        for start in SPEC["starts"]
        for fold in range(SPEC["folds"])
        for policy in POLICIES
    }
    require(all(set(rows) == keys for rows in ledgers.values()), "Unmatched trajectories")
    totals = np.zeros((2, len(POLICIES), 3, len(BUDGET)), dtype=int)
    fallback = dict.fromkeys(REFERENCES, 0)
    between = {p: [] for p in POLICIES}
    within = {ref: [] for ref in REFERENCES}
    chance = []
    eligible = 0
    curves = []
    for seed in SPEC["partitions"]:
        folds = list(split_indices(data.event, seed))
        pairs = [held_out_pairs(data.time[test], data.event[test]) for _, test in folds]
        denominator = 2 * sum(pair.shape[1] for pair in pairs)
        require(denominator > 0, "No held-out pairs in partition")
        full = {}
        for start in SPEC["starts"]:
            wins = np.zeros((2, len(POLICIES), len(BUDGET)), dtype=int)
            for fold, (train, test) in enumerate(folds):
                pool = len(train)
                ns = [int((pool * p + 99) // 100) for p in BUDGET]
                prefix, paid = ns[PREFIX], ns[SIXTY]
                random_order = train[permutation(pool, seed, start, fold)].tolist()
                selected = {}
                for r, ref in enumerate(REFERENCES):
                    common_scores = None
                    common_failures = None
                    for j, policy in enumerate(POLICIES):
                        row = ledgers[ref][seed, start, fold, policy]
                        y, counts, charged = validate(row, train, test, random_order, ns, data)
                        selected[ref, policy] = row["order"]
                        totals[r, j] += counts
                        fallback[ref] += charged
                        wins[r, j] += doubled_credit(y, pairs[fold])
                        # Full review is invariant across policies and random starts
                        # within each fold and feature reference.
                        expected = full.setdefault((ref, fold), y[-1])
                        require(
                            np.allclose(y[-1], expected, rtol=0, atol=1e-12), "Full score mismatch"
                        )
                        if j == 0:
                            common_scores = y[: PREFIX + 1]
                            common_failures = counts[1, : PREFIX + 1]
                        require(
                            np.allclose(y[: PREFIX + 1], common_scores, rtol=0, atol=1e-12)
                            and np.array_equal(counts[1, : PREFIX + 1], common_failures),
                            "Initial prediction mismatch",
                        )
                    within[ref].append(
                        overlap(selected[ref, "order"], selected[ref, "coverage"], prefix, paid)
                    )
                for policy in POLICIES:
                    between[policy].append(
                        overlap(
                            selected["original", policy], selected["common", policy], prefix, paid
                        )
                    )
                # Two independent uniform subsets of the remaining patients,
                # conditional on the common prefix. Random itself is paired.
                chance.append((paid - prefix) / (pool - prefix))
                eligible += paid - prefix
            curves.append(wins / denominator)

    def by_policy(array):
        return {
            ref: {p: array[r, j].tolist() for j, p in enumerate(POLICIES)}
            for r, ref in enumerate(REFERENCES)
        }

    linked = {
        "original": check_prior(folder.parent / "adaptive.jsonl", ledgers["original"], POLICIES),
        "common": check_prior(
            folder.parent / "compatibility/common.jsonl", ledgers["common"], POLICIES[:2]
        ),
    }
    grouped = np.asarray(curves).reshape(
        len(SPEC["partitions"]), len(SPEC["starts"]), len(REFERENCES), len(POLICIES), len(BUDGET)
    )
    paired = (grouped[..., SIXTY] - grouped[..., -1]).mean(axis=1)
    return {
        "curves": by_policy(np.mean(curves, axis=0)),
        "partition_differences": by_policy(paired.transpose(1, 2, 0)),
        "between": {k: summarize(v) for k, v in between.items()},
        "within": {k: summarize(v) for k, v in within.items()},
        "chance_tail": float(np.mean(chance)),
        "trajectories": len(chance),
        "paid": by_policy(totals[:, :, 0]),
        "failed": by_policy(totals[:, :, 1]),
        "events": by_policy(totals[:, :, 2]),
        "fallback60": fallback,
        "eligible60": int(eligible),
        "linked": linked,
    }
