"""Paired 60% sensitivity of order-based review to the inner event threshold.

This module keeps the original selection code and protocol unchanged. The
reference arm must reproduce historical review order, fallbacks, scores and C.
"""

import hashlib
import json
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from .acquisition import Vault, disagreement, gains, kernel
from .benchmark import BUDGET, SPEC, fingerprint, permutation, predict_paid, sizes, split_indices
from .cohort import ROOT, load, require
from .survival import concordance_counts, fit, increments, standardize, strict_pairs

TARGET = int(np.flatnonzero(BUDGET == 60)[0])
PREFIX = int(np.flatnonzero(BUDGET == 20)[0])


@dataclass
class Counts:
    committees: int = 0
    attempts: int = 0
    under_three_rows: int = 0
    under_three_people_only: int = 0
    rejected_for_threshold: int = 0
    rejected_other: int = 0
    usable: int = 0
    fallback_reviews: int = 0
    final_fit_failures: int = 0


def accept_draw(ix, d, strict, counts):
    """Rows are in bootstrap order. Indices refer to distinct paid individuals."""
    event_ids = ix[d[ix]]
    few_rows = len(event_ids) < 3
    few_people_only = not few_rows and len(np.unique(event_ids)) < 3
    counts.attempts += 1
    counts.under_three_rows += int(few_rows)
    counts.under_three_people_only += int(few_people_only)
    if few_rows or (strict and few_people_only):
        counts.rejected_for_threshold += 1
        return False
    return True


def utility(train, t, d, candidates, rng, strict, counts):
    """Mirror acquisition.committee_value for order only, retaining sampled IDs."""
    anchors = np.unique(t[d])
    if d.sum() < 6 or len(anchors) < 3:
        return None
    counts.committees += 1
    members = SPEC["committee"]
    samples = []
    for _ in range(members):
        ix = rng.integers(len(t), size=len(t))
        # No replacement draw after rejection. Preserve multiplicities in all fits.
        if not accept_draw(ix, d, strict, counts):
            continue
        tx, dx, xx = t[ix], d[ix], train[ix]
        model = fit(xx, tx, dx)
        if model.reason:
            counts.rejected_other += 1
            continue
        counts.usable += 1
        jumps, h = increments(tx, dx, model.predict(xx))
        c, n = np.unique(tx[~dx], return_counts=True)
        at_risk = ((tx[None, :] > c[:, None]) | ((tx[None, :] == c[:, None]) & ~dx)).sum(axis=1)
        survival_c = np.r_[1.0, np.cumprod(1 - n / at_risk)]
        rates = np.exp(model.predict(candidates))
        s = np.exp(-np.cumsum(h)[:, None] * rates)
        before = np.vstack([np.ones(len(candidates)), s[:-1]])
        mass = (before - s) * survival_c[np.searchsorted(c, jumps), None]
        cum = np.vstack([np.zeros(len(candidates)), mass.cumsum(axis=0)])
        a = cum[np.searchsorted(jumps, anchors)]
        b = np.vstack([np.ones(len(candidates)), s])[np.searchsorted(jumps, anchors, side="right")]
        b *= survival_c[np.searchsorted(c, anchors, side="right"), None]
        samples.append((a, b, tx.max()))
    if len(samples) < 0.8 * members:
        return None
    supported = anchors <= min(sample[2] for sample in samples)
    if supported.sum() < 3:
        return None
    return disagreement(
        np.stack([a for a, _, _ in samples])[:, supported],
        np.stack([b for _, b, _ in samples])[:, supported],
    )


def select(k, paid, remaining, size, extra):
    """Frozen utility for the batch, successive marginal coverage and stable ties."""
    seen = k[:, paid].max(axis=1)
    mass = np.full(len(k), 1 / len(k))
    alpha = SPEC["order_alpha"]
    options = np.arange(len(remaining))
    selected = []
    for _ in range(size):
        gain = gains(k, mass, seen, remaining[options])
        if extra is not None:
            gain = (1 - alpha) * gain + alpha * extra[options] / size
        best = options[np.argmax(gain)]
        pick = remaining[best]
        selected.append(pick)
        seen = np.maximum(seen, k[:, pick])
        options = options[options != best]
    return selected


def trajectory(x, xt, k, vault, perm, rng, strict, counts):
    ns = sizes(len(x))
    available = np.ones(len(x), bool)
    t, d = vault.query(perm[: ns[PREFIX]])
    available[vault.paid] = False
    fallback = []
    for n in ns[PREFIX + 1 : TARGET + 1]:
        misses = 0
        while len(vault.paid) < n:
            remaining = perm[available[perm]]
            size = min(2, int(n) - len(vault.paid))
            extra = utility(x[vault.paid], t, d, x[remaining], rng, strict, counts)
            ids = select(k, vault.paid, remaining, size, extra)
            if extra is None:
                misses += size
            t, d = vault.query(ids)
            available[ids] = False
        counts.fallback_reviews += misses
        fallback.append(misses)
    scores, reason = predict_paid(x, xt, t, d, vault.paid, SPEC["ridge"])
    counts.final_fit_failures += int(bool(reason))
    return np.array(vault.paid), scores, reason, fallback


def read_reference(path):
    rows = {}
    with path.open() as f:
        for line in f:
            r = json.loads(line)
            if r["policy"] != "order":
                continue
            key = (r["partition"], r["start"], r["fold"])
            require(key not in rows, "Repeated order trajectory")
            rows[key] = r
    return rows


def compare(row, train, test, history):
    order, scores, reason, fallback = history
    require(np.array_equal(test, row["test"]), "Holdout differs")
    require(np.array_equal(train[order], row["order"][: len(order)]), "Review order differs")
    require(
        fallback == [v["policy_fallback"] for v in row["ledger"][PREFIX + 1 : TARGET + 1]],
        "Fallback totals differ",
    )
    entry = row["ledger"][TARGET]
    require(
        entry["budget"] == 60 and entry["paid"] == len(order) and entry["fit_failure"] == reason,
        "Reference checkpoint differs",
    )
    reference = np.asarray(row["scores"][TARGET])
    require(np.allclose(scores, reference, atol=1e-12, rtol=0), "Held-out scores differ")
    return reference


def analyse(data, reference):
    x, t, d = data.features[:, :2], data.time, data.event
    seeds, starts = SPEC["partitions"], SPEC["starts"]
    n = len(seeds) * len(starts) * SPEC["folds"]
    require(len(reference) == n, "Expected one order replay per fold, start and partition")
    totals = [Counts(), Counts()]
    counts = np.zeros((len(seeds), len(starts), 3, 2))
    overlap = []
    changed_orders = changed_sets = swaps = 0
    for r, seed in enumerate(seeds):
        for fold, (tr, te) in enumerate(split_indices(d, seed)):
            a, b = standardize(x[tr], x[te])
            k = kernel(a)
            pairs = strict_pairs(t[te], d[te])
            for s, start in enumerate(starts):
                perm = permutation(len(tr), seed, start, fold)
                arms = [
                    trajectory(
                        a,
                        b,
                        k,
                        Vault(t[tr], d[tr]),
                        perm,
                        np.random.default_rng([seed, start, fold, 738]),
                        bool(j),
                        c,
                    )
                    for j, c in enumerate(totals)
                ]
                orig = compare(reference[seed, start, fold], tr, te, arms[0])
                for j, score in enumerate([arms[0][1], arms[1][1], orig]):
                    counts[r, s, j] += concordance_counts(score, pairs)
                left, right = arms[0][0], arms[1][0]
                require(len(left) == len(right) == sizes(len(tr))[TARGET], "Unequal budgets")
                shared = len(set(left) & set(right))
                changed_orders += int(not np.array_equal(left, right))
                changed_sets += int(shared != len(right))
                swaps += len(right) - shared
                overlap.append(shared / len(right))
    require(np.all(counts[..., 1] > 0), "Undefined partition concordance")
    values = (counts[..., 0] / counts[..., 1]).mean(axis=(0, 1))
    require(abs(values[0] - values[2]) < 1e-12, "Reference concordance differs")
    result = {
        "trajectories": n,
        "changed_orders": changed_orders,
        "changed_sets": changed_sets,
        "mean_overlap": float(np.mean(overlap)),
        "replacements": swaps,
        "strict_minus_original": float(values[1] - values[0]),
        "ledger_c60": float(values[2]),
    }
    for j, name in enumerate(["original", "strict"]):
        c = totals[j]
        require(
            c.attempts
            == c.committees * SPEC["committee"]
            == c.usable + c.rejected_other + c.rejected_for_threshold,
            "Draw accounting mismatch",
        )
        result[name] = {"c60": float(values[j]), **asdict(c)}
    return result


def summary(result):
    n = result["trajectories"]
    lines = []
    for key, label in [
        ("original", "Three event rows"),
        ("strict", "Three distinct event patients"),
    ]:
        a = result[key]
        lines.append(
            f"| {label} | {a['c60']:.6f} | {a['attempts']:,} | {a['under_three_rows']:,} | "
            f"{a['under_three_people_only']:,} | {a['rejected_for_threshold']:,} | "
            f"{a['rejected_other']:,} | {a['fallback_reviews']:,} | {a['final_fit_failures']} |"
        )
    return f"""# Does counting distinct patients inside the committee matter?

The difference in held-out concordance at 60% review was **{result["strict_minus_original"]:+.6f}** for the stricter rule minus the original. The reviewed set changed in **{result["changed_sets"]} of {n}** trajectories. Review order changed in {result["changed_orders"]}. The mean share of reviewed people in common was {result["mean_overlap"]:.2%}, including the shared initial reviews.

| Inner bootstrap rule | C at 60% | Draws | <3 event rows | ≥3 rows from <3 event patients | Threshold rejections | Other failed draws | Reviews using coverage fallback | Failed final fits |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
{chr(10).join(lines)}

Each of 10 three-fold partitions used five initial permutations. The original replay reproduced the saved order through 60%, fallback counts, held-out scores and concordance. Both arms start with nine random reviews and pay for 25 or 26 records. We pooled correct and comparable held-out pairs across folds before averaging over starts and partitions. The 150 trajectories reuse the same 62 participants.

The committee estimates how much fitted models disagree about observable event ordering. Both rules require six reviewed people with events and three distinct event times before attempting a committee. Each committee draws 20 bootstrap samples with replacement. A person drawn repeatedly contributes multiple rows. The stricter rule counts them once for eligibility while retaining repeated rows in the fitted likelihood. Rejected draws are never replaced. Fewer than 16 usable draws or insufficient common time support triggers coverage sampling, as does insufficient support before drawing. Fallback totals count reviews after the shared prefix through 60%. Different choices may change subsequent committee inputs.

This exploratory check isolates an implementation detail of the order policy on the original two pathway scores. It gives no independent validation or uncertainty interval, and cannot establish equivalence or label savings. See the [budget comparison](BUDGET.md) and [protocol](../docs/budget_protocol.md).
"""


def main():
    target = ROOT / "runs/budget"
    protocol = ROOT / "docs/budget_protocol.md"
    path = target / "original.jsonl"
    if not path.exists():
        path = ROOT / "runs/adaptive.jsonl"
    require(path.exists() and protocol.exists(), "Need budget protocol and original order ledger")
    with threadpool_limits(limits=1):
        result = analyse(load(), read_reference(path))
    hashes = fingerprint()
    for source in (protocol, Path(__file__).resolve(), path):
        hashes[str(source.relative_to(ROOT))] = hashlib.sha256(source.read_bytes()).hexdigest()
    result["hashes"] = hashes
    target.mkdir(exist_ok=True, parents=True, mode=0o700)
    (target / "committee.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    (ROOT / "reports").mkdir(exist_ok=True)
    (ROOT / "reports/BUDGET_COMMITTEE.md").write_text(summary(result))
    print("Committee sensitivity, strict minus original:", result["strict_minus_original"])


if __name__ == "__main__":
    main()
