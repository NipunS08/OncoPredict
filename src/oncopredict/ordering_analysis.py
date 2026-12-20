"""Step 8. Recount selection and costs, score matched experiments and check approximations."""

import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import ndtr
from scipy.stats import t as student

from .acquisition import entropy, gains, kernel
from .benchmark import sizes
from .cohort import load, require
from .ordering import (
    CHUNK,
    COUNT,
    OUT,
    PLAN,
    POLICIES,
    SETTINGS,
    TEST,
    N,
    blockname,
    digest,
    generate,
    jobs,
    lock,
    mechanism,
    stream,
    trial,
)
from .ordering_policy import TOL, sign_weight
from .ordering_source import LEDGER, PRIMARY, read
from .survival import standardize, strict_pairs

WEIGHTS = np.array([0.25, 0.50, 0.25])
PREFIX, FIRST, MID, STOP = map(int, sizes(N)[2:6])
LENGTH = MID - PREFIX


def paired(values):
    """One value per independent training/test pair, never one per test pair of people."""
    x = np.asarray(values, float)
    require(x.ndim == 1 and len(x) > 1 and np.isfinite(x).all(), "Invalid paired experiment")
    mean = float(x.mean())
    sd = float(x.std(ddof=1))
    se = sd / len(x) ** 0.5
    radius = float(student.ppf(0.975, len(x) - 1)) * se
    return {
        "n": len(x),
        "mean": mean,
        "sd": sd,
        "se": se,
        "interval": [mean - radius, mean + radius],
        "losses": int((x < -PLAN["loss"]).sum()),
    }


def exact_gain(k, r):
    """Conditional entropy integral for the working Gaussian observation."""
    require(0 <= r < 1 and np.isfinite(k), "Invalid Gaussian pair")

    def integrand(z):
        prob = ndtr((k + r**0.5 * z) / (1 - r) ** 0.5)
        return entropy(prob) * np.exp(-0.5 * z * z) / (2 * np.pi) ** 0.5

    expected, err = quad(integrand, -10, 10, epsabs=1e-12, epsrel=1e-12)
    value = float(entropy(ndtr(k)) - expected)
    require(err < 1e-9 and -1e-12 <= value <= 1 + 1e-12, "Quadrature failed")
    return value


def math_check():
    rows = []
    for k in (0.0, 0.5, 1.0, 2.0, 4.0):
        for r in (0.0001, 0.05, 0.25, 0.50, 0.90):
            exact = exact_gain(k, r)
            approx = float(sign_weight(k) * r)
            if r == 0.0001:
                require(abs(exact - approx) < 3e-9, "Small-update approximation changed")
            rows.append({"k": k, "r": r, "exact": exact, "first_order": approx})
    return rows


def audit_row(row, s, rep):
    require(row["setting"] == SETTINGS[s] and row["rep"] == rep, "Missing or misordered replicate")
    _, t, d = generate(s, rep, True)
    _, _, test_d = generate(s, rep, False)
    require(
        row["train_events"] == int(d.sum())
        and row["test_events"] == int(test_d.sum())
        and 1 <= row["test_events"] <= TEST
        and 0 <= row["full"] <= 1
        and set(row["policies"]) == set(POLICIES),
        "Invalid pooled data",
    )
    failed = d.sum() < 3 or t[d].min() >= t.max()
    require(row["full_fail"] == int(failed) and (not failed or row["full"] == 0.5), "Full failure")
    perm = stream(s, rep, 3).permutation(N)
    for p in POLICIES:
        item = row["policies"][p]
        ids = np.asarray(item["order"])
        require(
            ids.shape == (STOP,)
            and np.issubdtype(ids.dtype, np.integer)
            and len(set(ids)) == STOP
            and np.all((ids >= 0) & (ids < N))
            and np.array_equal(ids[:PREFIX], perm[:PREFIX])
            and (p != "random" or np.array_equal(ids, perm[:STOP]))
            and all(len(item[k]) == 3 for k in ("c", "events", "fail"))
            and 0 <= item["changed"] <= LENGTH
            and 0 <= item["fallback"] <= LENGTH
            and (p != "coverage" or item["changed"] == 0),
            "Acquisition mismatch",
        )
        for j, n in enumerate((FIRST, MID, STOP)):
            taken = ids[:n]
            events = d[taken]
            failed = events.sum() < 3 or t[taken][events].min() >= t[taken].max()
            require(
                item["events"][j] == int(events.sum())
                and item["fail"][j] == int(failed)
                and 0 <= item["c"][j] <= 1
                and (not failed or item["c"][j] == 0.5),
                "Checkpoint scores or support changed",
            )
        if p == "proposed":
            require(
                len(item["proxy"]) == LENGTH
                and all(0 <= v <= 1 for v in item["proxy"])
                and item["labels"] == d[ids[:MID]].astype(int).tolist(),
                "Wrong paid labels",
            )


def proxy_check(labels, proxy):
    """Compute scores before the next purchase. Reference excludes the current flag."""
    labels = np.asarray(labels)
    q = np.asarray(proxy)
    require(
        labels.ndim == q.ndim == 2
        and labels.shape == (len(q), MID)
        and q.shape == (len(labels), LENGTH)
        and np.isin(labels, [0, 1]).all()
        and np.all((0 <= q) & (q <= 1)),
        "Invalid forecast alignment",
    )
    prev = labels.cumsum(axis=1)[:, PREFIX - 1 : -1]
    baseline = (prev + 0.5) / (1 + np.arange(PREFIX, MID))
    realized = labels[:, PREFIX:]
    score = ((q - realized) ** 2).mean(axis=1)
    naive = ((baseline - realized) ** 2).mean(axis=1)
    return {
        "brier": float(score.mean()),
        "naive": float(naive.mean()),
        "difference": paired(score - naive),
        "probability": float(q.mean()),
        "frequency": float(realized.mean()),
    }


def tie_check():
    """Explain differences at 60% relative to the earlier raw-argmax benchmark.

    Check the first divergence on each shared path. Later decisions can differ
    even with a unique maximum because earlier ties have changed the history.
    """
    cohort = load()
    historical = {}
    for line in PRIMARY.with_suffix(".jsonl").read_text().splitlines():
        row = json.loads(line)
        if row["policy"] == "coverage":
            key = (row["partition"], row["start"], row["fold"])
            require(key not in historical, "Duplicate historical comparison")
            historical[key] = row
    original = json.loads(PRIMARY.read_text())["policies"]["coverage"]["curve"][4]
    points = {}
    gaps = []
    sets = 0
    for row in json.loads(LEDGER.read_text())["rows"]:
        key = (row["partition"], row["start"], row["fold"])
        old = historical.pop(key)
        train, test = np.asarray(row["train"]), np.asarray(row["test"])
        n = int(sizes(len(train))[4])
        before = np.asarray(old["order"][:n])
        after = train[row["policies"]["coverage"]["order"][:n]]
        require(
            old["test"] == test.tolist() and len(set(before) & set(train)) == n,
            "Mismatched historical groups",
        )
        diff = np.flatnonzero(before != after)
        if len(diff):
            at = diff[0]
            require(at >= sizes(len(train))[2], "Historical start changed")
            x = cohort.features[train, :2]
            k = kernel(standardize(x, x[:0])[0])
            pos = {v: i for i, v in enumerate(train)}
            seen = k[:, [pos[v] for v in before[:at]]].max(axis=1)
            gain = gains(k, np.full(len(k), 1 / len(k)), seen, np.arange(len(k)))
            chosen = gain[[pos[before[at]], pos[after[at]]]]
            gap = float(gain.max() - chosen.min())
            require(gap <= TOL, "Coverage changed outside tie tolerance")
            gaps.append(gap)
        sets += set(before) != set(after)
        i, j, _ = strict_pairs(cohort.time[test], cohort.event[test])
        pred = np.asarray(old["scores"][4])
        delta = pred[i] - pred[j]
        count = points.setdefault(key[:2], [0, 0])
        count[0] += int((delta > 0).sum()) + 0.5 * int((delta == 0).sum())
        count[1] += len(delta)
    recalculated = np.mean([wins / total for wins, total in points.values()])
    require(not historical and abs(original - recalculated) < 1e-12, "Old coverage recount")
    return {
        "original": original,
        "changed_orders": len(gaps),
        "changed_sets": sets,
        "max_first_gap": max(gaps, default=0.0),
    }


def summarize(rows):
    require(len(rows) == COUNT, "Incomplete scenario")
    arm = {p: [r["policies"][p] for r in rows] for p in POLICIES}
    scores = {p: np.asarray([r["c"] for r in arm[p]]) for p in POLICIES}
    full = np.asarray([r["full"] for r in rows])
    target = scores["proposed"]
    sets = {p: [set(r["order"][PREFIX:MID]) for r in arm[p]] for p in POLICIES}
    results = {}
    for p in POLICIES:
        methods = arm[p]
        curves = scores[p]
        intersections = [len(a & b) for a, b in zip(sets[p], sets["coverage"])]
        results[p] = {
            "mean": curves.mean(axis=0).tolist(),
            "area": float((curves @ WEIGHTS).mean()),
            "paired": paired(target[:, 1] - curves[:, 1]),
            "area_paired": paired((target - curves) @ WEIGHTS),
            "vs_full": paired(curves[:, 1] - full),
            "fallback": float(np.mean([r["fallback"] / LENGTH for r in methods])),
            "changed": float(np.mean([r["changed"] / LENGTH for r in methods])),
            "mean_events": float(np.mean([r["events"][1] for r in methods])),
            "failures": np.sum([r["fail"] for r in methods], axis=0).tolist(),
            "overlap": float(np.mean(intersections) / LENGTH),
            "identical": intersections.count(LENGTH),
        }
    return {
        "methods": results,
        "full": float(full.mean()),
        "full_failures": sum(r["full_fail"] for r in rows),
        "train_events": float(np.mean([r["train_events"] for r in rows])),
        "test_events": float(np.mean([r["test_events"] for r in rows])),
        "proxy": proxy_check(
            [r["labels"] for r in arm["proposed"]], [r["proxy"] for r in arm["proposed"]]
        ),
    }


def checks(verify=False):
    path = OUT / "simulation.json"
    data = json.loads(path.read_text())
    require(
        data["inputs"] == lock()
        and data["real_records"] == 0
        and data["rates"] == [mechanism(j)[1] for j in range(len(SETTINGS))]
        and set(data["files"]) == {blockname(j) for j in jobs()},
        "Bad simulation manifest",
    )
    experiment = {}
    for s, setting in enumerate(SETTINGS):
        rows = []
        for start in range(0, COUNT, CHUNK):
            file = OUT / "generated" / blockname((s, start))
            require(data["files"][file.name] == digest(file), "Changed ledger")
            batch = json.loads(file.read_text())
            require(len(batch) == CHUNK, "Missing replicates")
            for i, row in enumerate(batch, start):
                audit_row(row, s, i)
            rows.extend(batch)
        if verify:
            for i in (0, COUNT - 1):
                require(trial(s, i) == rows[i], "Regenerated cohort mismatch")
        experiment[setting] = summarize(rows)
    return {
        "hashes": {
            "simulation": digest(path),
            "source": digest(LEDGER),
            "previous_ledger": digest(PRIMARY.with_suffix(".jsonl")),
            "audit": digest(Path(__file__)),
            "report": digest(Path(__file__).with_name("ordering_report.py")),
        },
        "synthetic": experiment,
        "source": read(verify),
        "ties": tie_check(),
        "math": math_check(),
    }
