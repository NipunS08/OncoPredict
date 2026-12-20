"""Recount review histories, verify ridge fits and score matched Step 11 experiments."""

import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import t as student

from .acquisition import kernel
from .active import (
    BUDGETS,
    KEYS,
    MATCH,
    OUT,
    PLAN,
    POLICIES,
    PREFIX,
    N,
    checkpoint,
    csv_bytes,
    evaluate,
    features,
    fit_rep,
    inputs,
    load_weights,
    require,
    seed_for,
    settings,
    sha,
    supported,
    training_order,
)
from .synthetic import generate


def paired(values):
    x = np.asarray(values, float)
    require(x.ndim == 1 and len(x) > 1 and np.isfinite(x).all(), "Invalid contrast")
    mean = float(x.mean())
    sd = float(x.std(ddof=1))
    se = sd / len(x) ** 0.5
    radius = float(student.ppf(0.975, len(x) - 1)) * se
    return {
        "mean": mean,
        "sd": sd,
        "se": se,
        "interval": [mean - radius, mean + radius],
        "n": len(x),
        "wins": int((x > 0).sum()),
        "ties": int((x == 0).sum()),
        "losses": int((x < -PLAN["large_loss"]).sum()),
    }


def verdict(result, threshold):
    lo, hi = result["interval"]
    if lo > threshold:
        return "met"
    return "below target" if hi < threshold else "unresolved"


def load_rows():
    keys = {
        "seed",
        "rep",
        "events25",
        "events38",
        "fail25",
        "fail38",
        "fallback25",
        "fallback38",
        "full_events",
        "full_failed",
    }
    names = {"world", "representation", "policy"}
    with (OUT / "results.csv").open(newline="") as f:
        rows = [
            {k: (v if k in names else int(v) if k in keys else float(v)) for k, v in row.items()}
            for row in csv.DictReader(f)
        ]
    expected = [(i, key, p) for i in range(1, N + 1) for key in settings(i) for p in POLICIES]
    require(
        [(a["rep"], a["representation"] + "/" + a["world"], a["policy"]) for a in rows] == expected,
        "Changed study order or missing replication",
    )
    require(
        all(
            seed_for(a["rep"]) == a["seed"] and all(0 <= a[k] <= 1 for k in ("c25", "c38", "full"))
            for a in rows
        ),
        "Invalid test score or seed",
    )
    return rows


def group_arrays(rows):
    """Preserve pairing. One measurement per method and budget in each independent draw."""
    by = {p: [r for r in rows if r["policy"] == p] for p in POLICIES}
    reference = by["random"]
    require(
        len(reference) > 1 and [r["rep"] for r in reference] == list(range(1, len(reference) + 1)),
        "Missing reference draw",
    )
    keys = ("rep", "seed", "representation", "world", "full", "full_failed", "full_events")
    for p in POLICIES:
        require(
            len(by[p]) == len(reference)
            and all(all(a[k] == b[k] for k in keys) for a, b in zip(reference, by[p], strict=True)),
            "Unpaired records",
        )
    return {p: {k: np.array([v[k] for v in by[p]]) for k in by[p][0]} for p in POLICIES}


def summarize(group):
    methods = {}
    result = {
        "methods": methods,
        "full": float(group["random"]["full"].mean()),
        "full_failed": int(group["random"]["full_failed"].sum()),
    }
    for p, data in group.items():
        methods[p] = {}
        for n in BUDGETS:
            score = data[f"c{n}"]
            overlap = data[f"overlap{n}"]
            methods[p][str(n)] = {
                "mean": float(score.mean()),
                "vs_random": paired(score - group["random"][f"c{n}"]),
                "vs_full": paired(score - data["full"]),
                "proposed_minus": paired(group["proposed"][f"c{n}"] - score),
                "events": float(data[f"events{n}"].mean()),
                "failed": int(data[f"fail{n}"].sum()),
                "coverage": float(data[f"coverage{n}"].mean()),
                "overlap": float(overlap.mean()),
                "equal_sets": int((overlap == 1).sum()),
                "fallback": int(data[f"fallback{n}"].sum()),
            }
    for k in ("vs_random", "vs_full"):
        result[k] = methods["proposed"]["38"][k]
    return result


def interaction(a, b):
    """Compare matched selection effects, never subtract unmatched group means."""
    out = {}
    for n in BUDGETS:

        def gain(group, budget):
            return group["proposed"][f"c{budget}"][:MATCH] - group["random"][f"c{budget}"][:MATCH]

        aa, bb = gain(a, n), gain(b, n)
        require(len(aa) == len(bb) == MATCH, "Unmatched comparison size")
        out[str(n)] = {"pca": paired(aa), "masked": paired(bb), "masked_minus_pca": paired(bb - aa)}
    return out


def check_head(z, t, d, ids, coef, failed):
    """Direct at-risk softmax gradient at the saved coefficients, on paid rows alone."""
    x = z[ids]
    y = t[ids]
    e = d[ids]
    require(failed == int(not supported(y, e)), "Incorrect fit support")
    if failed:
        require((coef == 0).all(), "Incorrect constant score")
        return
    score = x @ coef
    numerators = (y[None, :] >= y[e, None]) * np.exp(score - score.max())
    p = numerators / numerators.sum(axis=1)[:, None]
    gradient = (p @ x - x[e]).mean(axis=0) + coef
    require(np.abs(gradient).max() < 1.01e-5, "Saved Cox fit disagrees with paid records")


def verify_group(z, t, d, order, history, coef):
    n = len(z)
    sim = kernel(z)
    group = history["policies"]
    require(
        set(group) == set(POLICIES) and history["full_events"] == d.sum(), "Invalid full review"
    )
    check_head(z, t, d, np.arange(n), coef[-1], history["full_failed"])
    for j, p in enumerate(POLICIES):
        rec = group[p]
        ids = np.array(rec["order"])
        require(
            ids.shape == (38,)
            and np.issubdtype(ids.dtype, np.integer)
            and len(set(ids)) == 38
            and np.all((ids >= 0) & (ids < n))
            and np.array_equal(ids[:PREFIX], order[:PREFIX])
            and (p != "random" or np.array_equal(ids, order[:38]))
            and len(rec["fallback"]) == 38 - PREFIX
            and all(type(v) is bool for v in rec["fallback"]),
            "Invalid review history",
        )
        for k, b in enumerate(BUDGETS):
            paid = ids[:b]
            coverage = sim[:, paid].max(axis=1).mean()
            require(
                int(d[paid].sum()) == rec[f"events{b}"]
                and abs(coverage - rec[f"coverage{b}"]) < 1e-12,
                "Coverage or event mismatch",
            )
            check_head(z, t, d, paid, coef[2 * j + k], rec[f"fail{b}"])


def replay(rep, log):
    params = load_weights(rep)
    seed = seed_for(rep)
    if rep in (1, MATCH, MATCH + 1, N):
        fitted, details = fit_rep(rep)
        require(
            details == {k: v for k, v in log.items() if k != "sha256"}
            and fitted.keys() == params.keys()
            and all(np.array_equal(v, params[k]) for k, v in fitted.items()),
            "Step 11 replay mismatch",
        )
    x, labels = generate("target_train", seed)
    order = training_order(seed)
    observed = {}
    for key in settings(rep):
        kind, world = key.split("/")
        z = features(params, x.round(7), kind)
        history = log["settings"][key]
        verify_group(z, *labels[world], order, history, params[key.replace("/", "_")])
        for p in ("coverage", "diversity", "static", "random"):
            ids = history["policies"][p]["order"]
            require(observed.setdefault((kind, p), ids) == ids, "Geometry changed with follow-up")
    return evaluate(rep, params, log)


def analyze(verify=False):
    path = OUT / "manifest.json"
    manifest = json.loads(path.read_text())
    logs = manifest["logs"]
    require(
        manifest["inputs"] == inputs()
        and len(logs) == N
        and sha(OUT / "results.csv") == manifest["results"],
        "Study manifest mismatch",
    )
    rows = load_rows()
    rescored = []
    for i, log in enumerate(logs, 1):
        require(
            log["rep"] == i
            and log["seed"] == seed_for(i)
            and set(log["settings"]) == set(settings(i))
            and log["sha256"] == sha(checkpoint(i)),
            "Missing or changed checkpoint",
        )
        if verify:
            rescored.extend(replay(i, log))
    if verify:
        require(csv_bytes(rescored) == csv_bytes(rows), "Held-out scores changed")
    groups = {
        k: group_arrays([r for r in rows if r["representation"] + "/" + r["world"] == k])
        for k in KEYS
    }
    results = {k: summarize(g) for k, g in groups.items()}
    primary = results["pca/nonlinear"]
    decisions = {
        "vs_random": verdict(primary["vs_random"], PLAN["minimum_gain"]),
        "vs_full": verdict(primary["vs_full"], -PLAN["mean_loss_margin"]),
    }
    return {
        "settings": results,
        "decision": decisions,
        "rows": len(rows),
        "matched": {
            w: interaction(groups["pca/" + w], groups["masked/" + w])
            for w in ("linear", "nonlinear", "null")
        },
        "retries": sum(len(log["retries"]) for log in logs),
        "hashes": {
            "manifest": sha(path),
            "analysis": sha(Path(__file__)),
            "report": sha(Path(__file__).with_name("active_report.py")),
        },
    }
