"""Paired inference, complete ledger validation and frozen-model replay for Step 12."""

import csv
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.stats import t as student

from .active_analysis import paired
from .adaptivity import (
    BUDGET,
    FACTORS,
    OUT,
    PLAN,
    POLICIES,
    PREFIX,
    REFITS,
    SCENARIOS,
    SIZE,
    N,
    check_equal,
    checkpoint,
    csv_bytes,
    evaluate,
    fit_rep,
    inputs,
    load_weights,
    require,
    seed_for,
    sha,
)

GROUPS = ("rare_within", "common_within", "cross")
METRICS = ("truth", "observed", *GROUPS)
TOTAL = PLAN["test"] * (PLAN["test"] - 1) // 2


def verdict(low, high, threshold):
    if low > threshold:
        return "above"
    return "below" if high < threshold else "unclear"


def family(delta):
    """One row per independent draw. Retain all dependence across the eight columns."""
    delta = np.asarray(delta, dtype=float)
    require(
        delta.ndim == 2
        and len(delta) >= 2
        and delta.shape[1] == len(SCENARIOS)
        and np.isfinite(delta).all(),
        "Invalid paired differences",
    )
    values = dict(zip(SCENARIOS, delta.T, strict=True))
    for j, factor in enumerate(FACTORS):
        on = np.array([k[j] == "1" for k in SCENARIOS])
        values[factor] = delta[:, on].mean(axis=1) - delta[:, ~on].mean(axis=1)
    require(len(values) == PLAN["contrasts"], "Changed comparison family")
    critical = float(student.ppf(1 - PLAN["family_alpha"] / (2 * len(values)), len(delta) - 1))
    rows = {}
    for name, v in values.items():
        mean = float(v.mean())
        sd = float(v.std(ddof=1))
        se = sd / np.sqrt(len(v))
        low, high = mean - critical * se, mean + critical * se
        threshold = PLAN["minimum_gain"] if name in SCENARIOS else 0.0
        rows[name] = {
            "contrast": name,
            "mean": mean,
            "sd": sd,
            "se": float(se),
            "low": float(low),
            "high": float(high),
            "verdict": verdict(low, high, threshold),
        }
    return rows


def read_scores(path, n=N):
    """Validate ordered cohort keys before reshaping. Preserve the leading zeroes."""
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    expected = [(i, k, p) for i in range(1, n + 1) for k in SCENARIOS for p in POLICIES]
    require(len(rows) == len(expected), "Incomplete ledger")
    for r, (i, key, policy) in zip(rows, expected, strict=True):
        require(
            (int(r["rep"]), int(r["seed"]), r["scenario"], r["policy"])
            == (i, seed_for(i), key, policy),
            "Broken pairing or missing method",
        )
        budget = SIZE if policy == "full" else BUDGET
        require(
            int(r["budget"]) == budget
            and 0 <= int(r["events"]) <= budget
            and int(r["failed"]) in (0, 1)
            and (int(r["events"]) >= 3 or int(r["failed"]))
            and (not int(r["failed"]) or float(r["truth"]) == float(r["observed"]) == 0.5)
            and 0 < int(r["observed_pairs"]) <= TOTAL
            and 0 <= int(r["fallback"]) <= BUDGET - PREFIX
            and (
                r["overlap_static"] == ""
                if policy == "full"
                else 0 <= int(r["overlap_static"]) <= BUDGET - PREFIX
            ),
            "Invalid follow-up or budget",
        )
        has_group = key[2] == "1"
        require(
            0 <= int(r["rare_paid"]) <= min(int(r["rare_pool"]), budget)
            and int(r["rare_pool"]) <= SIZE
            and (
                2 <= int(r["rare_test"]) <= PLAN["test"] - 2
                if has_group
                else int(r["rare_test"]) == int(r["rare_pool"]) == 0
            )
            and all(0 <= float(r[m]) <= 1 for m in ("truth", "observed"))
            and all((0 <= float(r[m]) <= 1 if has_group else r[m] == "") for m in GROUPS),
            "Invalid concordance or subgroup",
        )
    arrays = {
        name: np.asarray([float(r[name]) if r[name] else np.nan for r in rows]).reshape(
            n, len(SCENARIOS), len(POLICIES)
        )
        for name in (
            *METRICS,
            "events",
            "failed",
            "rare_pool",
            "rare_paid",
            "rare_test",
            "observed_pairs",
            "fallback",
            "overlap_static",
        )
    }
    for name in ("rare_pool", "rare_test", "observed_pairs"):
        a = arrays[name]
        require(np.all(a == a[:, :, :1]), "Different cohort across policies")
    require(
        np.all(arrays["rare_pool"][:, :, -1] == arrays["rare_paid"][:, :, -1])
        and np.all(arrays["events"] <= arrays["events"][:, :, -1:])
        and np.all(arrays["overlap_static"][:, :, 1] == BUDGET - PREFIX),
        "Inconsistent reference",
    )
    return arrays


def summarize(arrays):
    by_policy = {p: i for i, p in enumerate(POLICIES)}
    a, b = by_policy["proposed"], by_policy["static"]
    result = {"family": family(arrays["truth"][:, :, a] - arrays["truth"][:, :, b])}
    conditions = {}
    for j, key in enumerate(SCENARIOS):
        data = {name: v[:, j, :] for name, v in arrays.items()}
        grouped = key[-1] == "1"
        scores = METRICS if grouped else METRICS[:2]
        truth = data["truth"]
        means = {}
        for p, i in by_policy.items():
            means[p] = {
                **{m: float(data[m][:, i].mean()) for m in (*scores, "events", "rare_paid")},
                "failed": int(data["failed"][:, i].sum()),
                "fallback": int(data["fallback"][:, i].sum()),
                "rare_missed": int(
                    ((data["rare_pool"][:, i] > 0) & (data["rare_paid"][:, i] == 0)).sum()
                ),
            }
        case = {
            "means": means,
            "difference": {m: paired(data[m][:, a] - data[m][:, b]) for m in scores},
            "vs_random": paired(truth[:, a] - truth[:, by_policy["random"]]),
            "static_vs_random": paired(truth[:, b] - truth[:, by_policy["random"]]),
            "vs_full": paired(truth[:, a] - truth[:, by_policy["full"]]),
            "overlap": float(data["overlap_static"][:, a].mean()),
            "fraction_observed": float(data["observed_pairs"][:, a].mean() / TOTAL),
        }
        if grouped:
            r = data["rare_test"][:, a]
            case.update(
                rare_absent=int((data["rare_pool"][:, a] == 0).sum()),
                rare_pool=float(data["rare_pool"][:, a].mean()),
                rare_test=float(r.mean()),
                rare_pairs=float((r * (r - 1) / 2).mean()),
                common_pairs=float(((PLAN["test"] - r) * (PLAN["test"] - r - 1) / 2).mean()),
                cross_pairs=float((r * (PLAN["test"] - r)).mean()),
            )
        conditions[key] = case
    result["conditions"] = conditions
    return result


def replay(log):
    rep = log["rep"]
    params = load_weights(rep)
    if rep in REFITS:
        fitted, retries = fit_rep(rep)
        check_equal(fitted, params)
        require(retries == log["retries"], "Changed optimizer retries")
    return evaluate(rep, params, verify=True)


def analyze(verify=False, workers=5):
    require(1 <= workers <= 10, "Choose 1 to 10 workers")
    manifest = OUT / "manifest.json"
    ledger = OUT / "results.csv"
    record = json.loads(manifest.read_text())
    logs = record["logs"]
    require(
        record["inputs"] == inputs() and sha(ledger) == record["results"] and len(logs) == N,
        "Experiment input or ledger mismatch",
    )
    for i, log in enumerate(logs, 1):
        require(
            log["rep"] == i and log["seed"] == seed_for(i) and log["sha256"] == sha(checkpoint(i)),
            "Changed or missing checkpoint",
        )
    arrays = read_scores(ledger)
    if verify:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            rows = [r for block in pool.map(replay, logs) for r in block]
        require(csv_bytes(rows) == ledger.read_bytes(), "Reconstructed scores differ")
    data = summarize(arrays)
    data.update(
        retries=sum(len(log["retries"]) for log in logs),
        hashes={"manifest": sha(manifest), "analysis": sha(Path(__file__))},
        rows=int(arrays["truth"].size),
    )
    return data
