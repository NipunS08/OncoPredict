"""Exact four-component decomposition, auxiliary forecast checks and independent rescore."""

import csv
import json
from concurrent.futures import ProcessPoolExecutor
from math import comb
from pathlib import Path

import numpy as np
from scipy.stats import t as student

from .ablation import (
    CASES,
    CHECKS,
    OUT,
    PLAN,
    POLICIES,
    A,
    N,
    S,
    check_equal,
    checkpoint,
    evaluate,
    fit_rep,
    inputs,
    load_weights,
    observations,
    seed_for,
)
from .ablation_policy import ADAPTIVE, FACTORS, STATIC
from .acquisition import Vault
from .active import csv_bytes, features
from .active_analysis import paired
from .active_policy import select as previous
from .pretraining import require, sha, training_order

SCORE_FIELDS = (
    "truth",
    "observed",
    "events",
    "failed",
    "fallback",
    "overlap_static",
    "overlap_adaptive",
)
DIAGNOSTICS = (
    "paid_events",
    "test_events",
    "forecast_mean",
    "pooled_mean",
    "event_brier",
    "pooled_brier",
    "pair_brier",
    "static_brier",
)
REFITS = (1, 400, 401, 800)


def attribution(scores):
    """Average over subsets preceding each switch, weighted by subset size."""
    v = np.asarray(scores, float)
    require(
        v.ndim == 2 and v.shape[1] == 16 and np.isfinite(v).all() and np.all((v >= 0) & (v <= 1)),
        "Expected complete paired concordances in binary order",
    )
    result = {"total": v[:, A] - v[:, S]}
    for j, factor in enumerate(FACTORS):
        flag = 1 << (3 - j)
        result[factor] = sum(
            (v[:, k | flag] - v[:, k]) / (4 * comb(3, k.bit_count()))
            for k in range(16)
            if not k & flag
        )
    residual = sum(result[factor] for factor in FACTORS) - result["total"]
    require(np.all(np.abs(residual) < 1e-13), "Decomposition mismatch")
    return result


def family(values):
    """Preserve common draws and protect all three conditions and five quantities jointly."""
    require(
        values.ndim == 3 and values.shape[1:] == (3, 16) and len(values) > 1,
        "Incomplete primary comparison family",
    )
    m = len(values)
    critical = float(student.ppf(1 - PLAN["family_alpha"] / (2 * PLAN["contrasts"]), m - 1))
    rows = []
    for i, case in enumerate(CASES):
        for name, x in attribution(values[:, i]).items():
            mean = float(x.mean())
            sd = float(x.std(ddof=1))
            se = sd / m**0.5
            low, high = mean - critical * se, mean + critical * se
            rows.append(
                {
                    "condition": case,
                    "contrast": name,
                    "mean": mean,
                    "sd": sd,
                    "se": se,
                    "low": low,
                    "high": high,
                    "verdict": "positive" if low > 0 else "negative" if high < 0 else "unclear",
                }
            )
    require(len(rows) == PLAN["contrasts"], "Missing contrasts")
    return rows


def load_table(path, *, diagnostic=False, n=N):
    """Check each key before assigning scores to the matched index."""
    items = CHECKS if diagnostic else POLICIES
    fields = DIAGNOSTICS if diagnostic else SCORE_FIELDS
    shape = (n, len(CASES), len(items))
    table = {field: np.empty(shape) for field in fields}
    with path.open(newline="") as stream:
        parser = csv.DictReader(stream)
        expected = (
            (rep, j, k) for rep in range(n) for j in range(len(CASES)) for k in range(len(items))
        )
        for index in expected:
            i, j, k = index
            r = next(parser, None)
            require(
                r
                and int(r["rep"]) == i + 1
                and int(r["seed"]) == seed_for(i + 1)
                and r["condition"] == CASES[j]
                and (int(r["reviews"]) if diagnostic else r["policy"]) == items[k],
                "Changed pairing or missing row",
            )
            if diagnostic:
                count, total = int(r["paid_events"]), int(r["test_events"])
                p, ntest = float(r["pooled_mean"]), PLAN["test"]
                expected_error = (total * (1 - p) ** 2 + (ntest - total) * p**2) / ntest
                require(
                    0 <= count <= CHECKS[k]
                    and 0 <= total <= ntest
                    and p == (count + 0.5) / (CHECKS[k] + 1)
                    and abs(float(r["pooled_brier"]) - expected_error) < 1e-13
                    and all(0 <= float(r[v]) <= 1 for v in DIAGNOSTICS[2:]),
                    "Invalid auxiliary diagnostics",
                )
            else:
                limit = PLAN["pool"] if items[k] == "full" else PLAN["reviews"]
                require(
                    int(r["budget"]) == limit
                    and 0 <= int(r["events"]) <= limit
                    and int(r["failed"]) == int(int(r["events"]) < 3)
                    and 0 <= int(r["fallback"]) <= 25
                    and all(0 <= float(r[f]) <= 1 for f in ("truth", "observed"))
                    and (not int(r["failed"]) or float(r["truth"]) == float(r["observed"]) == 0.5)
                    and all(
                        (r[f] == "" if items[k] == "full" else 1 <= int(r[f]) <= 25)
                        for f in SCORE_FIELDS[-2:]
                    ),
                    "Invalid budget or ranking",
                )
            for field in fields:
                table[field][index] = float(r[field]) if r[field] else np.nan
        require(next(parser, None) is None, "Surplus rows")
    if diagnostic:
        require(
            np.all(np.diff(table["test_events"], axis=2) == 0)
            and np.all(np.diff(table["paid_events"], axis=2) >= 0),
            "Inconsistent auxiliary records",
        )
    else:
        require(
            np.all(table["events"] <= table["events"][:, :, -1:])
            and np.all(table["overlap_static"][:, :, S] == 25)
            and np.all(table["overlap_adaptive"][:, :, A] == 25)
            and np.array_equal(
                table["overlap_static"][:, :, A], table["overlap_adaptive"][:, :, S]
            ),
            "Inconsistent purchased sets",
        )
    return table


def summarize(scores, checks):
    contrasts = family(scores["truth"][:, :, :16])
    cases = {}
    for j, key in enumerate(CASES):
        v = scores["truth"][:, j, :]
        methods = {}
        for i, p in enumerate(POLICIES):
            methods[p] = {
                f: (
                    int(values[:, j, i].sum())
                    if f in ("failed", "fallback")
                    else float(values[:, j, i].mean())
                )
                for f, values in scores.items()
                if p != "full" or not f.startswith("overlap")
            }
        changes = {
            name: paired(v[:, A ^ (1 << (3 - k))] - v[:, A]) for k, name in enumerate(FACTORS)
        }
        plain_a, plain_s = (v[:, POLICIES.index(p)] for p in ("plain_adaptive", "plain_static"))
        changes.update(
            pooled=paired(v[:, POLICIES.index("pooled")] - v[:, A]),
            plain_static=paired(plain_s - v[:, S]),
            plain_adaptive=paired(plain_a - v[:, A]),
            plain_gap=paired(plain_a - plain_s),
            gap_change=paired((plain_a - plain_s) - (v[:, A] - v[:, S])),
        )
        # Descriptive comparisons chosen after viewing the planned contrasts.
        post_hoc = {
            "pooled_static": paired(v[:, POLICIES.index("pooled")] - v[:, S]),
            "fixed_static": paired(v[:, POLICIES.index("0111")] - v[:, S]),
            "pooled_fixed": paired(v[:, POLICIES.index("pooled")] - v[:, POLICIES.index("0111")]),
        }
        diagnostics = {}
        for k, n in enumerate(CHECKS):
            block = {field: a[:, j, k] for field, a in checks.items()}
            diagnostics[str(n)] = {
                **{f: float(x.mean()) for f, x in block.items()},
                "event_change": paired(block["event_brier"] - block["pooled_brier"]),
                "pair_change": paired(block["pair_brier"] - block["static_brier"]),
            }
        cases[key] = {
            "methods": methods,
            "changes": changes,
            "diagnostics": diagnostics,
            "post_hoc": post_hoc,
        }
    return {"contrasts": contrasts, "conditions": cases}


def replay(log):
    i = log["rep"]
    params = load_weights(i)
    if i in REFITS:
        fitted, retries = fit_rep(i)
        check_equal(fitted, params)
        require(log["retries"] == retries, "Different optimizer path")
        seed = seed_for(i)
        x, obs = observations("target_train", seed)
        z = features(params, x, "pca")
        for key in CASES:
            for name, old in (
                (STATIC, "static"),
                (ADAPTIVE, "proposed"),
                ("plain_adaptive", "sign_only"),
            ):
                ids, _ = previous(z, Vault(*obs[key]), training_order(seed), 38, old)
                require(
                    np.array_equal(ids, params[key + "_ids"][POLICIES.index(name)]),
                    "Changed Step 11 selector",
                )
    return evaluate(i, params, verify=True)


def analyze(verify=False, workers=5):
    require(1 <= workers <= 10, "Choose 1 to 10 workers")
    manifest = OUT / "manifest.json"
    record = json.loads(manifest.read_text())
    logs = record["logs"]
    require(
        record["inputs"] == inputs()
        and len(logs) == N
        and all(sha(OUT / (name + ".csv")) == record[name] for name in ("results", "diagnostics")),
        "Changed inputs or results",
    )
    for i, log in enumerate(logs, 1):
        require(
            log["rep"] == i and log["seed"] == seed_for(i) and sha(checkpoint(i)) == log["sha256"],
            "Invalid model archive",
        )
    scores = load_table(OUT / "results.csv")
    checks = load_table(OUT / "diagnostics.csv", diagnostic=True)
    prefix_events = checks["paid_events"]
    final = scores["events"][:, :, A]
    require(
        np.all((final - prefix_events[:, :, -1] >= 0) & (final - prefix_events[:, :, -1] <= 1)),
        "Invalid last purchase",
    )
    if verify:
        rows, forecasts = [], []
        with ProcessPoolExecutor(max_workers=workers) as pool:
            for result, metrics in pool.map(replay, logs):
                rows.extend(result)
                forecasts.extend(metrics)
        require(
            csv_bytes(rows) == (OUT / "results.csv").read_bytes()
            and csv_bytes(forecasts) == (OUT / "diagnostics.csv").read_bytes(),
            "Rescored ranking or auxiliary forecast differs",
        )
    report = summarize(scores, checks)
    report.update(
        retries=sum(len(log["retries"]) for log in logs),
        rows=int(scores["truth"].size),
        forecasts=int(checks["event_brier"].size),
        hashes={"manifest": sha(manifest), "analysis": sha(Path(__file__))},
    )
    return report
