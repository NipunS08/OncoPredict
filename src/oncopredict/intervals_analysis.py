"""Deterministic audit of Step 7 output, including Monte Carlo and tie checks."""

import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.stats import binomtest

from .budget_resampling import replay
from .cohort import ROOT, require
from .intervals import (
    BASE,
    CHANGE,
    EVENTS,
    FALLBACK,
    FIELDS,
    FULL,
    FULL_FALLBACK,
    GAIN,
    OUT,
    PARTIAL,
    PLAN,
    SETTINGS,
    N,
    cohort,
    design,
    evaluate,
    inner,
    jobs,
    mechanism,
    name,
    sha,
)

CONTRASTS = {"G": GAIN, "D": CHANGE}


def check_array(values, shape, n, bootstrap=False):
    require(
        values.shape == (*shape, len(FIELDS)) and values.dtype == np.float64, "Wrong dimensions"
    )
    flat = values.reshape(-1, len(FIELDS))
    size = flat[:, N]
    event = flat[:, EVENTS]
    require(
        np.all((size >= 1) & (size <= n) & (size == np.floor(size)))
        and (bootstrap or np.all(size == n))
        and np.all((event >= 0) & (event <= size) & (event == np.floor(event))),
        "Invalid distinct count",
    )
    ok = np.isfinite(flat[:, FULL])
    require(np.isnan(flat[~ok, FULL:]).all(), "Unpaired exclusion")
    a = flat[ok]
    require(
        np.isfinite(a).all()
        and np.all(a[:, EVENTS] >= 3)
        and np.all(a[:, N] - a[:, EVENTS] >= 3)
        and np.all((a[:, FULL : PARTIAL + 1] >= 0) & (a[:, FULL : PARTIAL + 1] <= 1 + 1e-12))
        and np.all(np.abs(a[:, GAIN : CHANGE + 1]) <= 1 + 1e-12)
        and np.allclose(a[:, CHANGE], a[:, PARTIAL] - a[:, FULL], atol=1e-14, rtol=0),
        "Invalid paired contrasts",
    )
    f = a[:, FALLBACK:]
    require(
        (f >= 0).all()
        and (f <= [900, 150]).all()
        and (np.floor(f) == f).all()
        and np.all(a[:, FULL_FALLBACK] % 5 == 0),
        "Invalid fallback count",
    )


def read_all():
    manifest = json.loads((OUT / "manifest.json").read_text())
    meta = manifest["meta"]
    require(
        meta["inputs"] == design()
        and meta["real_records"] == 0
        and meta["fields"] == FIELDS
        and meta["rates"] == [mechanism(i)[1] for i in range(len(SETTINGS))]
        and set(manifest["files"]) == {name(job) for job in jobs()},
        "Missing blocks or stale simulation inputs",
    )
    records = defaultdict(list)
    for job in jobs():
        source, setting, n, start, end = job
        key = name(job)
        path = OUT / key
        require(sha(path) == manifest["files"][key], f"Block digest mismatch {key}")
        with np.load(path, allow_pickle=False) as data:
            expected = {"points", "strict", "draws"} if source == 2 else {"points"}
            require(set(data.files) == expected, "Unexpected block fields")
            for field in data.files:
                a = data[field]
                dims = (end - start,)
                if field == "draws":
                    dims += (PLAN["boot"],)
                check_array(a, dims, n, field == "draws")
                records[source, setting, n, field].append(a)
    return {k: np.concatenate(v) for k, v in records.items()}


def describe(values):
    require(len(values) > 1 and np.isfinite(values).all(), "Insufficient simulation support")
    sd = float(np.std(values, ddof=1))
    return {"mean": float(np.mean(values)), "sd": sd, "se": sd / len(values) ** 0.5}


def growth(points):
    a = points[np.isfinite(points[:, FULL])]
    require(len(a) >= 2, "No training curve")
    losses = a[:, CHANGE] < -0.020
    return {
        "attempted": len(points),
        "supported": len(a),
        "mean_events": float(points[:, EVENTS].mean()),
        "full": describe(a[:, FULL]),
        "partial": describe(a[:, PARTIAL]),
        "G": describe(a[:, GAIN]),
        "D": describe(a[:, CHANGE]),
        "loss": float(losses.mean()),
        "losses": int(losses.sum()),
        "loss_se": describe(losses.astype(float))["se"],
    }


def include(low, high, target):
    lo, hi = np.asarray(low), np.asarray(high)
    require(
        lo.shape == hi.shape and len(lo) and np.all(lo <= hi) and np.isfinite([lo, hi]).all(),
        "Invalid interval endpoints",
    )
    below = int((hi < target).sum())
    above = int((lo > target).sum())
    count = len(lo) - below - above
    p = count / len(lo)
    ci = binomtest(count, len(lo)).proportion_ci(0.95, method="exact")
    return {
        "hits": count,
        "below": below,
        "above": above,
        "rate": p,
        "se": (p * (1 - p) / len(lo)) ** 0.5,
        "ci": list(ci),
    }


def intervals(points, draws, target, target_se, minimum):
    """Use the same supported cohorts and draws for a given contrast and method."""
    supported = np.isfinite(points) & (np.isfinite(draws).sum(axis=1) >= minimum)
    p = points[supported]
    b = draws[supported]
    require(len(p) >= 2, "Too few supported interval experiments")
    lo, hi = np.nanquantile(b, [0.025, 0.975], axis=1, method="linear")
    centred = np.nanmean(b, axis=1) - p
    return {
        "experiments": len(p),
        "excluded": len(points) - len(p),
        "percentile": include(lo, hi, target),
        "basic": include(2 * p - hi, 2 * p - lo, target),
        "sensitivity_hits": [
            include(lo, hi, target + sign * 1.96 * target_se)["hits"] for sign in (-1, 1)
        ],
        "estimate": describe(p),
        "mean_boot_sd": float(np.nanstd(b, axis=1, ddof=1).mean()),
        "shift": describe(centred),
        "width": describe(hi - lo),
        "lower_above_zero": int((lo > 0).sum()),
        "lower_above_minus_02": int((lo > -0.020).sum()),
    }


def original_python(setting, points):
    """Compare directly to the older Python argmax, without a tie tolerance."""
    diffs = []
    for i in range(5):
        x, t, d = cohort(setting, BASE, i, 2)
        r = replay(x, t, d, np.ones(BASE, int), with_order=False)
        if r is None:
            require(np.isnan(points[i, FULL]), "Unsupported Python check")
            continue
        gain = (np.asarray(r["coverage"]) - r["random"]) @ [0.25, 0.5, 0.25]
        change = r["coverage"][1] - r["full"]
        require(abs(points[i, FULL] - r["full"]) < 1e-12, "Python full score drift")
        diffs.append([points[i, GAIN] - gain, points[i, CHANGE] - change])
    require(len(diffs) >= 1, "Python check unsupported")
    return diffs


def sensitivity(diff):
    vals = np.array(diff)
    require(vals.ndim == 2 and vals.shape[1] == 2 and np.isfinite(vals).all(), "Invalid tie audit")
    return {
        "pairs": len(vals),
        "different": int((np.abs(vals).max(axis=1) > 1e-12).sum()),
        "mean_abs": np.abs(vals).mean(axis=0).tolist(),
        "max_abs": np.abs(vals).max(axis=0).tolist(),
    }


def replay_examples(setting, data):
    """Refit reference, outer, bootstrap and larger cohorts through the native engine."""
    checks = 0
    for source, n in [(1, BASE), (2, BASE), *((3, x) for x in PLAN["larger"])]:
        a = data[source, setting, n, "points"]
        for i in (0, len(a) - 1):
            x, t, d = cohort(setting, n, i, source)
            w = np.ones(n, int)
            computed = evaluate(x, t, d, w)
            require(np.array_equal(computed, a[i], equal_nan=True), "Point refit mismatch")
            checks += 1
            if source == 2:
                strict = data[source, setting, n, "strict"][i]
                require(
                    np.array_equal(evaluate(x, t, d, w, True), strict, equal_nan=True),
                    "Tie sensitivity mismatch",
                )
                b = inner(x, t, d, setting, i, 3)
                saved = data[source, setting, n, "draws"][i, :3]
                require(np.array_equal(b, saved, equal_nan=True), "Bootstrap refit mismatch")
                checks += 4
    return checks


def analyze(data, setting, verify=False):
    references = data[1, setting, BASE, "points"]
    points = data[2, setting, BASE, "points"]
    raw = data[2, setting, BASE, "strict"]
    b = data[2, setting, BASE, "draws"]
    require(
        np.array_equal(points[:, :3], raw[:, :3], equal_nan=True)
        and np.array_equal(points[:, FULL_FALLBACK], raw[:, FULL_FALLBACK], equal_nan=True)
        and np.all(b[:, :, EVENTS] <= points[:, None, EVENTS])
        and np.all(b[:, :, N] - b[:, :, EVENTS] <= points[:, None, N] - points[:, None, EVENTS]),
        "Broken pairing or impossible bootstrap composition",
    )
    valid = np.isfinite(points[:, FULL])
    difference = points[valid, GAIN : CHANGE + 1] - raw[valid, GAIN : CHANGE + 1]
    python_diffs = original_python(setting, points)
    target = growth(references)
    output = {
        "training": [target, *(growth(data[3, setting, n, "points"]) for n in PLAN["larger"])],
        "outer": growth(points),
        "boot_attempts": int(b[:, :, N].size),
        "boot_unsupported": int(np.isnan(b[:, :, FULL]).sum()),
        "mean_unique": float(np.mean(b[:, :, N])),
        "mean_events": float(np.mean(b[:, :, EVENTS])),
        "fallback": [
            [
                float(np.nanmean(a[..., FALLBACK]) / 900),
                float(np.nanmean(a[..., FULL_FALLBACK]) / 150),
            ]
            for a in [points, b]
        ],
        "native": sensitivity(difference),
        "python": sensitivity(python_diffs),
        "python_differences": python_diffs,
    }
    for key, col in CONTRASTS.items():
        theta, error = (0.0, 0.0) if setting == 0 else (target[key]["mean"], target[key]["se"])
        values = points[:, col]
        draws = b[:, :, col]
        output[key] = {
            "target": theta,
            "target_se": error,
            "all": intervals(values, draws, theta, error, 950),
            "early": intervals(values, draws[:, : PLAN["early"]], theta, error, 190),
        }
    if verify:
        print(
            SETTINGS[setting],
            "verified",
            replay_examples(setting, data),
            "synthetic refits",
            flush=True,
        )
    return output


def assemble(verify=False):
    data = read_all()
    files = [
        Path(__file__),
        Path(__file__).with_name("intervals_report.py"),
        Path(__file__).with_name("budget_resampling.py"),
        OUT / "manifest.json",
    ]
    return {
        "inputs": {str(p.relative_to(ROOT)): sha(p) for p in files},
        "settings": {label: analyze(data, i, verify) for i, label in enumerate(SETTINGS)},
    }
