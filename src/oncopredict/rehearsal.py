"""Rehearse an independent evaluation on generated data. No cohort input interface."""

import argparse
import hashlib
import json
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path

import numpy as np

from .cohort import ROOT, require
from .frozen_review import NAMES, STARTS, checksum, freeze, predict
from .paired_validation import evaluate
from .readiness import check
from .simulation import SCENARIOS, calibrate, sample, strict_c

PLAN = json.loads((ROOT / "configs/rehearsal.json").read_text())
OUT = ROOT / "runs/rehearsal"
CAL = PLAN["calibration"]
SEED = PLAN["seed"]
KEYS = tuple(NAMES.index(p) for p in PLAN["primary"])


def fingerprint():
    require(
        PLAN["synthetic_only"] is True and PLAN["primary"] == ["coverage_60", "full"],
        "Only the synthetic validation design is supported",
    )
    paths = [
        ROOT / f
        for f in (
            "docs/rehearsal_protocol.md",
            "configs/rehearsal.json",
            "configs/protocol.json",
            "configs/cohort_roles.tsv",
            "configs/compatibility.json",
            "uv.lock",
        )
    ]
    paths.extend(
        Path(__file__).with_name(f + ".py")
        for f in (
            "rehearsal",
            "paired_validation",
            "frozen_review",
            "readiness",
            "benchmark",
            "cohort",
            "survival",
            "acquisition",
            "simulation",
        )
    )
    return {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}


def save(name, payload):
    OUT.mkdir(mode=0o700, parents=True, exist_ok=True)
    target = OUT / name
    tmp = target.with_suffix(".tmp")
    tmp.write_text(json.dumps(payload, allow_nan=False, sort_keys=True, indent=2) + "\n")
    tmp.replace(target)


@lru_cache
def setting(name):
    (scenario,) = [s for s in SCENARIOS if s.name == name]
    return scenario, calibrate(scenario)


def population(name, n, *stream):
    scenario, rate = setting(name)
    return sample(np.random.default_rng([SEED, *stream]), n, scenario, rate)


def lock():
    status = check()
    require(
        status["status"] == "blocked" and status["eligible"] == 0, "Unexpected eligibility change"
    )
    before = fingerprint()
    frozen = {}
    for j, name in enumerate(PLAN["sources"]):
        features, t, d = population(name, PLAN["source_n"], 0, j)
        frozen[name] = freeze(features, t, d, SEED + j)
    require(before == fingerprint(), "Configuration changed while fitting")
    return {"hashes": before, "readiness": status, "version": PLAN["version"], "models": frozen}


def restore():
    obj = json.loads((OUT / "frozen.json").read_text())
    require(
        obj["version"] == PLAN["version"]
        and obj["hashes"] == fingerprint()
        and obj["readiness"] == check(),
        "Stale rehearsal freeze",
    )
    require(set(obj["models"]) == set(PLAN["sources"]), "Missing source bundle")
    for j, name in enumerate(PLAN["sources"]):
        f = obj["models"][name]
        require(f["sha256"] == checksum(f) and f["seed"] == SEED + j, "Mismatched synthetic source")
    return obj


def contrast(result, i, j):
    diff = result["draws"][:, i] - result["draws"][:, j]
    return {
        "estimate": float(result["c"][i] - result["c"][j]),
        "interval": np.quantile(diff, [0.025, 0.975]).tolist(),
    }


def example(j, models):
    source, target = PLAN["cases"][j]
    x, t, d = population(target, PLAN["target_n"], 1, j)
    scores = predict(models[source], x)
    # Only comparisons account for differences in scale across fits.
    require(
        np.array_equal(scores, predict(models[source], x[::-1])[:, :, ::-1]), "Order dependence"
    )
    result = evaluate(t, d, scores, PLAN["bootstrap_draws"], [SEED, 2, j])
    cross = strict_c(t, d, scores.reshape(-1, len(t))).reshape(len(NAMES), len(STARTS))
    require(np.allclose(result["c"], cross.mean(axis=1), atol=1e-12, rtol=0), "Pair count mismatch")
    full = NAMES.index("full")
    return {
        "train": source,
        "test": target,
        "n": len(t),
        "events": int(d.sum()),
        "pairs": result["pairs"],
        "invalid": result["invalid"],
        "valid": len(result["draws"]),
        "c": dict(zip(NAMES, result["c"])),
        "vs_full": {p: contrast(result, i, full) for i, p in enumerate(NAMES[:-1])},
        "equal_cost": contrast(result, KEYS[0], NAMES.index("random_60")),
    }


def replicate(args):
    """Independent calibration stream for one matched heavy-censoring test set."""
    f, n, rep, reference = args
    x, t, d = population("heavy", n, 3 if reference else 4, n, rep)
    scores = predict(f, x)[list(KEYS)]
    if reference:
        values = strict_c(t, d, scores.reshape(-1, n)).reshape(2, len(STARTS)).mean(axis=1)
        return float(values[0] - values[1])
    row = {"n": n, "rep": rep, "events": int(d.sum())}
    if not np.any(d & (t < t.max())):
        return {**row, "unsupported": True}
    res = evaluate(t, d, scores, CAL["bootstrap_draws"], [SEED, 5, n, rep])
    return {**row, "invalid": res["invalid"], **contrast(res, 0, 1)}


def calibrate_intervals(ref, rows):
    require(len(ref) == CAL["reference_batches"] and np.isfinite(ref).all(), "Bad reference")
    expected = [(n, i) for n in CAL["target_sizes"] for i in range(CAL["repetitions"])]
    require([(r["n"], r["rep"]) for r in rows] == expected, "Missing or duplicate calibration draw")
    mean = float(np.mean(ref))
    se = float(np.std(ref, ddof=1) / np.sqrt(len(ref)))
    results = []
    for n in CAL["target_sizes"]:
        valid = [r for r in rows if r["n"] == n and not r.get("unsupported")]
        require(len(valid) > 1, "Insufficient calibration cohorts")
        est = np.array([r["estimate"] for r in valid])
        lo, hi = np.array([r["interval"] for r in valid]).T
        require(
            np.all((lo >= -1) & (hi <= 1) & (hi >= lo) & (np.abs(est) <= 1))
            and all(
                0 <= r["invalid"] < CAL["bootstrap_draws"] and 0 < r["events"] <= n for r in valid
            ),
            "Invalid calibration row",
        )
        cover = [
            float(np.mean((lo <= v) & (v <= hi)))
            for v in (mean - 1.96 * se, mean, mean + 1.96 * se)
        ]
        results.append(
            {
                "n": n,
                "supported": len(valid),
                "mean_events": float(np.mean([r["events"] for r in valid])),
                "mean": float(np.mean(est)),
                "sd": float(np.std(est, ddof=1)),
                "invalid_draws": sum(r["invalid"] for r in valid),
                "median_width": float(np.median(hi - lo)),
                "coverage": cover[1],
                "coverage_mcse": float(np.sqrt(cover[1] * (1 - cover[1]) / len(est))),
                "coverage_sensitivity": [cover[0], cover[2]],
            }
        )
    return {"reference": mean, "reference_mcse": se, "results": results}


def run(workers):
    require(workers > 0, "Need positive worker count")
    before = restore()
    models = before["models"]
    cases = [example(i, models) for i in range(len(PLAN["cases"]))]
    f = models["heavy"]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        ref = list(
            pool.map(
                replicate,
                ((f, CAL["reference_n"], i, True) for i in range(CAL["reference_batches"])),
                chunksize=4,
            )
        )
        rows = list(
            pool.map(
                replicate,
                ((f, n, i, False) for n in CAL["target_sizes"] for i in range(CAL["repetitions"])),
                chunksize=4,
            )
        )
    require(before == restore(), "Frozen bundle changed during evaluation")
    result = {
        "hashes": before["hashes"],
        "sources": {k: f["sha256"] for k, f in models.items()},
        "cases": cases,
        "calibration": calibrate_intervals(ref, rows),
        "reference_draws": ref,
        "calibration_draws": rows,
        "real_participants_scored": 0,
    }
    save("evaluation.json", result)
    print(len(cases), "synthetic comparisons and", len(rows), "independent calibration cohorts")


def verify():
    frozen = restore()
    require(frozen == lock(), "Source fits do not reproduce")
    obj = json.loads((OUT / "evaluation.json").read_text())
    require(
        obj["hashes"] == fingerprint()
        and obj["sources"] == {k: f["sha256"] for k, f in frozen["models"].items()}
        and obj["real_participants_scored"] == 0,
        "Incompatible simulation result",
    )
    expected = [example(i, frozen["models"]) for i in range(len(PLAN["cases"]))]
    require(obj["cases"] == expected, "Test replays differ")
    ref = obj["reference_draws"]
    rows = obj["calibration_draws"]
    require(obj["calibration"] == calibrate_intervals(ref, rows), "Calibration summary changed")
    f = frozen["models"]["heavy"]
    for i in (0, len(ref) - 1):
        require(ref[i] == replicate((f, CAL["reference_n"], i, True)), "Reference mismatch")
    for n in CAL["target_sizes"]:
        for i in (0, CAL["repetitions"] - 1):
            row = next(v for v in rows if v["n"] == n and v["rep"] == i)
            require(row == replicate((f, n, i, False)), "Calibration refit mismatch")
    print("Verified model freezes, four examples, calibration arithmetic and eight spot checks.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("freeze", "evaluate", "verify"))
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.stage == "freeze":
        save("frozen.json", lock())
        print("Froze two synthetic training bundles before target generation.")
    elif args.stage == "evaluate":
        run(args.workers)
    else:
        verify()
