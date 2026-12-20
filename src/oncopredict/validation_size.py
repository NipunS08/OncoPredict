"""Test-side precision for paired, fixed synthetic ranking models only."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from .cohort import ROOT, require
from .frozen_review import NAMES, N, freeze, predict
from .readiness import check
from .rehearsal import fingerprint, setting
from .rehearsal_math import crosscheck
from .simulation import clocks, sample, strict_c
from .survival import concordance

MASTER = 708619
POOLS = 48
REPS = 32
SIZES = (60, 120, 240, 480, 960, 1920, 3840)
ARMS = ("matched", "shorter")
FULL_GOAL = 0.050
DELTA_GOALS = (0.010, 0.020, 0.030)
SUCCESS = 0.95
OUT = ROOT / "runs/validation_size"
LEDGER = OUT / "ledger.json"
PAGE = ROOT / "reports/VALIDATION_SIZE.md"
KEYS = [NAMES.index(p) for p in ("coverage_60", "full")]


def inputs():
    status = check()
    require(status["status"] == "blocked" and not status["eligible"], "Scope has changed")
    paths = (
        Path(__file__),
        Path(__file__).with_name("rehearsal_math.py"),
        ROOT / "docs/validation_size_protocol.md",
    )
    return {
        **fingerprint(),
        **{str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
    }


def rates():
    scenario, rate = setting("heavy")
    _, event, censor = clocks(np.random.default_rng([MASTER, 0]), 100_000, scenario)
    high = float(np.quantile(censor / event, 0.85))
    require(high > rate > 0, "Expected more censoring in the shorter scenario")
    return {"matched": rate, "shorter": high}


def training(pool, censor_rates):
    scenario, c = setting("heavy")
    x, time, observed = sample(np.random.default_rng([MASTER, 1, pool]), N, scenario, c)
    bundle = freeze(x, time, observed, MASTER + pool)
    return {
        "pool": pool,
        "training_events": int(observed.sum()),
        "bundle": bundle,
        "reference": {a: crosscheck(bundle, censor_rates[a], []) for a in ARMS},
    }


def estimates(time, observed, scores, audit=False):
    """One full score and one coverage score per start, with shared strict test pairs."""
    if not np.any(observed & (time < time.max())):
        return None
    cs = strict_c(time, observed, scores)
    if audit:
        direct = [concordance(time, observed, score) for score in scores]
        require(np.allclose(direct, cs, atol=1e-12, rtol=0), "Direct pair audit failed")
    return {"full": float(cs[-1]), "partial": float(cs[:-1].mean())}


def test_rows(source, rep, censor_rates, audit=False):
    """Use the same independent underlying clocks at both censor rates, nested within n."""
    pool = source["pool"]
    scenario, _ = setting("heavy")
    x, t, c = clocks(np.random.default_rng([MASTER, 2, pool, rep]), SIZES[-1], scenario)
    partial, full = predict(source["bundle"], x)[KEYS]
    require(np.all(full == full[0]), "Full predictor varies across starts")
    scores = np.vstack([partial, full[0]])
    rows = []
    for arm in ARMS:
        observed = t <= c / censor_rates[arm]
        time = np.minimum(t, c / censor_rates[arm])
        for n in SIZES:
            values = estimates(time[:n], observed[:n], scores[:, :n], audit and n <= 240)
            rows.append(
                {
                    "pool": pool,
                    "rep": rep,
                    "arm": arm,
                    "n": n,
                    "events": int(observed[:n].sum()),
                    "estimates": values,
                }
            )
    return rows


def precision(full, partial, truths, valid):
    """Each row holds many independent test cohorts conditional on a single training pool."""
    full_error = np.abs(full - truths[:, 0, None])
    difference_error = np.abs((partial - full) - truths[:, 1, None])
    require(valid.any(), "No scorable test cohorts")
    successes = {}
    for threshold in DELTA_GOALS:
        good = valid & (full_error <= FULL_GOAL) & (difference_error <= threshold)
        fractions = good.mean(axis=1)
        successes[f"{threshold:.3f}"] = {
            "fraction": float(fractions.mean()),
            "pool_fractions": fractions.tolist(),
            "pool_spread": np.quantile(fractions, [0.05, 0.95]).tolist(),
            "mcse": float(fractions.std(ddof=1) / np.sqrt(len(fractions))),
        }
    return {
        "unscorable": int((~valid).sum()),
        "p95_full_error": float(np.quantile(full_error[valid], 0.95)),
        "p95_difference_error": float(np.quantile(difference_error[valid], 0.95)),
        "success": successes,
    }


def first_sustained(proportions):
    """The largest grid size must pass. Ban extrapolation and isolated crossings."""
    require(len(proportions) == len(SIZES), "Incomplete size grid")
    for i, n in enumerate(SIZES):
        if min(proportions[i:]) >= SUCCESS - 1e-12:
            return n
    return None


def threshold_checks(grid):
    result = {}
    for margin in DELTA_GOALS:
        key = f"{margin:.3f}"
        rates_by_pool = np.array([r["success"][key]["pool_fractions"] for r in grid])
        deleted = [
            first_sustained(np.delete(rates_by_pool, p, axis=1).mean(axis=1)) for p in range(POOLS)
        ]
        result[key] = {
            "n": first_sustained(rates_by_pool.mean(axis=1)),
            "leave_one_out": {
                str(size) if size else "none": deleted.count(size)
                for size in (*SIZES, None)
                if size in deleted
            },
        }
    return result


def summarize(sources, rows):
    require(
        [s["pool"] for s in sources] == list(range(POOLS))
        and len({s["bundle"]["sha256"] for s in sources}) == POOLS,
        "Missing or duplicate source bundle",
    )
    shape = (POOLS, REPS, len(ARMS), len(SIZES))
    require(len(rows) == np.prod(shape), "Incomplete evaluation")
    scores = np.full((*shape, 2), np.nan)
    events = np.empty(shape, dtype=int)
    for row, idx in zip(rows, np.ndindex(shape)):
        p, r, a, j = idx
        require(
            (row["pool"], row["rep"], row["arm"], row["n"]) == (p, r, ARMS[a], SIZES[j]),
            "Unexpected cohort order or duplicates",
        )
        count = row["events"]
        require(type(count) is int and 0 <= count <= SIZES[j], "Invalid event count")
        events[idx] = count
        vals = row["estimates"]
        if vals is None:
            require(count <= 1, "Unscorable continuous times despite multiple events")
            continue
        require(
            count > 0 and 0 <= vals["partial"] <= 1 and 0 <= vals["full"] <= 1,
            "Invalid concordance",
        )
        scores[idx] = vals["full"], vals["partial"]
    require(
        (events[:, :, 1] <= events[:, :, 0]).all()
        and (np.diff(events, axis=-1) >= 0).all()
        and (np.diff(events, axis=-1) <= np.diff(SIZES)).all(),
        "Inconsistent paired censoring or cohort prefixes",
    )
    result = {}
    for a, arm in enumerate(ARMS):
        truth = np.array(
            [[s["reference"][arm]["full"], s["reference"][arm]["delta"]] for s in sources]
        )
        grid = []
        for j, n in enumerate(SIZES):
            full, partial = np.moveaxis(scores[:, :, a, j], -1, 0)
            counts = events[:, :, a, j]
            grid.append(
                {
                    "n": n,
                    "mean_events": float(counts.mean()),
                    "event_range": np.quantile(counts, [0.05, 0.95], method="nearest").tolist(),
                    **precision(full, partial, truth, np.isfinite(full)),
                }
            )
        result[arm] = {
            "grid": grid,
            "thresholds": threshold_checks(grid),
            "weak_full": int(np.sum(truth[:, 0] <= 0.55)),
            "large_loss": int(np.sum(truth[:, 1] < -0.020)),
            "truth_percentiles": np.quantile(truth, [0.05, 0.5, 0.95], axis=0).T.tolist(),
        }
    result["failures"] = {
        name: sum(s["bundle"]["logs"][name]["failures"] for s in sources)
        for name in ("coverage_60", "full")
    }
    return result


def run():
    hashes = inputs()
    c = rates()
    sources = [training(pool, c) for pool in range(POOLS)]
    print(
        "Froze all", POOLS, "synthetic training pools before generating test cohorts.", flush=True
    )
    rows = []
    for s in sources:
        for r in range(REPS):
            rows.extend(test_rows(s, r, c))
        if (s["pool"] + 1) % 8 == 0:
            print(s["pool"] + 1, "of", POOLS, "training pools evaluated.", flush=True)
    require(inputs() == hashes, "Source files changed mid-run")
    return {
        "inputs": hashes,
        "censor_rates": c,
        "sources": sources,
        "rows": rows,
        "summary": summarize(sources, rows),
        "real_records": 0,
    }


def verify(data):
    c = rates()
    require(
        data["inputs"] == inputs() and data["censor_rates"] == c and data["real_records"] == 0,
        "Stale synthetic study",
    )
    sources = [training(p, c) for p in range(POOLS)]
    require(sources == data["sources"], "Frozen model or reference discrepancy")
    rows = data["rows"]
    require(data["summary"] == summarize(sources, rows), "Simulation arithmetic changed")
    width = len(ARMS) * len(SIZES)
    for p in (0, POOLS // 2, POOLS - 1):
        for r in (0, REPS - 1):
            start = (p * REPS + r) * width
            require(
                rows[start : start + width] == test_rows(sources[p], r, c, audit=True),
                "Replay differs",
            )


def main():
    from .validation_size_report import report

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if args.verify:
        data = json.loads(LEDGER.read_text())
        verify(data)
        require(PAGE.read_text() == report(data), "Review the sizing report")
        print(
            f"Checked {len(data['rows']):,} synthetic evaluations, all source fits and spot replays."
        )
        return
    data = run()
    OUT.mkdir(mode=0o700, parents=True, exist_ok=True)
    tmp = LEDGER.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, sort_keys=True, allow_nan=False) + "\n")
    tmp.replace(LEDGER)
    PAGE.parent.mkdir(exist_ok=True)
    PAGE.write_text(report(data))
    print("Synthetic precision grid saved to", PAGE.relative_to(ROOT))


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
