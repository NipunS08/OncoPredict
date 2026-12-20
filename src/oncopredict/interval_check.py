"""Small synthetic null check for the paired patient bootstrap."""

import hashlib
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.stats import binomtest
from threadpoolctl import threadpool_limits

from .benchmark import SPEC
from .cohort import ROOT, require
from .resampling import interval, paired

SEED = 602741
COHORTS = 60
DRAWS = 99
N = 62
PARTITION = SPEC["partitions"][0]
START = SPEC["starts"][0]


def cohort(i):
    """The event and censoring hazards yield 21 expected events among 62 people."""
    rng = np.random.default_rng([SEED, i, 0])
    x = rng.standard_normal(size=(N, 2))
    failure = rng.exponential(scale=1.0, size=N)
    censor = rng.exponential(scale=21 / 41, size=N)
    return x, np.minimum(failure, censor), failure < censor


def draw(i, j):
    rng = np.random.default_rng([SEED, i, 1, j])
    return np.unique(rng.integers(N, size=N), return_counts=True)


def estimate(x, t, d, weights):
    return paired(x, t, d, weights, partitions=[PARTITION], starts=[START])


def replicate(i, draws=DRAWS):
    x, t, d = cohort(i)
    point = estimate(x, t, d, np.ones(N, int))
    values = []
    sizes = []
    attempts = 0
    if point is not None:
        while len(values) < draws and attempts < 2 * draws:
            idx, w = draw(i, attempts)
            attempts += 1
            delta = estimate(x[idx], t[idx], d[idx], w)
            if delta is not None:
                values.append(delta)
                sizes.append(len(idx))
    result = {
        "cohort": i,
        "events": int(d.sum()),
        "point": point,
        "attempts": attempts,
        "valid": len(values),
        "bounds": None,
    }
    if len(values) == draws:
        lower, upper = interval(values)
        result.update(
            bounds=[lower, upper],
            covered=lower <= 0 <= upper,
            distinct_n=float(np.mean(sizes)),
            sd=float(np.std(values, ddof=1)),
        )
    return result


def summary(rows):
    valid = [r for r in rows if r["bounds"] is not None]
    require(len(valid) >= 2, "Insufficient completed null experiments")
    covered = sum(r["covered"] for r in valid)
    mc = binomtest(covered, len(valid)).proportion_ci(confidence_level=0.95, method="exact")
    return {
        "complete": len(valid),
        "covered": covered,
        "rate": covered / len(valid),
        "mc_interval": [mc.low, mc.high],
        "below": sum(r["bounds"][1] < 0 for r in valid),
        "above": sum(r["bounds"][0] > 0 for r in valid),
        "attempts": sum(r["attempts"] for r in rows),
        "unsupported": sum(r["attempts"] - r["valid"] for r in rows),
        "mean_n": float(np.mean([r["distinct_n"] for r in valid])),
        "mean_events": float(np.mean([r["events"] for r in valid])),
        "mean_point": float(np.mean([r["point"] for r in valid])),
        "sd_point": float(np.std([r["point"] for r in valid], ddof=1)),
        "mean_sd": float(np.mean([r["sd"] for r in valid])),
        "mean_width": float(np.mean([r["bounds"][1] - r["bounds"][0] for r in valid])),
    }


def worker(i):
    with threadpool_limits(limits=1):
        return replicate(i)


def run():
    with ProcessPoolExecutor(max_workers=3) as pool:
        rows = list(pool.map(worker, range(COHORTS)))
    return {
        "seed": SEED,
        "cohorts": COHORTS,
        "target_draws": DRAWS,
        "n": N,
        "partition": PARTITION,
        "start": START,
        "summary": summary(rows),
        "rows": rows,
    }


def report(result):
    s = result["summary"]
    lo, hi = s["mc_interval"]
    return f"""# Bootstrap stress test with no predictive signal

**{s["covered"]} of {s["complete"]}** evaluable synthetic experiments produced a nominal 95% percentile interval containing the true contrast of zero. The estimated coverage was **{s["rate"]:.1%}**, with an exact 95% binomial Monte Carlo interval of **{lo:.2%} to {hi:.2%}**. The latter describes uncertainty across independent simulations. It cannot quantify uncertainty about the treatment of real records or the effect of an acquisition strategy in the oral cohort.

## Design

We generated {result["cohorts"]} independent cohorts of {result["n"]} simulated people. Each had two independent standard normal features, a continuous exponential event time with rate 1 and an independent exponential censoring time with rate 41/21. Neither clock depends on the features. The probability of observing an event is 21/62. In expectation a score from either learning strategy gives half credit for a comparable held-out pair, so the population difference in concordance is zero.

Each experiment used one three-fold event-stratified partition (seed {result["partition"]}) and one acquisition start (seed {result["start"]}). Both policies shared the same initial random reviews. The [paired estimator](../src/oncopredict/resampling.py) recalculated the integrated coverage-minus-random concordance difference over 40%, 60% and 80% of the available training pool, with weights 0.25, 0.50 and 0.25.

For each interval we drew {result["n"]} people with replacement, regrouped duplicate copies by identity before partitioning and charged each unique person at most one review. Multiplicities entered scaling, coverage, fitting and test-pair counts. We repeated the full comparison in each resample and took the 2.5th and 97.5th percentiles of {result["target_draws"]} supported draws. Unsupported draws were replaceable up to twice that attempt count. Experiments lacking a point estimate or a complete draw set were excluded.

| Diagnostic | Result |
|---|---:|
| Excluded experiments | {result["cohorts"] - s["complete"]} |
| Intervals entirely below / above zero | {s["below"]} / {s["above"]} |
| Unsupported draws / attempted draws | {s["unsupported"]} / {s["attempts"]:,} |
| Mean event count in original cohorts | {s["mean_events"]:.2f} |
| Mean number of distinct people per resample | {s["mean_n"]:.2f} |
| Mean original contrast | {s["mean_point"]:+.4f} |
| SD of original contrasts across cohorts | {s["sd_point"]:.4f} |
| Mean within-cohort bootstrap SD | {s["mean_sd"]:.4f} |
| Mean percentile interval width | {s["mean_width"]:.4f} |

## Interpretation

The average resampled spread exceeded the observed variation of the original estimates across cohorts. The loss of distinct people and changes in review budgets during resampling could contribute to this difference. Wide intervals readily include zero even if they perform poorly for nonzero effects.

This inexpensive check uses fewer partitions, fewer starts and fewer bootstrap draws than the main analysis. It also omits outcome enrichment, tied times, informative censoring and genuine molecular signal. A result compatible with nominal coverage in this setting leaves substantial uncertainty about the more complex study. Retain the exploratory interpretation of the main interval. Further assessment would require nonzero reference effects, the complete repeated-split design, and many more independent cohorts and bootstrap draws.

Run `PYTHONPATH=src .venv/bin/python -m oncopredict.interval_check` to reproduce this report and `runs/interval_check.json`. The master simulation seed is {result["seed"]}. No clinical records are loaded.
"""


def main():
    result = run()
    result["hashes"] = {
        name: hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
        for name in (
            "interval_check.py",
            "resampling.py",
            "benchmark.py",
            "acquisition.py",
            "survival.py",
        )
    }
    for directory in ("runs", "reports"):
        (ROOT / directory).mkdir(exist_ok=True)
    (ROOT / "runs/interval_check.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    (ROOT / "reports/interval_check.md").write_text(report(result))
    print("Wrote reports/interval_check.md", result["summary"])


if __name__ == "__main__":
    main()
