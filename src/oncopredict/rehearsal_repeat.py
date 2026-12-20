"""Post-hoc check of whether the conservative intervals recur with new training pools.

Fixed follow-up experiment after seeing 598/600 in the first rehearsal. Twenty new
source pools, 100 new 120-person test cohorts per source, 500 draws per interval.
No retries, filtering on model quality, or choices based on individual results.
"""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from pathlib import Path

import numpy as np

from .cohort import require
from .frozen_review import freeze, predict
from .paired_validation import evaluate
from .rehearsal import (
    CAL,
    KEYS,
    OUT,
    PLAN,
    SEED,
    contrast,
    population,
    restore,
    save,
    setting,
)
from .rehearsal_math import crosscheck

SOURCES = 20
TESTS = 100
SIZE = 120


def repeat(j):
    x, t, d = population("heavy", PLAN["source_n"], 6, j)
    f = freeze(x, t, d, SEED + 100 + j)
    expected = crosscheck(f, setting("heavy")[1], [])
    target = expected["delta"]
    rows = []
    for rep in range(TESTS):
        features, time, event = population("heavy", SIZE, 7, j, rep)
        scores = predict(f, features)[list(KEYS)]
        require(np.any(event & (time < time.max())), "Unscorable repeated test cohort")
        res = evaluate(time, event, scores, CAL["bootstrap_draws"], [SEED, 8, j, rep])
        r = contrast(res, 0, 1)
        rows.append({"rep": rep, "invalid": res["invalid"], **r})
    return {
        "source": j,
        "bundle": f["sha256"],
        "source_events": int(d.sum()),
        "truth": target,
        "full": expected["full"],
        "full_failure": bool(f["logs"]["full"]["failures"]),
        "coverage_failures": f["logs"]["coverage_60"]["failures"],
        "tests": rows,
    }


def summary(records):
    require(
        [r["source"] for r in records] == list(range(SOURCES))
        and len({r["bundle"] for r in records}) == SOURCES,
        "Missing or duplicate source",
    )
    details = []
    for r in records:
        sample = r["tests"]
        require([v["rep"] for v in sample] == list(range(TESTS)), "Incomplete repeated tests")
        truth = r["truth"]
        lo, hi = np.array([v["interval"] for v in sample]).T
        require(
            np.all((-1 <= lo) & (lo <= hi) & (hi <= 1)) and -1 <= truth <= 1, "Malformed interval"
        )
        details.append(
            {
                "inclusion": float(np.mean((lo <= truth) & (truth <= hi))),
                "median_width": float(np.median(hi - lo)),
                "invalid": sum(v["invalid"] for v in sample),
                "truth": truth,
                "full": r["full"],
                "full_failure": r["full_failure"],
                "coverage_failures": r["coverage_failures"],
                "events": r["source_events"],
            }
        )
    fractions = [r["inclusion"] for r in details]
    return {
        "sources": SOURCES,
        "tests_per_source": TESTS,
        "n": SIZE,
        "details": details,
        "average": float(np.mean(fractions)),
        "lo": min(fractions),
        "hi": max(fractions),
        "mcse": float(np.std(fractions, ddof=1) / np.sqrt(SOURCES)),
    }


def digests():
    return {
        p.name: sha256(p.read_bytes()).hexdigest()
        for p in [Path(__file__), Path(__file__).with_name("rehearsal_math.py")]
    }


def run(workers):
    require(workers > 0, "Invalid workers")
    inputs = restore()["hashes"]
    before = digests()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        records = list(pool.map(repeat, range(SOURCES)))
    require(inputs == restore()["hashes"] and before == digests(), "Changed simulation")
    estimates = summary(records)
    save(
        "repeated_sources.json",
        {"inputs": inputs, "hashes": before, "records": records, "summary": estimates},
    )
    print("Repeated-source inclusion", estimates["average"], "MCSE", estimates["mcse"])


def read(verify=False):
    obj = json.loads((OUT / "repeated_sources.json").read_text())
    require(
        obj["inputs"] == restore()["hashes"]
        and obj["hashes"] == digests()
        and obj["summary"] == summary(obj["records"]),
        "Stale repeat check",
    )
    if verify:
        for j in (0, SOURCES - 1):
            require(repeat(j) == obj["records"][j], "Independent source refit mismatch")
    return obj["summary"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    run(parser.parse_args().workers)
