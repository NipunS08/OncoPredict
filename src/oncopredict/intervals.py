"""Repeated development studies and patient bootstrap calibration on synthetic data only."""

import argparse
import hashlib
import json
import os
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path
from time import monotonic

import numpy as np

from .benchmark import fingerprint
from .cohort import ROOT, require
from .intervals_engine import SOURCE, estimate, library_path
from .readiness import check
from .simulation import Scenario, clocks, sample

CONFIG = ROOT / "configs/intervals.json"
PLAN = json.loads(CONFIG.read_text())
SETTINGS = PLAN["settings"]
BASE = PLAN["n"]
MASTER = PLAN["master"]
OUT = ROOT / "runs/intervals"
CHUNK = 16
# Columns of each experiment. Unsupported rows retain n and event counts.
N, EVENTS, FULL, PARTIAL, GAIN, CHANGE, FALLBACK, FULL_FALLBACK = range(8)
FIELDS = ["n", "events", "full", "coverage60", "gain", "change", "fallback", "full_fallback"]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def design():
    status = check()
    require(
        status["eligible"] == 0
        and status["status"] == "blocked"
        and PLAN["external_scoring"] is False,
        "Step 7 is restricted to generated inputs",
    )
    paths = [
        CONFIG,
        ROOT / "docs/intervals_protocol.md",
        Path(__file__),
        SOURCE,
        SOURCE.with_suffix(".py"),
        SOURCE.with_name("intervals_python.py"),
        SOURCE.with_name("simulation.py"),
        SOURCE.with_name("readiness.py"),
    ]
    return {**fingerprint(), **{str(p.relative_to(ROOT)): sha(p) for p in paths}}


def stream(number, setting, n, i):
    return np.random.default_rng([MASTER, number, setting, n, i])


@lru_cache
def mechanism(setting):
    label = SETTINGS[setting]
    scenario = Scenario(
        "selective" if label == "selective" else "linear",
        PLAN["target_censor"][setting],
        0.0 if label == "null" else 1.0,
    )
    n = 200_000
    _, event, censor = clocks(stream(0, setting, n, 0), n, scenario)
    return scenario, float(np.quantile(censor / event, scenario.censor))


def cohort(setting, n, i, source):
    scenario, rate = mechanism(setting)
    enriched = SETTINGS[setting] == "enriched"
    x, t, d = sample(stream(source, setting, n, i), n, scenario, rate, enriched)
    if enriched:
        # Integer clock ticks preserve exact ties for training and evaluation.
        t = np.ceil(t / PLAN["time_unit"])
    return x, t, d


def evaluate(x, t, d, w, strict=False):
    fit = estimate(x, t, d, w, strict=strict)
    if fit is None:
        return [len(t), int(d.sum()), *([np.nan] * 6)]
    c = fit["coverage"]
    r = fit["random"]
    gain = (c[0] - r[0] + 2 * (c[1] - r[1]) + c[2] - r[2]) / 4
    f = fit["fit_fallbacks"]
    return [len(t), int(d.sum()), fit["full"], c[1], gain, c[1] - fit["full"], sum(f[1:]), f[0]]


def inner(x, t, d, settings, i, draws):
    n = len(t)
    rng = stream(4, settings, n, i)
    output = np.empty((draws, len(FIELDS)))
    for j, row in enumerate(rng.integers(n, size=(draws, n))):
        frequency = np.bincount(row, minlength=n)
        keep = frequency > 0
        output[j] = evaluate(x[keep], t[keep], d[keep], frequency[keep])
    return output


def block(job):
    source, setting, n, start, end = job
    records = {}
    points = []
    raw = []
    draws = []
    for i in range(start, end):
        x, t, d = cohort(setting, n, i, source)
        w = np.ones(n, dtype=int)
        points.append(evaluate(x, t, d, w))
        if source == 2:
            raw.append(evaluate(x, t, d, w, strict=True))
            draws.append(inner(x, t, d, setting, i, PLAN["boot"]))
    records["points"] = np.array(points)
    if source == 2:
        records.update(strict=np.array(raw), draws=np.array(draws))
    return records


def jobs():
    # Interleave settings so partial runs never amount to selecting a favourite scenario.
    for source, n, reps in [
        (1, BASE, PLAN["reference"]),
        (2, BASE, PLAN["outer"]),
        *((3, larger, PLAN["growth_reps"]) for larger in PLAN["larger"]),
    ]:
        width = {1: 128, 2: 2, 3: CHUNK}[source]
        for i in range(0, reps, width):
            for setting in range(len(SETTINGS)):
                yield source, setting, n, i, min(i + width, reps)


def name(job):
    return "-".join(map(str, job)) + ".npz"


def save(job):
    file = OUT / name(job)
    tmp = file.with_suffix(f".{os.getpid()}.tmp")
    data = block(job)
    with tmp.open("wb") as f:
        np.savez(f, **data)
    tmp.replace(file)
    return file.name, sha(file)


def record(path, payload):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(payload, sort_keys=True, indent=2, allow_nan=False) + "\n")
    tmp.replace(path)


def run(workers, resume=False):
    require(
        1 <= workers <= 10 and library_path().exists(), "Check workers or build intervals-engine"
    )
    before = design()
    OUT.mkdir(mode=0o700, exist_ok=True, parents=True)
    meta = {
        "inputs": before,
        "engine_sha": sha(library_path()),
        "fields": FIELDS,
        "real_records": 0,
        "rates": [mechanism(i)[1] for i in range(len(SETTINGS))],
    }
    progress = OUT / "progress.json"
    completed = {}
    if resume and progress.exists():
        old = json.loads(progress.read_text())
        require(old["meta"] == meta, "Cannot resume a different build or design")
        completed = old["files"]
        require(
            set(completed) <= {name(job) for job in jobs()}
            and all(sha(OUT / key) == val for key, val in completed.items()),
            "Stale partial study",
        )
    tasks = [job for job in jobs() if name(job) not in completed]
    total = len(tasks) + len(completed)
    start = monotonic()
    print(f"Resuming {len(completed)}/{total} blocks. Synthetic cohorts only.", flush=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for job, (key, digest) in zip(tasks, pool.map(save, tasks)):
            completed[key] = digest
            count = len(completed)
            if count % 8 == 0 or count == total:
                record(progress, {"meta": meta, "files": completed})
                print(
                    f"{count}/{total} blocks. Stream {job[0]}, n={job[2]},"
                    f" through replicate {job[4]}. {monotonic() - start:.1f}s",
                    flush=True,
                )
    require(before == design() and sha(library_path()) == meta["engine_sha"], "Run changed")
    require(set(completed) == {name(job) for job in jobs()}, "Missing blocks")
    record(OUT / "manifest.json", {"meta": meta, "files": completed})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    run(args.workers, args.resume)
