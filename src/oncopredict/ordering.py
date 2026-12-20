"""Locked, paired synthetic comparison for the proposed Step 8 acquisition rule."""

import argparse
import hashlib
import json
import os
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path
from time import monotonic

import numpy as np

from .acquisition import Vault
from .benchmark import SPEC, fingerprint, sizes
from .cohort import ROOT, require
from .ordering_policy import POLICIES, select
from .readiness import check
from .simulation import SCENARIOS, Scenario, clocks, sample, strict_c
from .survival import fit, standardize

CONFIG = ROOT / "configs/ordering.json"
PLAN = json.loads(CONFIG.read_text())
MASTER = PLAN["seed"]
SETTINGS = PLAN["settings"]
COUNT = PLAN["repetitions"]
N = PLAN["training_n"]
TEST = PLAN["test_n"]
OUT = ROOT / "runs/ordering"
CHUNK = 10


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def lock():
    status = check()
    require(
        status["status"] == "blocked"
        and status["eligible"] == 0
        and PLAN["external_scoring"] is False
        and PLAN["policies"] == list(POLICIES)
        and PLAN["checkpoints"] == [40, 60, 80]
        and PLAN["primary"] == ["heavy", "proposed", "coverage", 60]
        and (N, COUNT, TEST) == (42, 400, 2000),
        "Invalid Step 8 design",
    )
    files = [
        CONFIG,
        ROOT / "docs/ordering_protocol.md",
        Path(__file__),
        *(
            Path(__file__).with_name(f"{module}.py")
            for module in ("ordering_policy", "simulation", "readiness")
        ),
    ]
    return {**fingerprint(), **{str(p.relative_to(ROOT)): digest(p) for p in files}}


def store(path, data):
    path.parent.mkdir(parents=True, mode=0o700, exist_ok=True)
    tmp = path.with_suffix(f".{os.getpid()}.tmp")
    with tmp.open("w") as f:
        json.dump(data, f, allow_nan=False, separators=(",", ":"), sort_keys=True)
        f.write("\n")
    tmp.replace(path)


def stream(s, i, j):
    return np.random.default_rng([MASTER, s, i, j])


@lru_cache
def mechanism(s):
    key = SETTINGS[s]
    if key in ("shift", "enriched"):
        scenario = Scenario("linear", 0.70 if key == "shift" else 0.80)
    else:
        scenario = next(z for z in SCENARIOS if z.name == key)
    x, t, c = clocks(stream(s, 999999, 0), 200_000, scenario)
    if key == "shift":
        c *= np.exp(-1.25 * x[:, 0])
    return scenario, float(np.quantile(c / t, scenario.censor))


def generate(s, i, train, test_n=TEST):
    scenario, rate = mechanism(s)
    rng = stream(s, i, 1 if train else 2)
    size = N if train else test_n
    if SETTINGS[s] == "shift":
        x, t, c = clocks(rng, size, scenario)
        c *= np.exp((-1.25 if train else 1.25) * x[:, 0]) / rate
        return x, np.minimum(t, c), t <= c
    return sample(rng, size, scenario, rate, SETTINGS[s] == "enriched")


def coefficients(x, t, d, ids):
    a = np.sort(ids)
    fit_result = fit(x[a], t[a], d[a], SPEC["ridge"])
    require(fit_result.reason != "numerical_failure", "Cox solver failure")
    return fit_result.beta, int(bool(fit_result.reason))


def train_pool(x, t, d, perm, committee_rng):
    """Select using one private vault per rule. No evaluation data enter training.

    Refit the immutable prefixes after selection. Earlier fits depend on their
    paid records only, even though scoring is batched for speed.
    """
    prefix, first, sixty, last = map(int, sizes(len(t))[2:6])
    curves = {}
    coefs = []
    for p in POLICIES:
        vault = Vault(t, d)
        ids, log = select(x, vault, perm, last, p, rng=committee_rng if p == "order" else None)
        require(
            np.array_equal(ids[:prefix], perm[:prefix])
            and len(set(ids)) == last
            and np.array_equal(ids, vault.paid)
            and [z["id"] for z in log] == ids[prefix:].tolist(),
            "Invalid payment log",
        )
        fail = []
        counts = []
        for end in (first, sixty, last):
            beta, failed = coefficients(x, t, d, ids[:end])
            fail.append(failed)
            counts.append(int(d[ids[:end]].sum()))
            coefs.append(beta)
        paid = log[: sixty - prefix]
        row = {
            "order": ids.tolist(),
            "events": counts,
            "fail": fail,
            "fallback": sum(z["fallback"] for z in paid),
            "changed": sum(z["changed"] for z in paid),
        }
        if p == "proposed":
            # All probabilities were frozen before the record was purchased.
            row["proxy"] = [z["event_proxy"] for z in paid]
            row["labels"] = d[ids[:sixty]].astype(int).tolist()
        curves[p] = row
    beta, failed = coefficients(x, t, d, np.arange(len(t)))
    coefs.append(beta)
    return np.asarray(coefs), curves, failed


def trial(s, i, test_n=TEST):
    train_x, t, d = generate(s, i, True)
    perm = stream(s, i, 3).permutation(N)
    # Input scaling fit without any test profiles. Freeze before generating test data.
    x, _ = standardize(train_x, train_x[:0])
    coefs, curves, failed = train_pool(x, t, d, perm, stream(s, i, 4))
    raw, y, event = generate(s, i, False, test_n)
    _, xt = standardize(train_x, raw)
    scores = coefs @ xt.T
    cs = strict_c(y, event, scores)
    require(np.isfinite(cs).all() and len(cs) == 1 + 3 * len(POLICIES), "Unscorable simulation")
    for j, p in enumerate(POLICIES):
        curves[p]["c"] = cs[j * 3 : j * 3 + 3].tolist()
    return {
        "setting": SETTINGS[s],
        "rep": i,
        "train_events": int(d.sum()),
        "test_events": int(event.sum()),
        "full": float(cs[-1]),
        "full_fail": failed,
        "policies": curves,
    }


def jobs():
    return [(s, i) for i in range(0, COUNT, CHUNK) for s in range(len(SETTINGS))]


def blockname(job):
    s, i = job
    return f"{SETTINGS[s]}-{i:03d}.json"


def execute(job):
    s, i = job
    path = OUT / "generated" / blockname(job)
    store(path, [trial(s, k) for k in range(i, i + CHUNK)])
    return path.name, digest(path)


def run(workers, resume):
    require(1 <= workers <= 10, "Choose one to ten processes")
    pre = lock()
    progress = OUT / "progress.json"
    rates = [mechanism(s)[1] for s in range(len(SETTINGS))]
    files = {}
    if resume and progress.exists():
        old = json.loads(progress.read_text())
        require(old["inputs"] == pre and old["rates"] == rates, "Simulation changed")
        files = old["files"]
        require(
            set(files) <= {blockname(j) for j in jobs()}
            and all(digest(OUT / "generated" / k) == v for k, v in files.items()),
            "Stale simulation blocks",
        )
    pending = [j for j in jobs() if blockname(j) not in files]
    started = monotonic()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for key, sha in pool.map(execute, pending):
            files[key] = sha
            if len(files) % len(SETTINGS) == 0:
                store(progress, {"inputs": pre, "rates": rates, "files": files})
                print(
                    f"{len(files) * CHUNK}/{COUNT * len(SETTINGS)} paired experiments in {monotonic() - started:.1f}s",
                    flush=True,
                )
    require(pre == lock() and set(files) == {blockname(j) for j in jobs()}, "Study incomplete")
    store(
        OUT / "simulation.json", {"inputs": pre, "rates": rates, "files": files, "real_records": 0}
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    run(args.workers, args.resume)
