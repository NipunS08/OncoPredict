"""Step 4. Compare 60% record review with a common full fit in synthetic cohorts."""

import argparse
import csv
import hashlib
import json
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from .acquisition import Vault, choose, cover_sequence, kernel
from .benchmark import SPEC, fingerprint, predict_paid, sizes
from .cohort import ROOT, require
from .simulation import SCENARIOS, SEED, TARGET_SE, TEST_SIZE, calibrate, sample, strict_c
from .survival import fit, standardize

NAMES = ("null", "linear", "heavy", "rare", "selective", "crossing", "enrichment")
POOLS = (42, 60)
REPS = 200
MARGIN = 0.02
POLICIES = ("random", "coverage", "diversity", "order")
OUT = ROOT / "runs/budget"
PAGE = ROOT / "reports/BUDGET_SIMULATION.md"


def populations(name):
    return ("source", "selected") if name == "enrichment" else ("source",)


def review(policy, x, xt, k, vault, perm, rng):
    """Stop benchmark.replay at 60%, respecting the 40% batch boundary."""
    prefix, middle, stop = sizes(len(x))[2:5]
    fallback = 0
    if policy in ("random", "coverage"):
        ids = perm[:stop]
        if policy == "coverage":
            ids = cover_sequence(k, perm, prefix, np.full(len(x), 1 / len(x)), stop)
        t, d = vault.query(ids)
    else:
        require(policy in ("diversity", "order"), "Unknown policy")
        available = np.ones(len(x), bool)
        available[perm[:prefix]] = False
        t, d = vault.query(perm[:prefix])
        for end in (middle, stop):
            while len(vault.paid) < end:
                pick, failed = choose(
                    policy,
                    x,
                    k,
                    vault.paid,
                    perm[available[perm]],
                    t,
                    d,
                    min(2, end - len(vault.paid)),
                    rng,
                    SPEC["order_alpha"],
                    SPEC["committee"],
                )
                t, d = vault.query(pick)
                available[pick] = False
                fallback += len(pick) * int(failed)
    require(len(set(vault.paid)) == stop, "Wrong budget")
    require(np.array_equal(perm[:prefix], vault.paid[:prefix]), "Unpaired prefix")
    score, reason = predict_paid(x, xt, t, d, vault.paid, SPEC["ridge"])
    return score, int(bool(reason)), int(d.sum()), fallback


def trial(job):
    """Keep test patients independent of all training pools and shared across arms."""
    scenario, rate, n, rep, test_size = job

    def rng(stream):
        return np.random.default_rng([SEED, 4, SCENARIOS.index(scenario), n, rep, stream])

    groups = populations(scenario.name)
    tests = [
        sample(rng(10 + j), test_size, scenario, rate, g == "selected")
        for j, g in enumerate(groups)
    ]
    test_x = np.vstack([x for x, _, _ in tests])
    perm = rng(2).permutation(n)
    rows = []
    for j, train in enumerate(groups):
        raw, t, d = sample(rng(20 + j), n, scenario, rate, train == "selected")
        x, xt = standardize(raw, test_x)
        k = kernel(x)
        scores = []
        data = {
            "scenario": scenario.name,
            "n": n,
            "rep": rep,
            "train": train,
            "rate": rate,
            "train_events": int(d.sum()),
        }
        for policy in POLICIES:
            score, failed, count, fallback = review(policy, x, xt, k, Vault(t, d), perm, rng(3))
            scores.append(score)
            data[policy + "_failed"] = failed
            data[policy + "_events"] = count
            if policy == "order":
                data["fallback_reviews"] = fallback
        model = fit(x, t, d, SPEC["ridge"])
        data["full_failed"] = int(bool(model.reason))
        scores.append(model.predict(xt))
        pred = np.stack(scores)
        require(np.isfinite(pred).all(), "Nonfinite predictions")
        for g, (_, y, event), test_pred in zip(groups, tests, np.split(pred, len(groups), axis=1)):
            c = strict_c(y, event, test_pred)
            require(np.isfinite(c).all(), "Unscorable synthetic population")
            row = {**data, "test": g, "test_events": int(event.sum()), "full": float(c[-1])}
            row.update({policy: float(v) for policy, v in zip(POLICIES, c[:-1])})
            rows.append(row)
    return rows


def jobs(reps=REPS, test_size=TEST_SIZE):
    for name in NAMES:
        scenario = next(s for s in SCENARIOS if s.name == name)
        rate = calibrate(scenario)
        for n, rep in product(POOLS, range(reps)):
            yield scenario, rate, n, rep, test_size


def estimate(v):
    return {"mean": float(np.mean(v)), "mcse": float(np.std(v, ddof=1) / np.sqrt(len(v)))}


def summarize(rows, reps=REPS, test_size=TEST_SIZE):
    """Check the complete paired design before computing any group means."""
    require(reps >= 2, "Need at least two draws")
    grid = {
        (name, n, tr, te): []
        for name, n in product(NAMES, POOLS)
        for tr, te in product(populations(name), repeat=2)
    }
    train_fields = ["train_events", "full_failed", "fallback_reviews"] + [
        p + s for p in POLICIES for s in ("_failed", "_events")
    ]
    train_checks, test_checks, rates = {}, {}, {}
    for r in rows:
        key = r["scenario"], r["n"], r["train"], r["test"]
        require(key in grid and r["rep"] == len(grid[key]), "Missing or duplicated replicate")
        grid[key].append(r)
        name, n, tr, te = key
        require(
            rates.setdefault(name, r["rate"]) == r["rate"] and 0 < r["rate"] < np.inf,
            "Invalid calibration",
        )
        tkey = (name, n, r["rep"])
        info = tuple(r[v] for v in train_fields)
        require(train_checks.setdefault((*tkey, tr), info) == info, "Different fits across tests")
        require(
            test_checks.setdefault((*tkey, te), r["test_events"]) == r["test_events"],
            "Different test cohorts",
        )
        prefix, _, stop = sizes(n)[2:5]
        require(0 <= r["fallback_reviews"] <= stop - prefix, "Invalid fallback count")
        require(
            0 <= r["train_events"] <= n and 0 < r["test_events"] <= test_size, "Bad event count"
        )
        for p in (*POLICIES, "full"):
            count = r["train_events"] if p == "full" else r[p + "_events"]
            budget = n if p == "full" else stop
            require(
                max(0, r["train_events"] - (n - budget)) <= count <= min(budget, r["train_events"]),
                "Bad paid events",
            )
            failed = r[p + "_failed"]
            require(failed in (0, 1) and (count >= 3 or failed), "Bad fallback")
            require(0 <= r[p] <= 1 and (not failed or r[p] == 0.5), "Bad concordance")
    settings = []
    precision = []
    for (name, n, tr, te), items in grid.items():
        require(len(items) == reps, "Incomplete experiment")

        def col(field, records=items):
            return np.array([i[field] for i in records])

        full = col("full")
        prefix, _, stop = sizes(n)[2:5]
        policies = {}
        for p in POLICIES:
            v = col(p)
            vs_full = estimate(v - full)
            vs_random = estimate(v - col("random"))
            precision.append(vs_full["mcse"])
            if p != "random":
                precision.append(vs_random["mcse"])
            policies[p] = {
                "c": estimate(v),
                "vs_full": vs_full,
                "vs_random": vs_random,
                "loss_gt_002": float(np.mean((full - v) > MARGIN)),
                "fit_failure_rate": float(np.mean(col(p + "_failed"))),
                "mean_events": float(np.mean(col(p + "_events"))),
            }
        incremental = estimate(col("order") - col("coverage"))
        precision.append(incremental["mcse"])
        settings.append(
            {
                "scenario": name,
                "n": n,
                "train": tr,
                "test": te,
                "paid": int(stop),
                "prefix": int(prefix),
                "train_censored": float(1 - col("train_events").mean() / n),
                "test_censored": float(1 - col("test_events").mean() / test_size),
                "full": estimate(full),
                "full_failure_rate": float(col("full_failed").mean()),
                "policies": policies,
                "order_minus_coverage": incremental,
                "order_fallback_rate": float(col("fallback_reviews").mean() / (stop - prefix)),
            }
        )
    return {
        "replicates": reps,
        "test_size": test_size,
        "seed": SEED,
        "rows": len(rows),
        "margin": MARGIN,
        "mcse_target": TARGET_SE,
        "paired_contrasts": len(precision),
        "max_mcse": max(precision),
        "above_target": sum(v > TARGET_SE for v in precision),
        "settings": settings,
    }


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def hashes():
    lock = json.loads((ROOT / "configs/budget.json").read_text())
    expected = {
        "policies": list(POLICIES),
        "review_percent": 60,
        "reference_percent": 100,
        "provisional_tolerance": MARGIN,
        "simulation_repetitions": REPS,
        "simulation_pool_sizes": list(POOLS),
        "simulation_test_size": TEST_SIZE,
        "simulation_scenarios": list(NAMES),
    }
    require(all(lock.get(k) == v for k, v in expected.items()), "Simulation design mismatch")
    paths = [
        Path(__file__),
        Path(__file__).with_name("simulation.py"),
        ROOT / "docs/budget_protocol.md",
        ROOT / "configs/budget.json",
    ]
    return {**fingerprint(), **{str(p.relative_to(ROOT)): sha(p) for p in paths}}


def read_csv(path):
    with path.open(newline="", encoding="utf-8") as f:
        rows = []
        for r in csv.DictReader(f):
            row = {}
            for k, v in r.items():
                if k in ("train", "test", "scenario"):
                    row[k] = v
                elif k in (*POLICIES, "full", "rate"):
                    row[k] = float(v)
                else:
                    row[k] = int(v)
            rows.append(row)
    return rows


def paired(est):
    mark = " †" if est["mcse"] > TARGET_SE else ""
    return f"{est['mean']:+.4f} ± {est['mcse']:.4f}{mark}"


def label(s):
    if s["scenario"] != "enrichment":
        return s["scenario"]
    return f"enrichment {s['train']} → {s['test']}"


def report(summary):
    lines = [
        "# How much ranking performance changes at 60% review",
        "",
        "**Synthetic cohorts only.** [Step 4 protocol](../docs/budget_protocol.md) · [Development study](BUDGET.md) · [Simulation mechanisms](simulation.md)",
        "",
        f"Each setting uses {summary['replicates']} independent draws and {summary['test_size']:,} fresh test subjects per test population per draw. All strategies share a training pool, an initial 20% random prefix, the held-out test population and one full-review model. We review 26 of 42 or 36 of 60 people, rounding up. Each record costs one even when censored.",
        "",
        "## Paired change from full review",
        "",
        "Entries show mean C at 60% minus C at 100% ± one Monte Carlo standard error (MCSE). Higher values favor partial review. Full C is the mean strict concordance of the shared reference model. The null setting has no predictive signal. Matching chance-level full review does not demonstrate practical usefulness.",
        "",
        "| Setting, training → test | n | Full C | Random | Coverage | Farthest first | Order |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    for s in summary["settings"]:
        effects = " | ".join(paired(s["policies"][p]["vs_full"]) for p in POLICIES)
        lines.append(f"| {label(s)} | {s['n']} | {s['full']['mean']:.4f} | {effects} |")
    lines += [
        "",
        "## Does selection help at the same cost?",
        "",
        "| Setting, training → test | n | Coverage − random | Farthest first − random | Order − random | Order − coverage |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for s in summary["settings"]:
        effects = " | ".join(paired(s["policies"][p]["vs_random"]) for p in POLICIES[1:])
        lines.append(f"| {label(s)} | {s['n']} | {effects} | {paired(s['order_minus_coverage'])} |")
    lines += [
        "",
        f"MCSE equals the sample SD of paired differences divided by the square root of the number of draws. {summary['above_target']} of {summary['paired_contrasts']} contrasts exceeded the {TARGET_SE} target. The dagger (†) marks these contrasts. The largest MCSE was {summary['max_mcse']:.5f}. This measures simulation precision conditional on the generator. It does not quantify clinical uncertainty.",
        "",
        "## Frequency of a loss greater than 0.02",
        "",
        "Each entry is the share of individual draws for which full C exceeded partial C by more than 0.02. This descriptive threshold has no clinical validation. A small average difference can coexist with frequent large losses. These rates cannot establish noninferiority or real-world savings.",
        "",
        "| Setting, training → test | n | Random | Coverage | Farthest first | Order |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for s in summary["settings"]:
        losses = " | ".join(f"{s['policies'][p]['loss_gt_002']:.1%}" for p in POLICIES)
        lines.append(f"| {label(s)} | {s['n']} | {losses} |")
    lines += [
        "",
        "## Fit failures and adaptive fallback",
        "",
        "A failed model assigns constant risk and remains in all summaries. Fit columns are failure rates per draw. The last column counts order-policy reviews reverting to coverage divided by the reviews after the initial prefix through 60%. Uniform coverage fallback can reduce the difference between the two strategies.",
        "",
        "| Setting, training → test | n | Censored train / test | Full | Random | Coverage | Farthest first | Order | Order fallback |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for s in summary["settings"]:
        failures = " | ".join(f"{s['policies'][p]['fit_failure_rate']:.1%}" for p in POLICIES)
        lines.append(
            f"| {label(s)} | {s['n']} | {s['train_censored']:.1%} / {s['test_censored']:.1%} | {s['full_failure_rate']:.1%} | {failures} | {s['order_fallback_rate']:.1%} |"
        )
    lines += [
        "",
        "## Design and reproduction",
        "",
        "The moderate linear, null, rare, selective and crossing settings target 50% censoring. Heavy censoring and the enrichment source target 70%. In enrichment, selection retains observed events and samples censored observations with probability 51/106. Each training population is scored on both independent test populations. The two training pools share the same test draws, so four combinations within one repetition are correlated. The rare setting changes both a measured feature and underlying risk in a 5% subgroup. Selective censoring shares an unobserved risk factor with the event clock.",
        "",
        "Two synthetic predictors are scaled in the training pool. The fixed ridge Cox model uses the same canonical patient order for every fit. Adaptive batches contain up to two people and cannot cross the 40% or 60% boundary. The model sees paid outcomes only. A separate full fit uses all training records. Each earlier observed event is compared only with strictly later observations and risk ties earn half credit.",
        "",
        f"Seed {SEED}, stream family 4. [Per-draw CSV](../runs/budget/simulation.csv) · [Summary and hashes](../runs/budget/simulation.json). Rebuild with `PYTHONPATH=src .venv/bin/python -m oncopredict.budget_simulation --workers 4`. Replace `--workers 4` with `--verify` for offline verification.",
        "",
    ]
    return "\n".join(lines)


def summary_from_csv(path):
    rows = read_csv(path)
    result = summarize(rows)
    result.update(hashes=hashes(), csv_sha256=sha(path))
    return rows, result


def verify():
    rows, result = summary_from_csv(OUT / "simulation.csv")
    require(
        result == json.loads((OUT / "simulation.json").read_text()),
        "Stale simulation summary or hashes",
    )
    require(report(result) == PAGE.read_text(), "Stale simulation report")
    checks = {("null", 42, 0), ("heavy", 60, REPS - 1), ("enrichment", 42, REPS // 2)}
    done = 0
    for job in jobs():
        scenario, _, n, rep, _ = job
        if (scenario.name, n, rep) in checks:
            saved = [
                r for r in rows if (r["scenario"], r["n"], r["rep"]) == (scenario.name, n, rep)
            ]
            require(saved == trial(job), "Simulation refit mismatch")
            done += 1
    require(done == len(checks), "Missing spot checks")
    print(f"Verified {len(rows)} simulation rows, summary, report and {done} deterministic refits.")


def limit_threads():
    threadpool_limits(limits=1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    require(args.workers > 0, "Workers must be positive")
    limit_threads()
    if args.verify:
        verify()
        return
    before = hashes()
    rows = []
    with ProcessPoolExecutor(max_workers=args.workers, initializer=limit_threads) as pool:
        for i, block in enumerate(pool.map(trial, jobs(), chunksize=4), start=1):
            rows.extend(block)
            if i % REPS == 0:
                print(f"Completed {i} of {len(NAMES) * len(POOLS) * REPS} draws", flush=True)
    require(before == hashes(), "Simulation inputs changed during the run")
    OUT.mkdir(parents=True, exist_ok=True)
    PAGE.parent.mkdir(parents=True, exist_ok=True)
    path = OUT / "simulation.csv"
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    _, result = summary_from_csv(path)
    (OUT / "simulation.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    PAGE.write_text(report(result))
    print(f"Saved {len(rows)} paired test rows and {PAGE.name}.")


if __name__ == "__main__":
    main()
