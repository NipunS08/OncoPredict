"""Two disjoint Step 14 development runs. Freeze each draw before evaluation."""

import argparse
import csv
import json
import os
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.stats import t as student

from .ablation import CASES, ROOT, brier, complete_test, observations
from .ablation import inputs as prior_inputs
from .acquisition import Vault
from .active import csv_bytes, features, fit_head, representation
from .active_analysis import check_head
from .active_policy import PREFIX
from .active_policy import select as previous
from .adaptivity import BUDGET, SIZE, check_equal
from .adaptivity_data import truth_scores
from .forecast_oracle import feature_probabilities, latent_probabilities
from .forecast_policy import RIDGE, diagnostic_select, forecasts, select
from .pretraining import require, sha, training_order
from .simulation import strict_c

OUT = ROOT / "runs/forecast"
CFG = ROOT / "configs/forecast.json"
PLAN = json.loads(CFG.read_text())
STAGES = ("oracle", "pilot")
TRACE = ("alpha", "pooled", "individual", "weight")
EXTRA = BUDGET - PREFIX


def inputs():
    a, b = PLAN["oracle"], PLAN["pilot"]
    require(
        PLAN == json.loads(CFG.read_text())
        and PLAN["version"] == "forecast-blend-v1"
        and PLAN["conditions"] == list(CASES)
        and PLAN["prefix"] == PREFIX == 13
        and PLAN["reviews"] == BUDGET == 38
        and PLAN["pool"] == SIZE == 62
        and PLAN["test"] == 2000
        and PLAN["ridge"] == RIDGE == 1.0
        and PLAN["gh_order"] == 7
        and PLAN["independent_order"] == 64
        and PLAN["endpoint"] == "truth"
        and PLAN["external_scoring"] is False
        and (a["draws"], a["offset"], a["family"]) == (800, 991700, 9)
        and (b["draws"], b["offset"], b["family"]) == (200, 1001700, 1)
        and a["policies"] == ["static", "pooled", "individual", "oracle", "latent"]
        and b["policies"] == ["static", "pooled", "individual", "blend"]
        and a["contrasts"] == ["oracle-pooled", "oracle-individual", "latent-pooled"]
        and b["contrasts"] == ["blend-pooled", "blend-individual", "blend-static"],
        "Unexpected Step 14 experiment",
    )
    files = [
        CFG,
        ROOT / "docs/forecast_protocol.md",
        Path(__file__),
        Path(__file__).with_name("forecast_oracle.py"),
        Path(__file__).with_name("forecast_policy.py"),
    ]
    return prior_inputs() | {str(p.relative_to(ROOT)): sha(p) for p in files}


def seed_for(stage, rep):
    require(
        stage in STAGES and type(rep) is int and 1 <= rep <= PLAN[stage]["draws"],
        "Invalid development draw",
    )
    return PLAN[stage]["offset"] + rep


def archive(stage, rep):
    return OUT / stage / "weights" / f"{rep:03d}.npz"


def load_weights(stage, rep):
    with np.load(archive(stage, rep), allow_pickle=False) as handle:
        params = dict(handle)
    require(all(np.isfinite(v).all() for v in params.values()), "Nonfinite model archive")
    return params


def acquire(stage, z, t, d, order, controls, retries):
    """No simulator probability is passed to an ordinary selector or prediction head."""
    methods = PLAN[stage]["policies"]
    require(
        set(controls) == ({"oracle", "latent"} if stage == "oracle" else set()),
        "Unexpected simulation controls",
    )
    orders, flags, coefs, failed = [], [], [], []
    saved = {}
    for policy in methods:
        vault = Vault(t, d)
        if policy == "static":
            ids, log = previous(z, vault, order, BUDGET, "static")
        elif policy in ("oracle", "latent"):
            ids, log = diagnostic_select(z, vault, order, BUDGET, controls[policy])
            saved[policy] = controls[policy]
        else:
            ids, log = select(z, vault, order, BUDGET, policy)
        require(
            vault.paid == ids.tolist() and [r["id"] for r in log] == ids[PREFIX:].tolist(),
            "Review chronology failed",
        )
        orders.append(ids)
        flags.append([r["fallback"] for r in log])
        if policy == "blend":
            saved["trace"] = np.array([[r[k] for k in TRACE] for r in log])
    for paid in orders:
        beta, failure = fit_head(z, t, d, paid, retries)
        coefs.append(beta)
        failed.append(failure)
    return dict(
        saved,
        ids=np.stack(orders),
        flags=np.array(flags),
        coef=np.stack(coefs),
        failed=np.array(failed),
    )


def fit_rep(stage, rep):
    seed = seed_for(stage, rep)
    params, _ = representation(seed, False)
    x, labels = observations("target_train", seed)
    z, order = features(params, x, "pca"), training_order(seed)
    # Only the diagnostic run constructs either simulator-informed policy.
    controls = {}
    if stage == "oracle":
        controls = {
            "oracle": feature_probabilities(z, params, PLAN["gh_order"], PLAN["independent_order"]),
            "latent": latent_probabilities(seed, PLAN["independent_order"]),
        }
    retries = []
    for key in CASES:
        fixed = {p: q[key] for p, q in controls.items()}
        history = acquire(stage, z, *labels[key], order, fixed, retries)
        params.update({key + "_" + k: v for k, v in history.items()})
    return params, retries


def histories(stage, params, key, order):
    n = len(PLAN[stage]["policies"])
    ids, flags, failed = [params[key + "_" + s] for s in ("ids", "flags", "failed")]
    require(
        ids.shape == (n, BUDGET)
        and np.issubdtype(ids.dtype, np.integer)
        and np.all((0 <= ids) & (ids < SIZE))
        and all(len(set(a)) == BUDGET for a in ids)
        and np.all(ids[:, :PREFIX] == order[:PREFIX])
        and np.array_equal(ids[0], params["base_ids"][0])
        and flags.shape == (n, EXTRA)
        and flags.dtype == bool
        and failed.shape == (n,)
        and np.isin(failed, (0, 1)).all()
        and params[key + "_coef"].shape == (n, 8),
        "Invalid orders, support or coefficients",
    )
    if stage == "pilot":
        trace = params[key + "_trace"]
        require(
            trace.shape == (EXTRA, 4)
            and np.all((0 <= trace) & (trace <= 1))
            and ids[3, PREFIX] == ids[1, PREFIX]
            and all(key + "_" + p not in params for p in ("oracle", "latent")),
            "Invalid pilot trace or unexpected oracle information",
        )
    return ids


def evaluate(stage, rep, params, *, verify=False):
    """Compute outcomes of frozen selections. The unseen prefix flags are scored only here."""
    seed = seed_for(stage, rep)
    order = training_order(seed)
    x, train = observations("target_train", seed)
    xt, test = observations("target_test", seed)
    z, held = features(params, x, "pca"), features(params, xt, "pca")
    truth, _ = complete_test(seed)
    methods = PLAN[stage]["policies"]
    design = np.column_stack((np.ones(SIZE), z))
    prefix, unseen = order[:PREFIX], order[PREFIX:]
    rows, trace = [], []
    for key in CASES:
        ids = histories(stage, params, key, order)
        beta, failed, flags = [params[key + "_" + s] for s in ("coef", "failed", "flags")]
        t, d = train[key]
        pred = beta @ held.T
        require(np.isfinite(pred).all(), "Invalid ranking predictions")
        complete = truth_scores(truth, pred)
        observed = strict_c(*test[key], pred)
        require(np.all((0 <= observed) & (observed <= 1)), "No observable test pairs")
        # The 49 unreviewed flags never appear in selection at the initial decision.
        *_, pooled, individual = forecasts(design, prefix, t[prefix], d[prefix])
        probs = {"pooled": np.full(SIZE, pooled), "individual": individual}
        if stage == "oracle":
            probs.update({p: params[key + "_" + p] for p in ("oracle", "latent")})
        else:
            probs["blend"] = probs["pooled"]
        header = {"rep": rep, "seed": seed, "condition": key}
        for j, p in enumerate(methods):
            paid = ids[j]
            if verify:
                check_head(z, t, d, paid, beta[j], failed[j])
            new = set(paid[PREFIX:])
            rows.append(
                {
                    **header,
                    "policy": p,
                    "budget": len(paid),
                    "truth": float(complete[j]),
                    "observed": float(observed[j]),
                    "events": int(d[paid].sum()),
                    "failed": int(failed[j]),
                    "fallback": int(flags[j].sum()),
                    "overlap_pooled": len(new.intersection(ids[1, PREFIX:])),
                    "overlap_individual": len(new.intersection(ids[2, PREFIX:])),
                    "initial_brier": brier(probs[p][unseen], d[unseen]) if p != "static" else "",
                }
            )
        if stage == "pilot":
            for i, pick in enumerate(ids[methods.index("blend"), PREFIX:]):
                vals = params[key + "_trace"][i].tolist()
                trace.append(
                    {
                        **header,
                        "review": PREFIX + i + 1,
                        "id": int(pick),
                        **dict(zip(TRACE, vals, strict=True)),
                        "event": int(d[pick]),
                    }
                )
    return rows, trace


def paired_contrasts(stage, rows):
    cfg = PLAN[stage]
    n = cfg["draws"]
    cutoff = float(student.ppf(1 - 0.025 / cfg["family"], n - 1))
    require(len(rows) == n * len(CASES) * len(cfg["policies"]), "Missing draw or policy")
    values = np.empty((n, len(CASES), len(cfg["policies"])))
    for i, r in enumerate(rows):
        rep, k, j = np.unravel_index(i, values.shape)
        require(
            (int(r["rep"]), int(r["seed"]), r["condition"], r["policy"])
            == (rep + 1, seed_for(stage, int(rep) + 1), CASES[k], cfg["policies"][j])
            and 0 <= float(r["truth"]) <= 1
            and 0 <= float(r["observed"]) <= 1,
            "Unpaired result",
        )
        values[rep, k, j] = float(r["truth"])
    results = []
    for k, key in enumerate(CASES):
        for contrast in cfg["contrasts"]:
            a, b = (cfg["policies"].index(p) for p in contrast.split("-"))
            v = values[:, k, a] - values[:, k, b]
            mean, sd = float(v.mean()), float(v.std(ddof=1))
            se = sd / n**0.5
            low, high = mean - cutoff * se, mean + cutoff * se
            results.append(
                {
                    "stage": stage,
                    "condition": key,
                    "contrast": contrast,
                    "mean": mean,
                    "sd": sd,
                    "se": se,
                    "low": low,
                    "high": high,
                    "verdict": "positive" if low > 0 else "negative" if high < 0 else "unclear",
                }
            )
    return results


def run_one(rep, *, stage):
    params, retries = fit_rep(stage, rep)
    path = archive(stage, rep)
    temp = path.with_suffix(f".{os.getpid()}.npz")
    np.savez(temp, **params)
    temp.replace(path)
    saved = load_weights(stage, rep)
    check_equal(params, saved)
    meta = {"rep": rep, "seed": seed_for(stage, rep), "sha256": sha(path), "retries": retries}
    return *evaluate(stage, rep, saved), meta


def read_stage(stage):
    folder = OUT / stage
    manifest = json.loads((folder / "manifest.json").read_text())
    require(
        manifest["stage"] == stage
        and manifest["inputs"] == inputs()
        and len(manifest["logs"]) == PLAN[stage]["draws"],
        "Changed study or missing draws",
    )
    files = ["results", "contrasts"] + (["trace"] if stage == "pilot" else [])
    require(all(sha(folder / (k + ".csv")) == manifest[k] for k in files), "Changed output ledger")
    with (folder / "results.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    contrasts = paired_contrasts(stage, rows)
    require(csv_bytes(contrasts) == (folder / "contrasts.csv").read_bytes(), "Contrast mismatch")
    return manifest, rows, contrasts


def run(stage, workers):
    require(stage in STAGES and 1 <= workers <= 10, "Invalid stage or worker count")
    locked = inputs()
    folder = OUT / stage
    n = PLAN[stage]["draws"]
    start = perf_counter()
    (folder / "weights").mkdir(parents=True, exist_ok=True)
    rows, trace, logs = [], [], []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for result, record, log in pool.map(partial(run_one, stage=stage), range(1, n + 1)):
            rows.extend(result)
            trace.extend(record)
            logs.append(log)
            if len(logs) % 50 == 0:
                print(
                    f"{stage} · {len(logs)}/{n} draws in {perf_counter() - start:.1f}s", flush=True
                )
    require(
        inputs() == locked
        and len(logs) == n
        and len(trace) == (n * len(CASES) * EXTRA if stage == "pilot" else 0),
        "Incomplete or altered study",
    )
    tables = {"results": rows, "contrasts": paired_contrasts(stage, rows)}
    if trace:
        tables["trace"] = trace
    manifest = {"inputs": locked, "stage": stage, "logs": logs}
    for name, table in tables.items():
        path = folder / (name + ".csv")
        path.write_bytes(csv_bytes(table))
        manifest[name] = sha(path)
    (folder / "manifest.json").write_text(
        json.dumps(manifest, sort_keys=True, allow_nan=False) + "\n"
    )
    print(f"Saved {len(rows):,} scores and {len(tables['contrasts'])} paired contrasts.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=STAGES)
    parser.add_argument("--workers", type=int, default=5)
    opts = parser.parse_args()
    run(opts.stage, opts.workers)
