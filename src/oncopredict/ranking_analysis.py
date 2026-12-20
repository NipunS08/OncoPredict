"""Check every paid subset and saved linear optimum. Aggregate by independent draw."""

import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.special import expit
from scipy.stats import t as student

from .active import csv_bytes, features
from .active_analysis import check_head
from .adaptivity import check_equal
from .blend import pool_for
from .pretraining import require, sha, training_order
from .ranking import OUT, acquire, archive, fit_rep, inputs, load_weights, score_bytes, subsets
from .ranking_stats import (
    CELLS,
    CHECKPOINTS,
    MODELS,
    N,
    decisions,
    differences,
    interval,
    read_arrays,
    seed_for,
)
from .synthetic import ROOT

REFITS = (1, 100, 200, 300, 400)
POINTWISE = float(student.ppf(0.975, N - 1))


def check_subset(x, t, d, ids, counts, beta, nets):
    """Rebuild pairs by sorted position and differentiate via risk scores."""
    order = ids[np.argsort(t[ids])]
    z = x[order]
    e = d[order]
    size = len(order)
    a = np.flatnonzero(e[:-1])
    controls = size - 1 - a
    total = int(controls.sum())
    failed = int(e.sum() < 3 or not total)
    require(np.array_equal(counts, [e.sum(), total, len(a), failed]), "Incorrect paid support")
    check_head(x, t, d, ids, beta[0], failed)
    if failed:
        require(not beta.any() and not nets.any(), "Nonconstant fallback weights")
        return
    for k in (1, 2):
        s = z @ beta[k]
        # Row r is an event anchor. Entries at or before that event contribute zero.
        terms = expit(s[None, :] - s[a, None]) * (np.arange(size)[None, :] > a[:, None])
        terms /= total if k == 1 else len(a) * controls[:, None]
        ds = terms.sum(axis=0)
        ds[a] -= terms.sum(axis=1)
        require(np.max(np.abs(z.T @ ds + beta[k])) < 1e-7, "Incorrect paid pairwise optimum")


def replay(log):
    rep = log["rep"]
    seed = seed_for(rep)
    params = load_weights(rep)
    order = training_order(seed)
    for j, cell in enumerate(CELLS):
        train = pool_for("target_train", seed, *cell)
        x = features(params, train.x, "pca")
        paths = acquire(x, train.time, train.event, order)
        require(np.array_equal(paths, params["paths"][j]), "Purchase replay changed")
        base = CELLS.index(("base", *cell[1:]))
        require(
            np.array_equal(paths[1], params["paths"][base, 1]), "Static path depends on outcomes"
        )
        for k, ids in enumerate(subsets(paths, order)):
            check_subset(
                x,
                train.time,
                train.event,
                ids,
                params["counts"][j, k],
                params["beta"][j, k],
                params["nets"][:, j, k],
            )
    if rep in REFITS:
        fitted, retries = fit_rep(rep)
        check_equal(fitted, params)
        require(retries == log["retries"], "Cox solver retry changed")
    return score_bytes(rep, params)


def summarize(values):
    """Pointwise Monte Carlo uncertainty based on draws, never pairs or cells."""
    draw = values.mean(axis=1)
    return float(draw.mean()), float(draw.std(ddof=1) / np.sqrt(N))


def tables(metrics, counts):
    curves = []
    paired = []
    for j in (None, *range(len(CELLS))):
        ix = slice(None) if j is None else slice(j, j + 1)
        condition, noise, rare = ("all", "", "") if j is None else CELLS[j]
        for k, (budget, policy) in enumerate(CHECKPOINTS):
            key = {
                "condition": condition,
                "noise": noise,
                "rare": rare,
                "budget": budget,
                "policy": policy,
            }
            events, pairs, anchors, failed = np.moveaxis(counts[:, ix, k, :], -1, 0)
            for m, model in enumerate(MODELS):
                scores = metrics[:, ix, k, m]
                truth, se = summarize(scores)
                observed, obs_se = summarize(metrics[:, ix, k, m + len(MODELS)])
                curves.append(
                    {
                        **key,
                        "model": model,
                        "truth": truth,
                        "mcse": se,
                        "observed": observed,
                        "observed_mcse": obs_se,
                        "events": float(events.mean()),
                        "pairs": float(pairs.mean()),
                        "anchors": float(anchors.mean()),
                        "constant_fits": int(failed.sum()),
                        "fits": int(failed.size),
                    }
                )
                if m == 0:
                    continue
                for endpoint, offset in (("truth", 0), ("observed", len(MODELS))):
                    diff = metrics[:, ix, k, m + offset] - metrics[:, ix, k, offset]
                    mean, se = summarize(diff)
                    paired.append(
                        {
                            **key,
                            "endpoint": endpoint,
                            "model": model,
                            "reference": "cox",
                            "mean": mean,
                            "se": se,
                            "low": mean - POINTWISE * se,
                            "high": mean + POINTWISE * se,
                            "wins": int((diff > 0).sum()),
                            "ties": int((diff == 0).sum()),
                            "losses": int((diff < 0).sum()),
                            "comparisons": int(diff.size),
                        }
                    )
    return curves, paired


def analyze(verify=False, workers=5):
    require(1 <= workers <= 10, "Choose 1 to 10 workers")
    manifest = OUT / "manifest.json"
    meta = json.loads(manifest.read_text())
    logs = meta["logs"]
    require(
        meta["inputs"] == inputs()
        and len(logs) == N
        and all(meta[name] == sha(OUT / (name + ".csv")) for name in ("results", "contrasts")),
        "Invalid Step 18 manifest",
    )
    for i, log in enumerate(logs, 1):
        require(
            log["rep"] == i and log["seed"] == seed_for(i) and log["sha256"] == sha(archive(i)),
            f"Invalid archive {i}",
        )
    path = OUT / "results.csv"
    if verify:
        with ProcessPoolExecutor(max_workers=workers) as pool, path.open("rb") as stream:
            for i, raw in enumerate(pool.map(replay, logs), 1):
                require(stream.read(len(raw)) == raw, f"Step 18 replay changed on draw {i}")
                if i % 50 == 0:
                    print(f"Verified {i}/{N} draws", flush=True)
            require(not stream.read(1), "Extra ranking results")
    metrics, counts = read_arrays(path)
    primary = [interval(name, v) for name, v in differences(metrics).items()]
    require(csv_bytes(primary) == (OUT / "contrasts.csv").read_bytes(), "Comparison replay changed")
    curves, paired = tables(metrics, counts)
    return {
        "curves": curves,
        "paired": paired,
        "contrasts": primary,
        "decisions": decisions(primary),
        "subsets": int(counts[..., 3].size),
        "constant": int(counts[..., 3].sum()),
        "retries": sum(len(log["retries"]) for log in logs),
        "hashes": {
            "manifest": sha(manifest),
            "analysis": sha(Path(__file__)),
            "audit": sha(ROOT / "scripts/audit_ranking.py"),
        },
    }
