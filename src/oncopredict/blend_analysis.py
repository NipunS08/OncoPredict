"""Verify frozen Step 15 inputs and fits, then summarize paired and subgroup diagnostics."""

import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.stats import t as student

from .active import csv_bytes
from .adaptivity import check_equal
from .blend import (
    OUT,
    STEPS,
    archive,
    fit_rep,
    inputs,
    load_weights,
    score_bytes,
)
from .blend_stats import (
    ACTIVE,
    CELLS,
    CHECKPOINTS,
    PARTS,
    PLAN,
    POLICIES,
    N,
    column,
    contrasts,
    decisions,
    read_arrays,
    seed_for,
)
from .pretraining import require, sha

REFITS = (1, 200, 400, 600, 800)
GROUP = [j for j, c in enumerate(CELLS) if c[-1]]
POINTWISE = float(student.ppf(0.975, N - 1))


def cell_id(cell):
    if cell is None:
        return {"condition": "all", "noise": "", "rare": ""}
    return dict(zip(("condition", "noise", "rare"), CELLS[cell], strict=True))


def descriptive(diff):
    """Unadjusted interval for draw means. Descriptive loss rates use individual cells."""
    require(diff.ndim == 2 and len(diff) == N and np.isfinite(diff).all(), "Broken pairing")
    draw = diff.mean(axis=1)
    mean = float(draw.mean())
    sd = float(draw.std(ddof=1))
    se = sd / N**0.5
    return {
        "mean": mean,
        "sd": sd,
        "se": se,
        "low": mean - POINTWISE * se,
        "high": mean + POINTWISE * se,
        "wins": int((diff > 0).sum()),
        "ties": int((diff == 0).sum()),
        "large_losses": int((diff < -PLAN["large_loss"]).sum()),
        "comparisons": int(diff.size),
    }


def checkpoints(arrays):
    """Report each fit once. The all row weights each condition equally within draw."""
    summary = []
    for cell in (None, *range(len(CELLS))):
        ix = slice(None) if cell is None else slice(cell, cell + 1)
        for k, (b, p) in enumerate(CHECKPOINTS):
            score = arrays["truth"][:, ix, k]
            by_draw = score.mean(axis=1)
            overlap = arrays["overlap_pooled"][:, ix, k]
            summary.append(
                {
                    **cell_id(cell),
                    "budget": b,
                    "policy": p,
                    "truth": float(by_draw.mean()),
                    "mcse": float(by_draw.std(ddof=1) / N**0.5),
                    "observed": float(arrays["observed"][:, ix, k].mean()),
                    "events": float(arrays["events"][:, ix, k].mean()),
                    "constant_fits": int(arrays["failed"][:, ix, k].sum()),
                    "fits": int(score.size),
                    "overlap_pooled": float(overlap.mean()) if b in ACTIVE else "",
                    "same_set_pooled": int((overlap == b - PLAN["prefix"]).sum())
                    if b in ACTIVE
                    else "",
                    "mean_alpha": float(arrays["mean_alpha"][:, ix, k].mean())
                    if p == "blend"
                    else "",
                }
            )
    return summary


def paired_tables(arrays):
    rows = []
    for cell in (None, *range(len(CELLS))):
        ix = slice(None) if cell is None else slice(cell, cell + 1)
        for b in ACTIVE:
            for p in ("pooled", "static", "individual", "random", "full"):
                a = column(b, "blend")
                r = column(62 if p == "full" else b, p)
                for metric in ("truth", "observed"):
                    values = arrays[metric]
                    diff = values[:, ix, a] - values[:, ix, r]
                    rows.append(
                        {
                            **cell_id(cell),
                            "budget": b,
                            "reference": p,
                            "metric": metric,
                            **descriptive(diff),
                        }
                    )
    return rows


def group_tables(arrays):
    rows = []
    for cell in (None, *GROUP):
        ix = GROUP if cell is None else [cell]
        for k, (b, p) in enumerate(CHECKPOINTS):
            present = arrays["rare_pool"][:, ix, k] > 0
            paid = arrays["rare_paid"][:, ix, k]
            test = arrays["rare_test"][:, ix, k]
            misses = int((present & (paid == 0)).sum())
            count = int(present.sum())
            rows.append(
                {
                    **cell_id(cell),
                    "budget": b,
                    "policy": p,
                    "rare_pool": float(arrays["rare_pool"][:, ix, k].mean()),
                    "rare_paid": float(paid.mean()),
                    "rare_test": float(test.mean()),
                    "available": count,
                    "missed": misses,
                    "comparisons": int(present.size),
                    "miss_rate": misses / count if count else "",
                    **{field: float(arrays[field][:, ix, k].mean()) for field in PARTS},
                }
            )
    return rows


def check_consistency(arrays):
    """Cross-validate all partitions and nested counts without relying on draw averages."""
    for name in ("rare_pool", "rare_test"):
        size = arrays[name]
        require(
            np.all(size[:, ::2, :] == 0) and np.all(size[:, 1::2, :] == size[:, 1:2, :1]),
            "Group composition changed with review",
        )
    k = arrays["rare_test"][:, GROUP, :]
    n = PLAN["test"]
    m = n - k
    require(np.all((k >= 2) & (m >= 2)), "Unscorable subgroup")
    rebuilt = (
        arrays["rare_within"][:, GROUP, :] * k * (k - 1)
        + arrays["common_within"][:, GROUP, :] * m * (m - 1)
        + 2 * arrays["cross"][:, GROUP, :] * m * k
    ) / (n * (n - 1))
    require(
        np.allclose(rebuilt, arrays["truth"][:, GROUP, :], atol=1e-12, rtol=0),
        "Subgroup scores disagree with complete-time concordance",
    )
    for p in POLICIES:
        budgets = PLAN["budgets"]
        columns = [column(b, p) for b in budgets]
        for field in ("events", "rare_paid"):
            diff = np.diff(arrays[field][:, :, columns], axis=2)
            require(np.all((diff >= 0) & (diff <= np.diff(budgets))), "Non-nested review counts")
        for b in ACTIVE:
            j = column(b, p)
            same = arrays["overlap_pooled"][:, :, j] == b - PLAN["prefix"]
            ref = column(b, "pooled")
            for field in ("truth", "observed", "events", "rare_paid"):
                x = arrays[field]
                require(np.all(x[:, :, j][same] == x[:, :, ref][same]), "Identical sets disagree")


def replay(log):
    i = log["rep"]
    params = load_weights(i)
    if i in REFITS:
        fitted, retries = fit_rep(i)
        check_equal(fitted, params)
        require(retries == log["retries"], "Solver replay changed")
    return score_bytes(i, params, verify=True)


def analyze(verify=False, workers=5):
    require(1 <= workers <= 10, "Choose 1 to 10 workers")
    manifest = OUT / "manifest.json"
    meta = json.loads(manifest.read_text())
    logs = meta["logs"]
    require(
        meta["inputs"] == inputs()
        and len(logs) == N
        and all(meta[name] == sha(OUT / (name + ".csv")) for name in ("results", "contrasts")),
        "Invalid validation manifest",
    )
    for i, rec in enumerate(logs, 1):
        require(
            rec["rep"] == i and rec["seed"] == seed_for(i) and rec["sha256"] == sha(archive(i)),
            "Invalid saved draw",
        )
    path = OUT / "results.csv"
    if verify:
        with ProcessPoolExecutor(max_workers=workers) as pool, path.open("rb") as stream:
            for i, raw in enumerate(pool.map(replay, logs), 1):
                require(stream.read(len(raw)) == raw, f"Score replay differs on draw {i}")
            require(not stream.read(1), "Unexpected extra scores")
    arrays = read_arrays(path)
    check_consistency(arrays)
    primary = contrasts(arrays)
    require(
        csv_bytes(primary) == (OUT / "contrasts.csv").read_bytes(), "Primary comparison changed"
    )
    last = [column(50, p) for p in POLICIES]
    return {
        "contrasts": primary,
        "decisions": decisions(primary),
        "curves": checkpoints(arrays),
        "paired": paired_tables(arrays),
        "groups": group_tables(arrays),
        "constant": int(arrays["failed"].sum()),
        "rows": int(arrays["truth"].size),
        "retries": sum(len(rec["retries"]) for rec in logs),
        "fallback": int(arrays["fallback"][:, :, last].sum()),
        "blend_steps": STEPS * len(CELLS) * N,
        "hashes": {"manifest": sha(manifest), "analysis": sha(Path(__file__))},
    }
