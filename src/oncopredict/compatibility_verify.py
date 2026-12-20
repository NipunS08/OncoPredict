"""Offline replay for Step 3. Never load a target clinical or grouping file."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.stats import spearmanr

from .benchmark import BUDGET, SPEC, run
from .cohort import ROOT, load, require
from .compatibility import compare_orders, draw, hashes, orders
from .shared_genes import OUT, RULES, Reference, prepare

# Pin the materialized reference separately from the mutable run summary.
FROZEN_SHA = "38a982dd1533df6c2570145d2c3855cc5f0fde11e29b63eed93140bb0bbb2cfd"
QUANTITIES = (
    "original_gain",
    "original_full",
    "common_gain",
    "common_full",
    "delta_gain",
    "delta_full",
)


def verify_draws(rows, summary, events, prior=None):
    """Check paired sampling indices, valid ranges, differences and all six intervals."""
    n = len(rows)
    require(n == summary["attempts"] and n > 0, "Wrong draw count")
    valid = []
    for i, r in enumerate(rows):
        if r is None:
            continue
        rng = np.random.default_rng([SPEC["bootstrap_seed"], i])
        ids = np.unique(rng.integers(len(events), size=len(events)))
        require(
            r["draw"] == i and r["distinct"] == len(ids) and r["events"] == int(events[ids].sum()),
            "Patient draw mismatch",
        )
        for key in ("gain", "full"):
            a, b = r["original_" + key], r["common_" + key]
            lower = 0 if key == "full" else -1
            require(lower <= a <= 1 and lower <= b <= 1, "Out-of-bounds estimate")
            require(abs(b - a - r["delta_" + key]) <= 1e-12, "Incorrect paired difference")
        if prior is not None and i < len(prior):
            require(
                prior[i][:2] == [r["distinct"], r["events"]]
                and np.isclose(prior[i][2], r["original_gain"], rtol=0, atol=1e-12),
                "Prior bootstrap mismatch",
            )
        valid.append(r)
    require(len(valid) == summary["valid"] > 0, "Wrong valid draw count")
    require(
        np.mean([r["distinct"] for r in valid]) == summary["mean_distinct"],
        "Incorrect mean distinct sample size",
    )
    require(set(summary["intervals"]) == set(QUANTITIES), "Missing interval")
    for key in QUANTITIES:
        limits = np.percentile([r[key] for r in valid], [2.5, 97.5])
        require(
            np.allclose(limits, summary["intervals"][key], atol=1e-12, rtol=0),
            f"Incorrect {key} limits",
        )


def verify():
    study = json.loads((OUT / "study.json").read_text())
    bootstrap = study.pop("bootstrap")
    require(study == json.loads((OUT / "points.json").read_text()), "Mixed study outputs")
    require(study["hashes"] == hashes() and study["version"] == RULES["version"], "Stale study")
    require(
        study["target_predictions"] == 0 and study["budgets"] == BUDGET.tolist(),
        "Unapproved design",
    )
    restored = Reference.decode((OUT / "reference.json").read_text(), FROZEN_SHA)
    features, reference, diagnostics = prepare()
    require(restored == reference, "Reference changed")
    for key in diagnostics:
        require(diagnostics[key] == study[key], f"Changed {key}")
    data = load()
    require(
        len(data.event) == study["source_n"] and data.event.sum() == study["source_events"],
        "Source cohort mismatch",
    )
    require(np.array_equal(features["original"], data.features[:, :2]), "Source features changed")
    require(features.keys() == study["results"].keys(), "Missing or extra experiment")
    baseline = orders(OUT / "original.jsonl")
    with TemporaryDirectory(dir=OUT) as directory:
        for label, x in features.items():
            path = Path(directory) / f"{label}.jsonl"
            replay = run(
                x,
                data.time,
                data.event,
                np.zeros(len(x)),
                ("random", "coverage"),
                SPEC["partitions"],
                SPEC["starts"],
                SPEC["ridge"],
                save=path,
            )
            require(path.read_bytes() == (OUT / path.name).read_bytes(), f"Changed {label} ledger")
            replay["orders"] = compare_orders(baseline, orders(path))
            replay["feature_rho"] = [
                float(spearmanr(a, b).statistic) for a, b in zip(features["original"].T, x.T)
            ]
            require(replay == study["results"][label], f"Changed {label} summary")
    print(f"Reproduced {len(features)} ledgers with {len(baseline)} trajectories each.")
    rows = json.loads((OUT / "bootstrap.json").read_text())
    require(len(rows) == RULES["bootstrap_draws"], "Incomplete bootstrap")
    original = ROOT / "runs/draws.json"
    prior = json.loads(original.read_text())["bootstrap"] if original.is_file() else None
    verify_draws(rows, bootstrap, data.event, prior)
    # Refit a deterministic sample here. A fresh 'make compatibility' refits all draws.
    for i in sorted({0, len(rows) // 2, len(rows) - 1}):
        actual = draw((i, features["original"], features["common"], data.time, data.event))
        require(actual == rows[i], f"Could not replay draw {i}")
    print(
        f"Checked {len(rows)} draw records and six intervals. Refit first, middle and last draws."
    )


if __name__ == "__main__":
    verify()
