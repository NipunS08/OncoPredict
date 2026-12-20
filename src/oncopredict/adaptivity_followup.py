"""One exploratory contrast with independent and selective censoring of equal marginal law."""

import argparse
import csv
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from .active_analysis import paired
from .adaptivity import (
    OUT,
    PLAN,
    POLICIES,
    ROOT,
    N,
    csv_bytes,
    features,
    fit_condition,
    inputs,
    make_pool,
    representation,
    require,
    sha,
    training_order,
    truth_scores,
)
from .synthetic import SPLITS

CASES = ("base", "independent", "selective")
PATH = OUT / "followup.csv"
MANIFEST = OUT / "followup.json"
OFFSET = 971700


def sources():
    paths = (Path(__file__), ROOT / "docs/adaptivity_followup.md", OUT / "manifest.json")
    return inputs() | {str(p.relative_to(ROOT)): sha(p) for p in paths}


def clocks(seed, base):
    """Only the middle arm introduces an independent normal from a new stream."""
    split_id = list(SPLITS).index("target_train")
    z = np.random.default_rng([seed, split_id, 20]).normal(size=len(base.censor))
    other = base.censor / (1 + np.exp(PLAN["selectivity"] * z))
    selective = make_pool("target_train", seed, "010")
    require(
        np.array_equal(base.truth, selective.truth) and np.array_equal(base.x, selective.x),
        "Shared features or event times changed",
    )
    return dict(zip(CASES, (base.censor, other, selective.censor), strict=True))


def draw(rep):
    seed = OFFSET + rep
    params, _ = representation(seed, False)
    order = training_order(seed)
    train = make_pool("target_train", seed, "000")
    z = features(params, train.x, "pca")
    rows, fits = [], []
    for name, censor in clocks(seed, train).items():
        retries = []
        time, event = np.minimum(train.truth, censor), train.truth <= censor
        fit = fit_condition(z, time, event, order, retries)
        if fits:
            require(np.array_equal(fits[0]["ids"][:2], fit["ids"][:2]), "Changed static order")
        fits.append(fit)
        rows.append(
            {
                "rep": rep,
                "seed": seed,
                "condition": name,
                "censor_mean": float(censor.mean()),
                "events": int(event.sum()),
                "retries": len(retries),
            }
        )
    # No test profiles enter until all three sets of coefficients have been fixed.
    test = make_pool("target_test", seed, "000")
    scores = np.vstack([f["coef"] for f in fits]) @ features(params, test.x, "pca").T
    cs = truth_scores(test.truth, scores).reshape(len(CASES), len(POLICIES))
    for row, values, fit in zip(rows, cs, fits, strict=True):
        for i, policy in enumerate(POLICIES):
            row[policy] = float(values[i])
            row[policy + "_failed"] = int(fit["failed"][i])
    return rows


def read_summary():
    expected = {"inputs": sources(), "results": sha(PATH)}
    require(json.loads(MANIFEST.read_text()) == expected, "Changed follow-up control")
    with PATH.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    require(
        [(int(r["rep"]), int(r["seed"]), r["condition"]) for r in rows]
        == [(i, OFFSET + i, k) for i in range(1, N + 1) for k in CASES],
        "Incomplete follow-up control",
    )

    def column(name):
        return np.array([float(r[name]) for r in rows]).reshape(N, len(CASES))

    effects = column("proposed") - column("static")
    fields = ("censor_mean", "events", *POLICIES)
    return {
        "cases": {
            k: {
                **{m: float(column(m)[:, j].mean()) for m in fields},
                "gain": float(effects[:, j].mean()),
                "failed": {p: int(column(p + "_failed")[:, j].sum()) for p in POLICIES},
            }
            for j, k in enumerate(CASES)
        },
        "contrast": paired(effects[:, 2] - effects[:, 1]),
        "retries": int(column("retries").sum()),
        "hash": sha(MANIFEST),
    }


def run(workers=5, verify=False):
    require(1 <= workers <= 10, "Choose 1 to 10 workers")
    locked = sources()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        raw = csv_bytes([r for block in pool.map(draw, range(1, N + 1)) for r in block])
    require(locked == sources(), "Changed control inputs")
    if verify:
        require(PATH.read_bytes() == raw, "Follow-up replay mismatch")
    else:
        PATH.write_bytes(raw)
        meta = {"inputs": locked, "results": sha(PATH)}
        MANIFEST.write_text(json.dumps(meta, indent=2, sort_keys=True) + "\n")
    print("Replayed" if verify else "Ran", N, "supplementary draws.", read_summary()["contrast"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    run(args.workers, args.verify)
