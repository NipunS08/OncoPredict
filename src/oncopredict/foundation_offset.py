"""Post hoc check on fresh simulated cohorts for a permutation-invariant offset."""

import argparse
import csv
import io
import json

import numpy as np

from . import benchmark as bench
from .cohort import ROOT, require
from .foundation import (
    COUNTS,
    SIM,
    generate,
    pathway_indices,
    save,
    signal_basis,
)
from .foundation_model import REPORTS, compress, prepare
from .foundation_sources import PLAN, digest
from .survival import concordance_counts, standardize, strict_pairs

OFFSET = REPORTS / "foundation_offset.csv"
GEOMETRY = REPORTS / "foundation_geometry.json"
PROTOCOL = ROOT / "docs/foundation_offset.md"
MODELS = ("rav", "shuffled", "centered_rav", "centered_shuffled", "mean")
COMPARISONS = (
    ("shuffled", "centered_shuffled"),
    ("rav", "centered_rav"),
    ("rav", "shuffled"),
    ("centered_rav", "centered_shuffled"),
    ("mean", "rav"),
)
COHORTS = range(50, 150)


def diagnostics(directions):
    """Squared cosines describe alignment of directions, not variance explained in patients."""
    signal = directions @ SIM["log_hazard"]
    vectors = np.column_stack([directions, signal])
    cosine_sq = np.square(vectors.sum(axis=0)) / (len(vectors) * np.square(vectors).sum(axis=0))
    return dict(
        zip(("first", "second", "risk_direction"), cosine_sq.round(9).tolist(), strict=True)
    )


def contrasts(x, weights, shuffled, check=False):
    mean = x.mean(axis=1, keepdims=True)
    result = {"mean": mean}
    offset = mean * weights.sum(axis=0)
    for key, loadings in (("rav", weights), ("shuffled", shuffled)):
        raw = x @ loadings
        residual = raw - offset
        if check:
            require(
                np.max(np.abs(residual - (x - mean) @ loadings)) < 1e-8,
                "Mean subtraction identity failed",
            )
        result[key] = raw
        result["centered_" + key] = residual
    return result


def score(index, raw, time, event):
    seeds = bench.SPEC["partitions"]
    seed = seeds[index % len(seeds)]
    totals = np.zeros((len(SIM["starts"]), len(MODELS), 5), dtype=np.int64)
    for fold, (train, test) in enumerate(bench.split_indices(event, seed)):
        pairs = strict_pairs(time[test], event[test])
        require(not np.intersect1d(train, test).size, "Overlap")
        features = {}
        for model, x in raw.items():
            features[model] = (
                standardize(x[train], x[test])
                if model == "mean"
                else compress(x[train], x[test], "rav")
            )
        n = (len(train) * 60 + 99) // 100
        for s, start in enumerate(SIM["starts"]):
            paid = bench.permutation(len(train), seed, start, fold)[:n]
            follow, status = time[train[paid]], event[train[paid]]
            for j, model in enumerate(MODELS):
                pred, reason = bench.predict_paid(
                    *features[model], follow, status, paid, bench.SPEC["ridge"]
                )
                require(
                    reason in ("", "under_three_events", "no_pair") and np.isfinite(pred).all(),
                    "Invalid offset prediction",
                )
                c, count = concordance_counts(pred, pairs)
                totals[s, j] += [int(2 * c), int(count), n, int(status.sum()), int(bool(reason))]
    require((totals[..., 1] > 0).all(), "No comparable pairs")
    for s, j in np.ndindex(totals.shape[:-1]):
        yield [index, seed, SIM["starts"][s], MODELS[j], *totals[s, j].tolist()]


def run(verify):
    require(
        digest(PROTOCOL) == "dd91ada6e75e6348511e0515c01a29a9cb1a6ac203bfda7e02a91a0839752a97"
        and digest(COUNTS) == "3925c8c8db7d7f4dcd02b1fcb2a4ae4c88b5d7afd8a201e0ec930b7112cb0ee5"
        and min(COHORTS) >= SIM["cohorts"],
        "Changed first run or diagnostic protocol",
    )
    design = prepare()
    w, idx = design.weights, design.indices
    shuffled = w[np.random.default_rng(PLAN["shuffle_seed"]).permutation(len(idx))]
    basis = signal_basis(len(design.symbols), idx, w, pathway_indices(design.symbols))
    geometry = {
        "post_hoc": True,
        "patient_scoring": False,
        "protocol_sha256": digest(PROTOCOL),
        "first_run_sha256": digest(COUNTS),
        "squared_cosine_with_constant": diagnostics(basis[idx, :2]),
    }
    buf = io.StringIO()
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(
        [
            "simulation",
            "partition",
            "start",
            "model",
            "twice_concordant",
            "comparable",
            "paid",
            "events",
            "failures",
        ]
    )
    for i in COHORTS:
        x, labels = generate(i, basis)
        raw = contrasts(x[:, idx], w, shuffled, check=(i == COHORTS.start))
        writer.writerows(score(i, raw, *labels["rav_signal"]))
    save(
        {
            OFFSET: buf.getvalue(),
            GEOMETRY: json.dumps(geometry, indent=2, sort_keys=True, allow_nan=False) + "\n",
        },
        verify,
    )
    print("Verified" if verify else "Saved", len(COHORTS), "new offset simulations")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    run(parser.parse_args().verify)
