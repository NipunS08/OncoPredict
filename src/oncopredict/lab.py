"""Build a strictly aggregate, fully offline view of the frozen synthetic experiment."""

import argparse
import csv
import io
import json
import math
from itertools import product

from .blend_analysis import analyze
from .blend_stats import ACTIVE, CELLS, CHECKPOINTS, THRESHOLDS
from .decomposition import run as decomposition
from .pretraining import require
from .synthetic import ROOT

LAB = ROOT / "web/lab-data.js"
KEYS = ("condition", "noise", "rare")
IDENTIFIERS = {
    "curves": (*KEYS, "budget", "policy"),
    "groups": (*KEYS, "budget", "policy"),
    "paired": (*KEYS, "budget", "reference", "metric"),
    "contrasts": ("contrast",),
    "changes": (*KEYS, "budget"),
}
COMMON = {"condition", "noise", "rare", "budget"}
ALLOWED = {
    "changes": COMMON
    | {
        "draws",
        "comparisons",
        "different_sets",
        "mean_replaced",
        "mean",
        "positive_part",
        "negative_part",
        "mean_abs",
        "wins",
        "ties",
        "losses",
    },
    "curves": COMMON
    | {
        "policy",
        "truth",
        "observed",
        "mcse",
        "constant_fits",
        "fits",
        "events",
        "overlap_pooled",
        "same_set_pooled",
        "mean_alpha",
    },
    "groups": COMMON
    | {
        "policy",
        "rare_pool",
        "rare_paid",
        "rare_test",
        "available",
        "missed",
        "comparisons",
        "miss_rate",
        "rare_within",
        "common_within",
        "cross",
    },
    "paired": COMMON
    | {
        "reference",
        "metric",
        "mean",
        "sd",
        "se",
        "low",
        "high",
        "wins",
        "ties",
        "large_losses",
        "comparisons",
    },
    "contrasts": {"contrast", "threshold", "mean", "sd", "se", "low", "high", "verdict"},
}
ALL = ("all", "", "")
REFERENCES = ("random", "pooled", "individual", "static", "full")
METRICS = ("truth", "observed")


def keys(name):
    if name == "changes":
        return {(*cell, b) for cell in (ALL, *CELLS) for b in ACTIVE}
    if name == "contrasts":
        return {(key,) for key in THRESHOLDS}
    if name == "paired":
        return {
            (*cell, b, p, m)
            for cell, b, p, m in product((ALL, *CELLS), ACTIVE, REFERENCES, METRICS)
        }
    return {
        (*cell, *fit)
        for cell in (ALL, *CELLS)
        if name != "groups" or cell == ALL or cell[-1]
        for fit in CHECKPOINTS
    }


def validate(name, rows):
    """Reject unplanned identifiers, variables, duplicates and any free text."""
    expected = keys(name)
    for row in rows:
        require(set(row) == ALLOWED[name], "Unexpected column in lab export")
        key = tuple(row[k] for k in IDENTIFIERS[name])
        require(key in expected, "Unknown or duplicate lab key")
        expected.remove(key)
        for field, value in row.items():
            if field in IDENTIFIERS[name]:
                continue
            if field == "verdict":
                require(value in ("above", "below", "unclear"), "Unknown decision")
            elif value == "" and field in {
                "mean_alpha",
                "overlap_pooled",
                "same_set_pooled",
                "miss_rate",
            }:
                continue
            else:
                require(type(value) in (float, int) and math.isfinite(value), "Invalid lab number")
    require(not expected, "Incomplete lab grid")


def render(summary):
    export = {}
    for name, columns in ALLOWED.items():
        if name == "changes":
            # Only the numeric summaries needed by the interactive panel leave the ledger.
            rows = [{k: r[k] for k in columns} for r in decomposition(verify=True)]
            validate(name, rows)
            export[name] = rows
            continue
        rows = summary[name]
        validate(name, rows)
        # Never copy labels or identifiers from a CSV into executable JS.
        source = ROOT / f"reports/blend_{name}.csv"
        reader = csv.DictReader(io.StringIO(source.read_text()))
        require(
            set(reader.fieldnames) == columns and len(reader.fieldnames) == len(columns),
            "Lab source columns changed",
        )
        require(
            list(reader) == [{k: str(v) for k, v in row.items()} for row in rows],
            "Lab source drift",
        )
        export[name] = rows
    return (
        "window.ONCO_LAB = "
        + json.dumps(export, sort_keys=True, separators=(",", ":"), allow_nan=False)
        + ";\n"
    )


def run(verify=False):
    content = render(analyze())
    if verify:
        require(LAB.read_text() == content, "Stale lab export")
    else:
        LAB.write_text(content)
    print(
        "Verified" if verify else "Exported", sum(len(keys(k)) for k in ALLOWED), "aggregate rows."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    run(parser.parse_args().verify)
