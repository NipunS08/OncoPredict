"""Rebuild Step 20 estimates from aggregate pair counts, without loading any profiles."""

import argparse
import csv
import io
import json
from itertools import product

import numpy as np
from scipy.stats import t

from . import foundation as study
from . import foundation_offset as post
from .benchmark import AREA, BUDGET
from .cohort import require
from .foundation_model import REPORTS
from .foundation_sources import digest, verify_plan

CURVES = REPORTS / "foundation_curves.csv"
SUMMARY = REPORTS / "foundation_summary.csv"
CONTRASTS = REPORTS / "foundation_contrasts.csv"


def table(rows):
    output = io.StringIO()
    writer = csv.writer(output, lineterminator="\n")
    for row in rows:
        writer.writerow(f"{x:.10f}" if isinstance(x, float) else x for x in row)
    return output.getvalue()


def paired(a, b):
    diff = a - b
    n = len(diff)
    se = diff.std(ddof=1) / np.sqrt(n)
    radius = t.ppf(0.975, n - 1) * se
    return [
        n,
        float(a.mean()),
        float(b.mean()),
        float(diff.mean()),
        float(se),
        float(diff.mean() - radius),
        float(diff.mean() + radius),
    ]


def scores(rows, expected):
    sums = np.zeros((len(expected), 5))
    for i, key in enumerate(expected):
        row = next(rows, None)
        require(row and row[:-5] == list(map(str, key)), f"Incorrect result key {key}")
        sums[i] = list(map(int, row[-5:]))
    require(next(rows, None) is None, "Unexpected counts")
    c, n, paid, events, failed = sums.T
    require(
        np.all(
            (n > 0)
            & (c >= 0)
            & (c <= 2 * n)
            & (events >= 0)
            & (events <= paid)
            & (failed >= 0)
            & (failed <= 3)
        ),
        "Bad aggregate",
    )
    sums[:, 0] = c / (2 * n)
    return sums


def analyze():
    require(
        digest(study.COUNTS) == json.loads(post.GEOMETRY.read_text())["first_run_sha256"],
        "Changed simulation used to design offset analysis",
    )
    verify_plan()
    trials = range(study.SIM["cohorts"])
    starts = study.SIM["starts"]
    settings = study.SETTINGS
    policies = study.POLICIES
    models = study.MODELS
    first_keys = [
        (i, cond, 3101 + i % 10, s, p, m, b)
        for i, cond, s, p, m, b in product(trials, settings, starts, policies, models, BUDGET)
    ]
    with study.COUNTS.open() as f:
        rows = csv.reader(f)
        require(next(rows) == study.HEADER, "Unexpected header")
        raw = scores(rows, first_keys).reshape(
            len(trials), len(settings), len(starts), len(policies), len(models), len(BUDGET), 5
        )
    averages = raw.mean(axis=2)
    curves = [
        [
            "setting",
            "policy",
            "model",
            "budget",
            "concordance",
            "minus_hallmark",
            "mean_paid_per_fold",
            "mean_events_per_fold",
            "constant_rate",
        ]
    ]
    summary = [
        ["setting", "policy", "model", "weighted_c", "weighted_minus_hallmark", "c60", "c100"]
    ]
    contrasts = [
        [
            "stage",
            "setting",
            "model_a",
            "model_b",
            "cohorts",
            "c_a",
            "c_b",
            "delta",
            "mc_se",
            "low",
            "high",
        ]
    ]
    records = {}
    for i, j, k in np.ndindex(len(settings), len(policies), len(models)):
        key = (settings[i], policies[j], models[k])
        profile = averages[:, i, j, k]
        mean = profile.mean(axis=0)
        c = mean[:, 0]
        ref = averages[:, i, j, 0, :, 0].mean(axis=0)
        records[key] = c
        for b, budget in enumerate(BUDGET):
            curves.append([*key, budget, c[b], c[b] - ref[b], *(mean[b, 2:] / 3)])
        summary.append([*key, c @ AREA, (c - ref) @ AREA, c[4], c[6]])
        if policies[j] == "random" and models[k] != "rav":
            rav = averages[:, i, j, models.index("rav"), 4, 0]
            contrasts.append(
                ["initial", settings[i], "rav", models[k], *paired(rav, profile[:, 4, 0])]
            )
    second_keys = [
        (i, 3101 + i % 10, s, m) for i, s, m in product(post.COHORTS, starts, post.MODELS)
    ]
    with post.OFFSET.open() as f:
        rows = csv.reader(f)
        next(rows)
        values = scores(rows, second_keys).reshape(
            len(post.COHORTS), len(starts), len(post.MODELS), 5
        )
    by_model = dict(zip(post.MODELS, values[..., 0].mean(axis=1).T, strict=True))
    for a, b in post.COMPARISONS:
        contrasts.append(["offset", "rav_signal", a, b, *paired(by_model[a], by_model[b])])
    files = {CURVES: table(curves), SUMMARY: table(summary), CONTRASTS: table(contrasts)}
    return files, records, {k: v.mean() for k, v in by_model.items()}


def run(verify):
    from .foundation_figure import coverage, simulations

    files, curves, offset = analyze()
    with study.LOSSES.open() as f:
        losses = np.array(
            [[float(r["source_missing"]), float(r["common_missing"])] for r in csv.DictReader(f)]
        )
    files[REPORTS / "foundation_platform.svg"] = coverage(
        losses, json.loads(study.CHECKS.read_text())
    )
    files[REPORTS / "foundation_simulations.svg"] = simulations(curves, offset)
    study.save(files, verify)
    print(
        "Verified" if verify else "Wrote", "210 curve points, 17 paired contrasts and two figures"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    run(parser.parse_args().verify)
