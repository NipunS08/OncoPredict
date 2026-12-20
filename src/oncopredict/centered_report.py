"""Summarize Step 21 from aggregate pair counts, without regenerating any profile."""

import argparse
import csv
import io
import json
from itertools import product

import numpy as np
from scipy.stats import t

from .centered_design import (
    BUDGETS,
    COUNTS,
    DESIGN,
    LOCK,
    MODELS,
    PLAN,
    REPORTS,
    SHIFT,
    SHIFT_MODELS,
    SHUFFLES,
    SIZES,
    WORLDS,
    conditions,
)
from .cohort import require
from .foundation import save
from .foundation_sources import digest

CURVES = REPORTS / "centered_curves.csv"
SHIFTS = REPORTS / "centered_shifts.csv"
CONTRASTS = REPORTS / "centered_contrasts.csv"
FIGURE = REPORTS / "centered_curves.svg"
POLICIES = tuple(PLAN["policies"])
R = PLAN["cohorts"]
AT = BUDGETS.index(PLAN["comparison_budget"])
FULL = len(BUDGETS) - 1
SUMMARY_MODELS = (*MODELS, "shuffle")
SHIFT_CELLS = tuple((rho, level) for rho, levels in conditions() for level in levels)
CONTROLS = {"shuffle": "shuffle", "pca": "pca", "hallmark": "hallmark", "full": "rav"}


def table(rows):
    output = io.StringIO()
    writer = csv.writer(output, lineterminator="\n")
    for row in rows:
        writer.writerow(f"{x:.10f}" if isinstance(x, float) else x for x in row)
    return output.getvalue()


def load(path, keys, models, parse):
    """Read rows into dense arrays and reject any missing, repeated or extra cell."""
    width = 4 + len(models)
    index = {key: n for n, key in enumerate(product(range(R), *keys))}
    values = np.full((len(index), width), -1, dtype=np.int64)
    with path.open(newline="") as f:
        rows = csv.reader(f)
        header = next(rows)
        require(header[-width:] == ["paid", "events", "constant", "pairs", *models], path.name)
        seen = 0
        for row in rows:
            key = (int(row[0]), row[1], *parse(row[2:-width]))
            require(key in index and values[index[key], 0] < 0, f"Unexpected {key}")
            values[index[key]] = list(map(int, row[-width:]))
            seen += 1
    require(seen == len(index), f"Incomplete {path.name}")
    paid, events, constant, pairs = values[:, :4].T
    twice = values[:, 4:]
    require(
        np.all((pairs > 0) & (events >= 0) & (events <= paid) & (constant == (events < 3)))
        and np.all((twice >= 0) & (twice <= 2 * pairs[:, None])),
        f"Bad aggregate in {path.name}",
    )
    shape = (R, *map(len, keys))
    score = twice / (2.0 * pairs[:, None])
    shuffle = score[:, [models.index(s) for s in SHUFFLES]].mean(axis=1, keepdims=True)
    score = np.hstack([score, shuffle]).reshape(*shape, len(models) + 1)
    return values[:, :4].reshape(*shape, 4), score


def estimate(x):
    return float(x.mean()), float(x.std(ddof=1) / np.sqrt(len(x)))


def analyze():
    for path, expected in LOCK.items():
        require(digest(path) == expected, f"Changed Step 21 prerequisite {path.name}")
    design = json.loads(DESIGN.read_text())
    require(design["patient_scoring"] is design["external_scoring"] is False, "Simulation only")
    info, c = load(COUNTS, (WORLDS, POLICIES, BUDGETS), MODELS, lambda x: (x[0], int(x[1])))
    shift_info, s = load(
        SHIFT, (WORLDS, SHIFT_CELLS), SHIFT_MODELS, lambda x: ((float(x[0]), float(x[1])),)
    )
    require(np.array_equal(info[..., 0], np.broadcast_to(SIZES, info.shape[:-1])), "Budgets")
    random = POLICIES.index("random")
    # Fits at 38 random reviews define every shift row's support and test pairs.
    reference = info[:, :, random, AT, :]
    require(
        np.array_equal(shift_info, np.repeat(reference[:, :, None], len(SHIFT_CELLS), 2)),
        "Shift support",
    )

    curves = [["world", "policy", "model", "budget", "paid", "mean_events", "constant_rate"]]
    curves[0] += ["mean_c", "mc_se", "weighted_c"]
    weights = np.zeros(len(BUDGETS))
    weights[[BUDGETS.index(b) for b in (40, 60, 80)]] = 0.25, 0.5, 0.25
    lookup = {}
    for (w, world), (p, policy), (m, model) in product(
        enumerate(WORLDS), enumerate(POLICIES), enumerate(SUMMARY_MODELS)
    ):
        means = c[:, w, p, :, m].mean(axis=0)
        lookup[world, policy, model] = means
        for b, budget in enumerate(BUDGETS):
            curves.append(
                [
                    world,
                    policy,
                    model,
                    budget,
                    SIZES[b],
                    float(info[:, w, p, b, 1].mean()),
                    float(info[:, w, p, b, 2].mean()),
                    *estimate(c[:, w, p, b, m]),
                    float(weights @ means),
                ]
            )

    shifts = [["world", "train_rho", "test_rho", "model", "mean_c", "mc_se"]]
    raw = (*SHIFT_MODELS, "shuffle")
    for (w, world), (k, (train, test)) in product(enumerate(WORLDS), enumerate(SHIFT_CELLS)):
        cell = [world, f"{train:.1f}", f"{test:.1f}"]
        for m, model in enumerate(raw):
            shifts.append([*cell, model, *estimate(s[:, w, k, m])])
        for model in ("rav", "shuffle"):
            ref = c[:, w, random, AT, SUMMARY_MODELS.index(model)]
            shifts.append([*cell, f"centered_{model}", *estimate(ref)])

    critical = t.ppf(1 - PLAN["family_alpha"] / (2 * 4 * len(PLAN["decision_worlds"])), R - 1)
    contrasts = [["world", "control", "margin", "delta", "mc_se", "low", "high", "passed"]]
    rav = SUMMARY_MODELS.index("rav")
    decisions = {}
    for world in PLAN["decision_worlds"]:
        w = WORLDS.index(world)
        a = c[:, w, random, AT, rav]
        passes = []
        for control, model in CONTROLS.items():
            budget = FULL if control == "full" else AT
            delta, se = estimate(a - c[:, w, random, budget, SUMMARY_MODELS.index(model)])
            margin = float(PLAN["margins"][control])
            low, high = delta - critical * se, delta + critical * se
            passes.append(low > margin)
            contrasts.append([world, control, margin, delta, se, low, high, int(low > margin)])
        decisions[world] = all(passes)
    files = {CURVES: table(curves), SHIFTS: table(shifts), CONTRASTS: table(contrasts)}
    return files, lookup, decisions


def run(verify):
    from .centered_figure import curves

    files, lookup, decisions = analyze()
    files[FIGURE] = curves(lookup)
    save(files, verify)
    passed = sum(decisions.values())
    print(
        "Verified" if verify else "Wrote",
        f"616 curve points, 280 shift points, 8 contrasts and a figure. Qualified: {passed}/2",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    run(parser.parse_args().verify)
