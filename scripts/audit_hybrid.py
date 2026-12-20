"""Reconstruct Step 19 model selection and the paired comparisons from three CSVs."""

import csv
import math
from itertools import pairwise, product
from pathlib import Path
from statistics import fmean, stdev
from typing import NamedTuple

ROOT = Path(__file__).resolve().parents[1]
DEVELOPMENT = 100
EVALUATION = 400
SETTINGS = tuple(product(("base", "independent", "selective"), (0, 1), (0, 1)))
BUDGETS = (4, 7, 13, 25, 38, 50, 62)
NETWORKS = (
    "original",
    "strong",
    "narrow",
    "compact",
    "dropout",
    "early",
    "deep",
    "residual",
    "ensemble",
)
MODELS = ("cox", "balanced", *NETWORKS)
HEADER = [
    "rep",
    "seed",
    "condition",
    "noise",
    "rare",
    "budget",
    "events",
    "pairs",
    "anchors",
    "failed",
    "eligible",
    "epochs",
    *MODELS,
    *("observed_" + m for m in MODELS),
]
SUMMARY = ["contrast", "threshold", "mean", "sd", "se", "low", "high", "verdict"]
CRITICAL = 2.9075467244671152  # Student t, df 399, quantile 1 - 0.05 / (2 * 13)
TARGETS = {
    "primary": 0.005,
    "area": 0,
    "recovery": 0,
    "linear": 0,
    "penalty": 0,
    "width": 0,
    "compact": 0,
    "dropout": 0,
    "early": 0,
    "depth": 0,
    "skip": 0,
    "ensemble": 0,
    "full": -0.010,
}


def check(ok, detail):
    if not ok:
        raise ValueError(f"Step 19 audit failed for {detail}")


class Fit(NamedTuple):
    events: int
    pairs: int
    anchors: int
    truth: dict[str, float]


def read_fit(rows, rep, seed, setting, budget):
    key = (rep, seed, *setting, budget)
    row = next(rows, [])
    check(len(row) == len(HEADER) and row[:6] == list(map(str, key)), key)
    events, pairs, anchors, failed, eligible, epochs = map(int, row[6:12])
    # With distinct follow-up times, only the final record can be an event
    # with no later record. The k anchors have k different numbers of controls.
    check(
        0 <= anchors <= events <= budget and anchors < budget and events - anchors <= 1,
        f"{key} event counts",
    )
    check(
        anchors * (anchors + 1) // 2 <= pairs <= anchors * (2 * budget - anchors - 1) // 2,
        f"{key} pair count",
    )
    check(failed == int(events < 3 or not pairs), f"{key} support")
    check(eligible in (0, 1) and not (failed and eligible), f"{key} eligibility")
    if eligible:
        check(epochs in range(8, 49, 8), f"{key} stopping checkpoint")
    else:
        check(epochs == (0 if failed else 48), f"{key} fallback epochs")
    scores = dict(zip(HEADER[12:], map(float, row[12:]), strict=True))
    check(all(0 <= x <= 1 and (not failed or x == 0.5) for x in scores.values()), f"{key} scores")
    if not eligible:
        for prefix in ("", "observed_"):
            check(scores[prefix + "early"] == scores[prefix + "original"], f"{key} fallback scores")
    return Fit(events, pairs, anchors, {m: scores[m] for m in MODELS})


def read_draw(rows, rep, seed, budgets):
    cells = {}
    for setting in SETTINGS:
        followup, noise, rare = setting
        cell = cells[setting] = {b: read_fit(rows, rep, seed, setting, b) for b in budgets}
        for left, right in pairwise(budgets):
            a, b = cell[left], cell[right]
            added = math.comb(right, 2) - math.comb(left, 2)
            check(
                0 <= b.events - a.events <= right - left
                and 0 <= b.anchors - a.anchors <= b.pairs - a.pairs <= added,
                f"{seed} {setting} nested counts at {right}",
            )
        for budget, fit in cell.items():
            # Shorter follow-up on the same reviewed records can only remove
            # comparisons. Shared random starts and full review ignore feature noise.
            base = cells["base", noise, rare][budget]
            check(
                all(x <= y for x, y in zip(fit[:3], base[:3], strict=True)),
                f"{seed} {setting} {budget} shortened follow-up",
            )
            if budget in (4, 7, 13, 62):
                check(
                    fit[:3] == cells[followup, 0, rare][budget][:3],
                    f"{seed} {setting} {budget} shared support",
                )
    return cells.values()


def read_scores(path, count, offset, budgets):
    with path.open(newline="", encoding="utf-8") as stream:
        rows = csv.reader(stream, strict=True)
        check(next(rows, None) == HEADER, f"{path.name} header")
        for rep in range(1, count + 1):
            yield read_draw(rows, rep, offset + rep, budgets)
        check(next(rows, None) is None, f"{path.name} extra rows")


def select_model(path):
    # No evaluation scores enter selection. max keeps the first exact tie.
    draws = read_scores(path, DEVELOPMENT, 1031700, (38,))
    scores = [cell[38].truth for draw in draws for cell in draw]
    return max(NETWORKS, key=lambda name: fmean(r[name] for r in scores))


def differences(cell, selected):
    s = cell[38].truth
    curve = [(b, cell[b].truth[selected] - cell[b].truth["cox"]) for b in BUDGETS]
    integral = math.fsum((y + z) * (b - a) / 2 for (a, y), (b, z) in pairwise(curve))
    return {
        "primary": s[selected] - s["cox"],
        "area": integral / 58,
        "recovery": s[selected] - s["original"],
        "linear": s[selected] - s["balanced"],
        "penalty": s["strong"] - s["original"],
        "width": s["narrow"] - s["original"],
        "compact": s["compact"] - s["strong"],
        "dropout": s["dropout"] - s["original"],
        "early": s["early"] - s["original"],
        "depth": s["deep"] - s["compact"],
        "skip": s["residual"] - s["deep"],
        "ensemble": s["ensemble"] - s["strong"],
        "full": s[selected] - cell[62].truth["cox"],
    }


def evaluation(path, selected):
    samples = {name: [] for name in TARGETS}
    for draw in read_scores(path, EVALUATION, 1041700, BUDGETS):
        paired = [differences(cell, selected) for cell in draw]
        for name, values in samples.items():
            values.append(fmean(d[name] for d in paired))
    return samples


def check_summary(rows, samples):
    pending = dict(TARGETS)
    for row in rows:
        check(len(row) == len(SUMMARY), "malformed contrast")
        name = row[0]
        check(name in pending, f"unknown or repeated contrast {name}")
        target = pending.pop(name)
        values = samples[name]
        check(len(values) == EVALUATION, f"{name} draw count")
        mean, sd = fmean(values), stdev(values)
        se = sd / math.sqrt(EVALUATION)
        low, high = mean - CRITICAL * se, mean + CRITICAL * se
        for field, raw, expected in zip(
            SUMMARY[1:-1], row[1:-1], (target, mean, sd, se, low, high), strict=True
        ):
            check(math.isclose(float(raw), expected, rel_tol=0, abs_tol=1e-12), f"{name} {field}")
        verdict = "above" if low > target else "below" if high < target else "unclear"
        check(row[-1] == verdict, f"{name} decision")
    check(not pending, f"missing contrasts {list(pending)}")


def audit(root=ROOT):
    folder = root / "reports"
    selected = select_model(folder / "hybrid_development.csv")
    samples = evaluation(folder / "hybrid_results.csv", selected)
    with (folder / "hybrid_contrasts.csv").open(newline="", encoding="utf-8") as stream:
        rows = csv.reader(stream, strict=True)
        check(next(rows, None) == SUMMARY, "contrast header")
        check_summary(rows, samples)
    return selected


if __name__ == "__main__":
    winner = audit()
    print(
        f"Selected {winner} from 100 development draws. "
        "Checked 400 fresh evaluation draws and 13 simultaneous comparisons."
    )
