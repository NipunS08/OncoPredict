"""One fixed exploratory extension of the 42-person enrichment simulation."""

import argparse
import csv
import json
from itertools import product
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from . import budget_simulation as study
from .cohort import ROOT, require

FIRST = 200
TOTAL = 400
N = 42
SCENARIO = next(s for s in study.SCENARIOS if s.name == "enrichment")
CELLS = tuple(product(study.populations(SCENARIO.name), repeat=2))
CONTRASTS = (
    *((p, "full") for p in study.POLICIES),
    *((p, "random") for p in study.POLICIES[1:]),
    ("order", "coverage"),
)
LABELS = {
    "random": "Random",
    "coverage": "Coverage",
    "diversity": "Farthest first",
    "order": "Order",
    "full": "Full",
}
CSV = study.OUT / "precision.csv"
SUMMARY = study.OUT / "precision.json"
PAGE = ROOT / "reports/BUDGET_PRECISION.md"


def original():
    rows, previously = study.summary_from_csv(study.OUT / "simulation.csv")
    require(
        previously == json.loads((study.OUT / "simulation.json").read_text()),
        "Original simulation or inputs changed",
    )
    require(study.REPS == FIRST and study.TEST_SIZE == 2000, "Unexpected study design")
    return [r for r in rows if r["scenario"] == SCENARIO.name and r["n"] == N], previously


def job(rate, i):
    return SCENARIO, rate, N, i, study.TEST_SIZE


def generate(rate):
    """Save new draw rows separately. No intermediate results determine run length."""
    rows = []
    for rep in range(FIRST, TOTAL):
        rows.extend(study.trial(job(rate, rep)))
    with CSV.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def check(rows, start, stop, rate):
    require(len(rows) == 4 * (stop - start), "Missing draws")
    for i in range(start, stop):
        begin = 4 * (i - start)
        block = rows[begin : begin + 4]
        require([(r["train"], r["test"]) for r in block] == list(CELLS), "Bad pairing")
        for row in block:
            require(
                (row["n"], row["scenario"], row["rep"], row["rate"]) == (N, SCENARIO.name, i, rate),
                "Wrong stream or calibration",
            )
            require(
                0 <= row["train_events"] <= N and 0 < row["test_events"] <= study.TEST_SIZE,
                "Bad event count",
            )
            require(0 <= row["fallback_reviews"] <= 17, "Fallback outside budget")
            for p in (*study.POLICIES, "full"):
                count = row["train_events"] if p == "full" else row[p + "_events"]
                require(
                    max(0, row["train_events"] - 16)
                    <= count
                    <= min(row["train_events"], N if p == "full" else 26),
                    "Inconsistent review counts",
                )
                failed = row[p + "_failed"]
                require(failed in (0, 1) and (failed or count >= 3), "Bad fit flag")
                require(0 <= row[p] <= 1 and (not failed or row[p] == 0.5), "Invalid C")
        for left, right in ((0, 1), (2, 3)):
            for k in (
                "train_events",
                "full_failed",
                "fallback_reviews",
                *(p + s for p in study.POLICIES for s in ("_failed", "_events")),
            ):
                require(block[left][k] == block[right][k], "Training pool changed")
        for left, right in ((0, 2), (1, 3)):
            require(block[left]["test_events"] == block[right]["test_events"], "Test pool changed")


def summarize(rows):
    """All pairwise comparisons stay within one draw and one training/test combination."""
    cells = []
    errors = []
    for tr, te in CELLS:
        selected = [r for r in rows if (r["train"], r["test"]) == (tr, te)]
        require(len(selected) >= 2, "Too few paired draws")
        scores = {k: np.array([r[k] for r in selected]) for k in (*study.POLICIES, "full")}
        contrasts = {}
        for first, second in CONTRASTS:
            estimate = study.estimate(scores[first] - scores[second])
            contrasts[f"{first}_minus_{second}"] = estimate
            errors.append(estimate["mcse"])
        cells.append(
            {
                "train": tr,
                "test": te,
                "full": study.estimate(scores["full"]),
                "contrasts": contrasts,
            }
        )
    return {
        "draws": len(rows) // 4,
        "settings": cells,
        "max_mcse": max(errors),
        "above_target": sum(se > study.TARGET_SE for se in errors),
        "contrasts": len(errors),
    }


def previous_contrast(s, first, second):
    if second == "coverage":
        return s["order_minus_coverage"]
    return s["policies"][first][f"vs_{second}"]


def analyse(initial, previously, extra, rate):
    check(initial, 0, FIRST, rate)
    check(extra, FIRST, TOTAL, rate)
    before = summarize(initial)
    after = summarize(initial + extra)
    unchanged = []
    for s in previously["settings"]:
        if s["scenario"] == SCENARIO.name and s["n"] == N:
            prior = before["settings"][CELLS.index((s["train"], s["test"]))]
            for a, b in CONTRASTS:
                require(
                    prior["contrasts"][f"{a}_minus_{b}"] == previous_contrast(s, a, b),
                    "Original estimates disagree",
                )
        else:
            unchanged.extend(previous_contrast(s, a, b)["mcse"] for a, b in CONTRASTS)
    return {
        "scenario": SCENARIO.name,
        "n": N,
        "seed": study.SEED,
        "stream": 4,
        "extra_draws": TOTAL - FIRST,
        "mcse_target": study.TARGET_SE,
        "before": before,
        "combined": after,
        "all_contrasts": len(unchanged) + after["contrasts"],
        "all_max_mcse": max(max(unchanged), after["max_mcse"]),
        "all_above_target": sum(v > study.TARGET_SE for v in unchanged) + after["above_target"],
        "hashes": {
            **study.hashes(),
            str(Path(__file__).relative_to(ROOT)): study.sha(Path(__file__)),
            "runs/budget/simulation.csv": study.sha(study.OUT / "simulation.csv"),
            "runs/budget/simulation.json": study.sha(study.OUT / "simulation.json"),
            "runs/budget/precision.csv": study.sha(CSV),
        },
    }


def report(result):
    before, after = result["before"], result["combined"]
    lines = [
        "# Precision check for the 42-person enrichment simulation",
        "",
        "**Exploratory extension.** [Original simulation](BUDGET_SIMULATION.md) · [Development study](BUDGET.md) · [Original protocol](../docs/budget_protocol.md)",
        "",
        f"The largest Monte Carlo standard error (MCSE) among these 32 paired contrasts changed from **{before['max_mcse']:.6f}** to **{after['max_mcse']:.6f}**. The count exceeding {study.TARGET_SE} changed from **{before['above_target']}** to **{after['above_target']}**.",
        "",
        "We chose this setting after the original precision check. All four estimates exceeding the target used the underlying source population for both training and testing. We then fixed one additional block of 200 draws for all four combinations of training and test populations. We did not tune on point estimates, stop early or add further blocks based on the updated results.",
        "",
        "Each draw uses two independently sampled training pools of 42 and two independent test cohorts of 2,000. The source targets 70% censoring. The selected population preferentially includes events. The same two test cohorts score both training pools. Initial random reviews, model settings, fallback rules and test subjects remain paired across methods. Each partial policy buys 26 records including the shared first nine. Full review buys 42.",
        "",
        "## Change in paired estimates",
        "",
        "Higher concordance favors the first method in each difference. All policies except full use the 60% checkpoint. MCSE is the sample SD of paired differences divided by the square root of the draw count. The first 200 draws are part of the combined 400. The two columns therefore share data, as do comparisons using the same training or test cohort.",
        "",
    ]
    for old, new in zip(before["settings"], after["settings"]):
        lines.extend(
            [
                f"### {old['train'].capitalize()} training → {old['test']} test",
                "",
                f"Mean full-review C changed from {old['full']['mean']:.5f} to {new['full']['mean']:.5f}.",
                "",
                "| Contrast | Mean, 200 | MCSE, 200 | Mean, 400 | MCSE, 400 |",
                "|---|---:|---:|---:|---:|",
            ]
        )
        for a, b in CONTRASTS:
            key = f"{a}_minus_{b}"
            u, v = old["contrasts"][key], new["contrasts"][key]
            lines.append(
                f"| {LABELS[a]} − {LABELS[b]} | {u['mean']:+.5f} | {u['mcse']:.6f} | {v['mean']:+.5f} | {v['mcse']:.6f} |"
            )
        lines.append("")
    lines.extend(
        [
            "## Scope and reproduction",
            "",
            f"Taking the 32 combined estimates here together with the 128 unchanged original estimates gives a maximum MCSE of {result['all_max_mcse']:.6f}. In this mixed-size summary, {result['all_above_target']} of {result['all_contrasts']} contrasts exceed the precision target. The original analysis remains unchanged. Greater simulation precision only narrows error about the chosen generators. It cannot strengthen clinical evidence or establish a review saving.",
            "",
            f"The [original rows](../runs/budget/simulation.csv) use replicate indices 0–199. The [additional rows](../runs/budget/precision.csv) continue the same seed {study.SEED}, stream family 4, scenario and pool size with indices 200–399. See the [summary and hashes](../runs/budget/precision.json). Run `PYTHONPATH=src .venv/bin/python -m oncopredict.budget_precision` with the original simulation outputs in place. Append `--verify` to check the tables and repeat the first and last added draws offline.",
            "",
        ]
    )
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    with threadpool_limits(limits=1):
        initial, previous = original()
        rate = study.calibrate(SCENARIO)
        if not args.verify:
            generate(rate)
        extra = study.read_csv(CSV)
        result = analyse(initial, previous, extra, rate)
        page = report(result)
        if args.verify:
            require(result == json.loads(SUMMARY.read_text()), "Precision summary mismatch")
            require(page == PAGE.read_text(), "Precision table mismatch")
            for i in (FIRST, TOTAL - 1):
                require(
                    [r for r in extra if r["rep"] == i] == study.trial(job(rate, i)),
                    "Refit mismatch",
                )
            print("Verified 800 additional rows, 32 paired contrasts and two refits.")
        else:
            SUMMARY.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
            PAGE.write_text(page)
            print(page.splitlines()[4])


if __name__ == "__main__":
    main()
