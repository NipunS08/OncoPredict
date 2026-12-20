"""Present the synthetic precision grid, retaining every tested sample size."""

from .validation_size import ARMS, DELTA_GOALS, POOLS, REPS, SIZES

LABELS = {"matched": "Matched follow-up", "shorter": "Shorter follow-up"}


def range_text(values, percent=False):
    fmt = ".1%" if percent else "d"
    return f"{values[0]:{fmt}}–{values[1]:{fmt}}"


def size_text(info, goal="0.020"):
    n = info["thresholds"][goal]["n"]
    if n is None:
        return "no tested size"
    row = next(x for x in info["grid"] if x["n"] == n)
    return f"{n:,} test participants (mean {row['mean_events']:.1f} events)"


def report(data):
    results = data["summary"]
    lines = [
        "# Step 7 · Planning the size of an independent test cohort",
        "",
        "**Synthetic precision experiment · 14 December 2026 · No real participants scored**",
        "",
        "[Step 7 conclusions](STATISTICAL_VALIDATION.md) · [Design and seeds](../docs/validation_size_protocol.md) · [Population calculation](../docs/rehearsal_math.md) · [Code](../src/oncopredict/validation_size.py) · [External data gaps](VALIDATION_READINESS.md)",
        "",
        "How large would a new test sample need to be to measure a *fixed* model comparison accurately? We looked for the first tested size where at least 95% of evaluations met both error goals and every larger tested size also passed.",
        "",
        f"- **Matched follow-up** — {size_text(results['matched'])}.",
        f"- **Shorter follow-up** — {size_text(results['shorter'])}.",
        "",
        "Treat these as examples for designing a simulation with an eventual partner cohort. The results cannot prescribe a real recruitment target, establish a benefit from fewer reviews or determine the number needed to train a new model.",
        "",
        "## What counts as an accurate estimate?",
        "",
        "Imagine we know exactly how well two frozen models rank an unlimited stream of comparable test pairs. How often will a finite test sample reproduce both the full model's performance and the difference between the models?",
        "",
        "1. Estimate full-review concordance within **0.050** of its population value.",
        "2. Estimate the change from using coverage at 60% review instead of full review within **0.020** of its population value.",
        "",
        "For example, if the true change is −0.040, an estimate of −0.039 is very precise. It still indicates a loss. The tolerance here concerns error in the estimate. It says nothing about whether that loss is acceptable. The 95% goal measures how often simulated errors stay within both bounds. It is distinct from confidence interval coverage, statistical power and a clinical decision threshold.",
        "",
        f"We generated **{POOLS} independent training pools of 62**, each with its own fitted models. The coverage strategy reviewed 38 records per start. Full review used all 62. We averaged the five separately scored coverage starts and compared with the same full model. Training used simulated correlated features and heavy censoring. For each frozen set we drew {REPS} fresh test cohorts, giving {POOLS * REPS:,} evaluations per row. Each test cohort supplies nested prefixes across sizes. Both observation settings share the same event clocks, profiles and underlying censor clocks. Rows therefore share information.",
        "",
        "## Precision at each test size",
        "",
        "The event range spans the 5th through 95th percentiles of recorded events. The two error columns are the 95th percentiles of absolute errors among scorable evaluations. The joint pass rate includes all attempts. The final column shows the 5th through 95th percentiles of the pass rates across training pools. Those rates also reflect test simulation noise.",
        "",
    ]
    for arm in ARMS:
        info = results[arm]
        last = info["grid"][-1]
        event_rate = last["mean_events"] / last["n"]
        lines.extend(
            [
                f"### {LABELS[arm]}",
                "",
                f"The independent censoring rate was {data['censor_rates'][arm]:.4f}. On the largest test cohorts, {event_rate:.1%} of participants had a recorded event on average.",
                "",
                "| Test N | Mean events | Event range | Full C error | Difference error | Joint pass rate | MC SE in percentage points | By training pool |",
                "|---:|---:|---:|---:|---:|---:|---:|---:|",
            ]
        )
        for r in info["grid"]:
            goal = r["success"]["0.020"]
            lines.append(
                f"| {r['n']:,} | {r['mean_events']:.1f} | {range_text(r['event_range'])} | {r['p95_full_error']:.4f} | {r['p95_difference_error']:.4f} | {goal['fraction']:.2%} | {100 * goal['mcse']:.2f} | {range_text(goal['pool_spread'], True)} |"
            )
        deleted = info["thresholds"]["0.020"]["leave_one_out"]
        counts = [
            f"{deleted[str(n)]} of {POOLS} checks selected {n:,} participants"
            for n in SIZES
            if str(n) in deleted
        ]
        if "none" in deleted:
            counts.append(f"{deleted['none']} of {POOLS} checks had no passing size")
        unscorable = sum(r["unscorable"] for r in info["grid"])
        lines.extend(
            [
                "",
                f"After omitting one training pool at a time, {', '.join(counts)}. Unscorable evaluations across the grid totaled {unscorable:,}.",
                "",
            ]
        )
    lines.extend(
        [
            "Each Monte Carlo standard error uses the SD of the training-pool rates divided by the square root of the number of pools. Counting the repeated test cohorts as fully independent would miss their shared fitted models. Zero observed variation at a boundary cannot guarantee certainty. A small gap around 95% may be simulation noise. The grid doubles in size, so a passing size is a planning scenario, never an exact minimum.",
            "",
            "## How strongly does the answer depend on the error goal?",
            "",
            "Hold the full-model error goal at 0.050. Reapply the sustained 95% criterion to all three difference tolerances.",
            "",
            "| Maximum absolute difference error | Matched follow-up | Shorter follow-up |",
            "|---:|---|---|",
        ]
    )
    for tolerance in DELTA_GOALS:
        goal = f"{tolerance:.3f}"
        lines.append(
            f"| {goal} | {size_text(results['matched'], goal)} | {size_text(results['shorter'], goal)} |"
        )
    lines.extend(
        [
            "",
            "## What more test participants cannot fix",
            "",
            "For each training pool, numerical integration gives the population ranking under each observation process. The table shows 5th, 50th and 95th percentiles across the same frozen fits. A change in follow-up changes which pairs are observable. Precision alone cannot tell us if a fixed model is useful.",
            "",
            "| Follow-up | Full C percentiles | Difference percentiles | Full C ≤ 0.55 | Difference < −0.020 |",
            "|---|---|---|---:|---:|",
        ]
    )
    for arm in ARMS:
        info = results[arm]
        full, diff = info["truth_percentiles"]
        a = ", ".join(f"{v:.4f}" for v in full)
        b = ", ".join(f"{v:+.4f}" for v in diff)
        lines.append(
            f"| {LABELS[arm]} | {a} | {b} | {info['weak_full']}/{POOLS} | {info['large_loss']}/{POOLS} |"
        )
    failures = results["failures"]
    lines.extend(
        [
            "",
            f"The simulation retained failed fits as tied predictions. Of {POOLS * 5} fits per policy across the five starts, {failures['coverage_60']} coverage fits and {failures['full']} full fits failed. Full fits repeat the same model within each source. These cutoffs are illustrative comparisons from [Step 4](BUDGET.md).",
            "",
            "The calculation conditions on each fitted set and its own population value. It describes repeated measurement of a fixed model. A different training cohort changes that value. Increasing the test size reduces sampling error around the frozen result without removing uncertainty about what retraining would produce.",
            "",
            "The generator assumes exponential event times, independent censoring and two continuously measured features. No outcome enrichment, assay shift, tied dates or competing mortality were simulated here. Confirm the observation process, expected event rate, eligibility and performance goals before redoing a design for actual data. Neither event counts nor sample sizes transfer mechanically.",
            "",
            "## Repeat or check",
            "",
            "From a prepared environment run `make validation-size` to regenerate the simulation and `make validation-size-verify` to check every source freeze, the population calculations, the complete grid and selected direct pair counts. The private numerical record is in `runs/validation_size/ledger.json`. No biological inputs are required.",
            "",
        ]
    )
    return "\n".join(lines)
