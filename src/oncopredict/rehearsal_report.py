"""Aggregate illustrations and independent population calculations. Synthetic data only."""

import argparse
import hashlib
import json
from pathlib import Path

from scipy.stats import binomtest

from .cohort import ROOT, require
from .frozen_review import NAMES
from .rehearsal import CAL, OUT, PLAN, calibrate_intervals, fingerprint, restore, save, setting
from .rehearsal_math import crosscheck
from .rehearsal_repeat import read as read_repeat

PAGE = ROOT / "reports/VALIDATION_REHEARSAL.md"
LABELS = {
    "heavy": "Matched heavy censoring",
    "null": "No signal",
    "selective": "Selective censoring",
    "crossing": "Crossing hazards",
}
POLICIES = {
    "random": "Random",
    "coverage": "Coverage",
    "diversity": "Farthest-first",
    "order": "Order + coverage",
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def display(value):
    return f"{value:+.4f}".replace("-", "−")


def estimate(rec):
    lo, hi = rec["interval"]
    return f"{display(rec['estimate'])} [{display(lo)}, {display(hi)}]"


def fraction(count, n):
    lo, hi = binomtest(count, n).proportion_ci()
    return f"{count}/{n} [{lo:.1%}, {hi:.1%}]"


def compile_results(verify=False):
    locked = restore()
    obj = json.loads((OUT / "evaluation.json").read_text())
    models = locked["models"]
    require(
        obj["hashes"] == fingerprint()
        and obj["sources"] == {k: v["sha256"] for k, v in models.items()}
        and obj["real_participants_scored"] == 0,
        "Mismatched synthetic data",
    )
    require(
        obj["calibration"] == calibrate_intervals(obj["reference_draws"], obj["calibration_draws"]),
        "Stale calibration",
    )
    require([[r["train"], r["test"]] for r in obj["cases"]] == PLAN["cases"], "Missing case")
    for row in obj["cases"]:
        require(
            set(row["c"]) == set(NAMES)
            and row["n"] == PLAN["target_n"]
            and row["valid"] + row["invalid"] == PLAN["bootstrap_draws"],
            "Incomplete test",
        )
        for k in NAMES[:-1]:
            require(
                abs(row["c"][k] - row["c"]["full"] - row["vs_full"][k]["estimate"]) < 1e-12,
                "Incorrect budget comparison",
            )
    math = crosscheck(models["heavy"], setting("heavy")[1], obj["calibration_draws"])
    files = [
        OUT / "repeated_sources.json",
        OUT / "evaluation.json",
        OUT / "frozen.json",
        Path(__file__),
        Path(__file__).with_name("rehearsal_math.py"),
        ROOT / "docs/rehearsal_math.md",
    ]
    return {
        "checksums": {str(k.relative_to(ROOT)): sha(k) for k in files},
        "eligibility": locked["readiness"],
        "repeated_training": read_repeat(verify),
        "math": math,
        "source_logs": {k: v["logs"] for k, v in models.items()},
        "calibration": obj["calibration"],
        "cases": obj["cases"],
    }


def report(data):
    c = data["calibration"]
    math = data["math"]
    n = sum(v["supported"] for v in c["results"])
    hits = sum(math["contains"].values())
    repeat = data["repeated_training"]
    rows = repeat["details"]
    losses = [v["truth"] for v in rows]
    lines = [
        "# Step 5 preparation · Can we evaluate a frozen model on new people?",
        "",
        "**Synthetic rehearsal only. The real external test remains blocked.** No biological record was read, trained on or scored in this rehearsal. The [readiness review](VALIDATION_READINESS.md) covers the 13 external groups currently listed. None has a verified link between eligible tissue and dated patient-level outcomes.",
        "",
        f"We froze the models before generating independent test cohorts. With the first training pool the nominal 95% intervals contained the population difference in **{hits} of {n} trials**. When we repeated the calculation with {repeat['sources']} new training pools and 120 test observations per cohort, the inclusion rate averaged **{repeat['average']:.2%}**. These rates tell us how often intervals covered a known quantity. They do not measure prediction accuracy.",
        "",
        "[Design](../docs/rehearsal_protocol.md) · [Population calculation](../docs/rehearsal_math.md) · [Development study](BUDGET.md) · [Real-data requirements](FOLLOWUP_AUDIT.md)",
        "",
        "## What was tested",
        "",
        "Each synthetic training pool has 62 people with two generated predictors. One pool has a signal and approximately 70% censoring. The other has no signal. For each of five random starts, the four strategies shared 13 initial reviews. We froze each strategy at 25, 38 and 50 reviews and retained a common full model for 62 reviews. This gives 12 partial-review models per start and one shared full model per training pool.",
        "",
        "The evaluation program loads frozen coefficients, checks their hashes and applies only the training-pool scaling. Test outcomes enter the evaluator after ranking. All strategies share the same test patients. We average each start's strict concordance, giving half credit to tied scores. No comparison uses a pair with tied follow-up or a shorter observation ending in censoring.",
        "",
        "## Four independent test illustrations",
        "",
        "Each test cohort has 120 new synthetic people. The first three rows share a single trained bundle. The fourth is a negative control with its own training pool. In each row the intervals reflect paired resampling of test people, conditional on fixed training data and fixed review choices.",
        "",
        "| Test conditions | Events | Comparable pairs | C full | Coverage C60 | Coverage − full [95% interval] | Coverage − random at 60% [95% interval] | Usable draws |",
        "|---|---:|---:|---:|---:|---|---|---:|",
    ]
    for r in data["cases"]:
        lines.append(
            f"| {LABELS[r['test']]} | {r['events']} | {r['pairs']:,} | {r['c']['full']:.4f} | {r['c']['coverage_60']:.4f} | {estimate(r['vs_full']['coverage_60'])} | {estimate(r['equal_cost'])} | {r['valid']:,}/{PLAN['bootstrap_draws']:,} |"
        )
    lines.extend(
        [
            "",
            "The no-signal full model ranks near chance, below the provisional 0.55 usefulness guard. Matching that reference would have little meaning. Selective censoring and crossing hazards change several aspects of the generator. These examples cannot isolate a causal effect.",
            "",
            "**Why the intervals answer different questions.** Step 4 resampled development participants, selected records again and refitted models. Here the fitted models and review orders stay fixed while the synthetic test participants change. Sample sizes and the process generating the observations also differ. We cannot attribute differences in interval width to any one of these factors. A narrow interval for a fixed model can coexist with substantial uncertainty about retraining. See the [real development results](BUDGET.md).",
            "",
            "## How often did a 95% interval contain the reference?",
            "",
            f"The prespecified estimate for coverage at 60% minus full review averaged {c['reference']:+.7f} across {CAL['reference_batches']} independent batches of {CAL['reference_n']:,} synthetic people (Monte Carlo SE {c['reference_mcse']:.7f}). A post-run [numerical integration](../docs/rehearsal_math.md) gave C values {math['coverage_60']:.7f} and {math['full']:.7f}, a difference of **{math['delta']:+.7f}**. The two approaches differ by {abs(math['delta'] - c['reference']):.7f}.",
            "",
            "For each size we generated 200 new test cohorts under matched heavy censoring, keeping the same trained models. We computed 500 paired bootstrap draws per cohort. The inclusion count uses the numerical integration value. Brackets here are exact 95% binomial intervals for the inclusion frequency across independently generated test cohorts.",
            "",
            "| Test size | Mean events | Mean difference | Empirical SD | Median interval width | Intervals containing population value | MCSE of inclusion | Unsupported bootstrap draws |",
            "|---|---:|---:|---:|---:|---|---:|---:|",
        ]
    )
    for r in c["results"]:
        count = math["contains"][str(r["n"])]
        lines.append(
            f"| {r['n']} | {r['mean_events']:.1f} | {r['mean']:+.5f} | {r['sd']:.5f} | {r['median_width']:.5f} | {fraction(count, r['supported'])} | {r['coverage_mcse']:.2%} | {r['invalid_draws']} |"
        )
    lines.extend(
        [
            "",
            "Increasing test size narrowed intervals in this experiment. The empirical SD measures variability across the 200 test cohorts. The width describes uncertainty estimated within a cohort. The plug-in Monte Carlo standard error of the inclusion frequency is zero for 200/200, while the binomial interval still permits coverage below 100%.",
            "",
            "Using the original batch estimate or moving it by 1.96 of its Monte Carlo standard errors in either direction gave the following inclusion frequencies, with the numerical calculation shown for comparison.",
            "",
            "| Test size | Lower reference | Batch reference | Upper reference | Numerical integration |",
            "|---|---:|---:|---:|---:|",
        ]
    )
    for r in c["results"]:
        a, b = r["coverage_sensitivity"]
        lines.append(
            f"| {r['n']} | {a:.1%} | {r['coverage']:.1%} | {b:.1%} | {math['contains'][str(r['n'])] / r['supported']:.1%} |"
        )
    lines.extend(
        [
            "",
            "## What changed when we retrained the models?",
            "",
            f"After seeing the high inclusion rate, we added a [fixed sensitivity check](../src/oncopredict/rehearsal_repeat.py) under the same heavy-censoring generator. We trained on {repeat['sources']} new synthetic pools of 62 and froze each set of models. For each pool we generated {repeat['tests_per_source']} independent test cohorts of {repeat['n']} people each. We used 500 paired resamples per cohort and recomputed the population difference for each training pool by numerical integration. These additional runs were exploratory.",
            "",
            f"- Inclusion ranged from {repeat['lo']:.0%} to {repeat['hi']:.0%} across the training pools. The mean was {repeat['average']:.2%} with Monte Carlo SE {repeat['mcse']:.2%}, using the {repeat['sources']} independent training pools as the units. In the initial rehearsal at the same test size it was 199/200.",
            f"- The underlying difference in concordance for coverage at 60% minus full review ranged from {display(min(losses))} to {display(max(losses))}. In {sum(v < -0.02 for v in losses)} of {len(losses)} training pools the population loss exceeded 0.020. No pools were discarded, including {sum(v['full'] <= 0.55 for v in rows)} with full performance at or below 0.55.",
            f"- The new training pools had {min(v['events'] for v in rows)} to {max(v['events'] for v in rows)} observed events. Full model failures numbered {sum(v['full_failure'] for v in rows)}. Coverage at 60% had {sum(v['coverage_failures'] for v in rows)} failed fits across the five starts per pool. The additional tests had {sum(v['invalid'] for v in rows)} unscorable bootstrap draws.",
            "",
            "The unusually high inclusion rate for the first fit did not generalize uniformly across training samples. The results describe one synthetic mechanism. They cannot specify a required clinical sample size or guarantee interval behaviour under informative censoring.",
            "",
            "## All frozen strategies",
            "",
            "The table gives mean concordance across the five starts. The full model is identical across starts. Each synthetic cohort has its own event count and set of comparable pairs.",
            "",
            "| Method | Reviews | Matched | Selective | Crossing | Null | Failed fits, heavy / null |",
            "|---|---:|---:|---:|---:|---:|---:|",
        ]
    )
    for k in NAMES:
        method = (
            "Full" if k == "full" else f"{POLICIES[k.rsplit('_', 1)[0]]} {k.rsplit('_', 1)[1]}%"
        )
        v = " | ".join(f"{r['c'][k]:.4f}" for r in data["cases"])
        left, right = (data["source_logs"][name][k] for name in PLAN["sources"])
        paid = left["paid"] // left["fits"]
        lines.append(f"| {method} | {paid} | {v} | {left['failures']}/5 · {right['failures']}/5 |")
    lines.extend(
        [
            "",
            "## Reproduction and next decision",
            "",
            "Run `make rehearsal` to repeat the synthetic freeze, separate evaluation, interval checks and report. Use `make rehearsal-verify` to verify the saved run offline. The [source fitter](../src/oncopredict/frozen_review.py), [paired evaluator](../src/oncopredict/paired_validation.py) and [runner](../src/oncopredict/rehearsal.py) are separate. The machine-readable `runs/rehearsal/summary.json` includes paired intervals for every partial budget. Raw scores and generated patient records are discarded.",
            "",
            "Step 5 remains open for an independent biological cohort. A documented index specimen, comparable measurements, verified times and patient grouping are still missing. The [status-only design](../docs/status_only_protocol.md) addresses a different question. No external predictions, outreach, changes to permissions or clinical claims follow from this rehearsal.",
            "",
        ]
    )
    return "\n".join(lines)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    data = compile_results(args.verify)
    page = report(data)
    if args.verify:
        require(
            json.loads((OUT / "summary.json").read_text()) == data and PAGE.read_text() == page,
            "Stale rehearsal summary",
        )
        print("Verified synthetic report and numerical population check.")
    else:
        save("summary.json", data)
        PAGE.parent.mkdir(exist_ok=True)
        PAGE.write_text(page)
        print(page.splitlines()[4])
