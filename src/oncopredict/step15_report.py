"""Render or verify the validation report and public synthetic score tables."""

import argparse
import json
from math import ceil, floor
from pathlib import Path
from xml.sax.saxutils import escape

from .step9 import require, sha
from .step11 import csv_bytes
from .step11_report import delta, row
from .step15 import OUT
from .step15_analysis import analyze
from .step15_stats import ACTIVE, CELLS, PLAN, POLICIES, N
from .synthetic import ROOT

LABELS = {
    "pooled": "Pooled",
    "static": "Feature-only",
    "individual": "Individual",
    "random": "Random",
    "full": "All 62 records",
    "selective": "Individual · selective only",
    "joint": "Individual · all three shifts",
    "area": "Pooled · curve area",
    "subgroup": "Pooled · within subgroup",
    "blend": "Blend",
    "prefix": "Shared start",
}
CONDITIONS = {
    "base": "Original",
    "independent": "Short independent",
    "selective": "Short selective",
}


def band(r):
    return f"{delta(r['low'])} to {delta(r['high'])}"


def plot(data):
    """Fixed unit spacing with a distinct target for each of the nine comparisons."""
    records = data["contrasts"]
    low = min(-15, 5 * floor(min(r["low"] for r in records) * 200))
    high = max(10, 5 * ceil(max(r["high"] for r in records) * 200))
    ink = "#142d43"
    faint = "#4b6275"
    paper = "#f8fafc"
    colors = {"above": "#006c62", "below": "#ae481c", "unclear": "#486585"}
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1100" height="676" viewBox="0 0 1100 676" role="img" aria-labelledby="title desc">',
        '<title id="title">How much does blending improve simulated event ranking?</title>',
        '<desc id="desc">Each row compares blending with the named reference. Dots are mean changes per thousand pairs. Lines are simultaneous 95% intervals. Diamonds mark the required lower limits. The accompanying table gives exact estimates.</desc>',
        f'<rect width="1100" height="676" fill="{paper}"/>',
        '<g font-family="Arial, Helvetica, sans-serif">',
    ]

    def label(x, y, text, size=16, fill=ink, weight=400, anchor="start"):
        svg.append(
            f'<text x="{x}" y="{y}" fill="{fill}" font-size="{size}" font-weight="{weight}" text-anchor="{anchor}">{escape(text)}</text>'
        )

    def line(x1, y1, x2, y2, color, width):
        svg.append(
            f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{color}" stroke-width="{width}" stroke-linecap="round"/>'
        )

    def x(u):
        return round(303 + 483 * (u - low) / (high - low), 2)

    def value(z):
        return f"{1000 * z:+.2f}".replace("-", "−")

    def marker(cx, cy):
        svg.append(
            f'<path d="M {cx} {cy - 6} l 6 6 -6 6 -6 -6 z" fill="white" stroke="{ink}" stroke-width="1.8"/>'
        )

    label(34, 36, "ONCOPREDICT   /   STEP 15     •     SIMULATION", 14, "#006c62", 700)
    label(34, 77, "Does blending improve the ranking of future events?", 29, ink, 700)
    label(
        34,
        108,
        f"Change in correctly ordered pairs per 1,000    ·    {N} fresh draws    ·    Positive values favour the blend",
        18,
        faint,
    )
    label(34, 155, "Reference", 16, ink, 700)
    label(858, 155, "Mean", 16, ink, 700, "end")
    label(943, 155, "Target", 16, ink, 700, "end")
    label(974, 155, "Result", 16, ink, 700)
    for i in (0, 5, 7):
        svg.append(
            f'<rect x="20" y="{170 + i * 45}" width="1060" height="44" fill="#eaf1f6" rx="5"/>'
        )
    for u in range(low, high + 1, 5):
        label(x(u), 155, f"{u:+}".replace("-", "−") if u else "0", 15, faint, 400, "middle")
        line(x(u), 169, x(u), 575, "#879bad" if u == 0 else "#d1dae3", 1.8 if u == 0 else 1)
    for i, r in enumerate(records):
        y = 192 + 45 * i
        verdict = r["verdict"]
        color = colors[verdict]
        label(34, y + 5, LABELS[r["contrast"]], 17, ink, 700 if i == 0 else 400)
        a, b, c, t = [x(r[k] * 1000) for k in ("low", "mean", "high", "threshold")]
        line(a, y, c, y, color, 3)
        for tip in (a, c):
            line(tip, y - 5, tip, y + 5, color, 2)
        svg.append(f'<circle cx="{b}" cy="{y}" r="5.5" fill="{color}"/>')
        # Offset the target vertically so it cannot obscure a near-zero estimate.
        marker(t, y - 13)
        label(858, y + 5, value(r["mean"]), 16, ink, 700, "end")
        label(943, y + 5, value(r["threshold"]) if r["threshold"] else "0", 16, faint, 400, "end")
        label(974, y + 5, verdict.capitalize(), 16, color, 700)
    line(33, 597, 1066, 597, "#cad6dd", 1)
    marker(42, 622)
    label(59, 628, "Target", 16)
    line(157, 622, 190, 622, ink, 3)
    svg.append(f'<circle cx="173" cy="622" r="5" fill="{ink}"/>')
    label(203, 628, "Mean and simultaneous 95% interval", 16)
    label(539, 628, "Above requires the entire interval to exceed the target.", 16, faint)
    label(
        34,
        654,
        "38 reviews unless labelled otherwise. Curve area averages the gain from 13 to 62 reviews. All profiles are fictional.",
        15,
        faint,
    )
    return "\n".join(svg + ["</g>", "</svg>", ""])


def paired_index(data):
    return {
        (r["condition"], r["noise"], r["rare"], r["budget"], r["reference"], r["metric"]): r
        for r in data["paired"]
    }


def evidence(data):
    lines = [
        row(
            "Reference or contrast",
            "Mean ΔC",
            "Simultaneous 95% interval",
            "Target",
            "Versus target",
            "Versus zero",
        ),
        "|---|---:|---:|---:|---|---|",
    ]
    for r in data["contrasts"]:
        sign = "Positive" if r["low"] > 0 else "Negative" if r["high"] < 0 else "Unresolved"
        lines.append(
            row(
                LABELS[r["contrast"]],
                delta(r["mean"]),
                band(r),
                delta(r["threshold"]) if r["threshold"] else "0",
                r["verdict"].capitalize(),
                sign,
            )
        )
    return "\n".join(lines)


def learning_table(curves):
    lines = [
        row("Reviews", "Shared fit", *[LABELS[p] for p in POLICIES]),
        "|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for b in PLAN["budgets"]:
        if b in ACTIVE:
            lines.append(row(b, "—", *[f"{curves[b, p]['truth']:.5f}" for p in POLICIES]))
        else:
            common = "full" if b == 62 else "prefix"
            lines.append(row(b, f"{curves[b, common]['truth']:.5f}", *(["—"] * 5)))
    return "\n".join(lines)


def by_cell(data, paired):
    keys = {
        (r["condition"], r["noise"], r["rare"]): r
        for r in data["curves"]
        if r["budget"] == 38 and r["policy"] == "blend"
    }
    lines = [
        row(
            "Follow-up",
            "Noise",
            "Subgroup",
            "Blend C",
            "Δ pooled",
            "Δ individual",
            "Δ feature-only",
            "Events",
            "Mean α",
        ),
        "|---|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for cell in CELLS:
        c, noise, rare = cell
        r = keys[cell]
        lines.append(
            row(
                CONDITIONS[c],
                "Yes" if noise else "No",
                "Yes" if rare else "No",
                f"{r['truth']:.5f}",
                *[
                    delta(paired[(*cell, 38, p, "truth")]["mean"])
                    for p in ("pooled", "individual", "static")
                ],
                f"{r['events']:.2f}",
                f"{r['mean_alpha']:.3f}",
            )
        )
    return "\n".join(lines)


def budget_table(curves, paired):
    lines = [
        row(
            "Reviews",
            "Mean α",
            "Same set",
            "Shared additions",
            "Δ pooled (95%)",
            "Loss vs pooled",
            "Loss vs 62",
        ),
        "|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for b in ACTIVE:
        r = curves[b, "blend"]
        p, full = [paired["all", "", "", b, ref, "truth"] for ref in ("pooled", "full")]
        lines.append(
            row(
                b,
                f"{r['mean_alpha']:.3f}",
                f"{r['same_set_pooled'] / r['fits']:.1%}",
                f"{r['overlap_pooled']:.2f} / {b - PLAN['prefix']}",
                f"{delta(p['mean'])} ({band(p)})",
                *[f"{q['large_losses'] / q['comparisons']:.1%}" for q in (p, full)],
            )
        )
    return "\n".join(lines)


def group_table(data):
    lines = [
        row(
            "Rule",
            "Mean reviewed in group",
            "No member reviewed when present",
            "Within group C",
            "Within others C",
            "Between groups C",
        ),
        "|---|---:|---:|---:|---:|---:|",
    ]
    for r in data["groups"]:
        if r["budget"] == 38 and r["condition"] == "all":
            lines.append(
                row(
                    LABELS[r["policy"]],
                    f"{r['rare_paid']:.2f}",
                    f"{r['missed']:,} / {r['available']:,} ({r['miss_rate']:.1%})",
                    *[f"{r[k]:.5f}" for k in ("rare_within", "common_within", "cross")],
                )
            )
    return "\n".join(lines)


def conclusion(data, main, curves):
    decisions = data["decisions"]
    primary, selective, joint = (main[k] for k in ("pooled", "selective", "joint"))
    recommend = (
        "The blend passed the criteria to advance in simulation."
        if decisions["preferred"]
        else "Keep pooling and feature-only selection as the benchmarks."
    )
    replicate = (
        "The advantage over the older individual rule replicated under short selective follow-up"
        if decisions["replication"]
        else "The validation did not establish the pilot advantage over the individual rule under short selective follow-up"
    )
    combined = (
        "The advantage persisted when we added measurement noise and a rare subgroup"
        if decisions["combined"]
        else "Persistence with both extra challenges remains unproven"
    )
    budget = (
        "Both targets for using fewer reviews were met in this simulation."
        if decisions["budget"]
        else "The evidence does not justify a claim of label savings."
    )
    return (
        f"**{recommend}** At 38 reviews, the blend scored {curves[38, 'blend']['truth']:.5f} "
        f"versus {curves[38, 'pooled']['truth']:.5f} for pooling and {curves[38, 'static']['truth']:.5f} "
        f"for feature-only selection. The change from pooling was **{delta(primary['mean'])}** "
        f"(simultaneous 95% interval {band(primary)}). Our target was +0.005. "
        f"The upper limits against pooling and feature-only selection were {delta(primary['high'])} "
        f"and {delta(main['static']['high'])}, respectively.\n\n"
        f"{replicate} (Δ {delta(selective['mean'])}, interval {band(selective)}). "
        f"{combined} (Δ {delta(joint['mean'])}, interval {band(joint)}). Both comparisons use "
        "the individual rule as the reference.\n\n"
        f"**{budget}** With 24 fewer reviews, the change from full review was {delta(main['full']['mean'])} "
        f"(interval {band(main['full'])}). We allowed a loss of at most 0.010. "
        "The gain required over random selection was +0.005. "
        f"We measured {delta(main['random']['mean'])} (interval {band(main['random'])})."
    )


def interpret_groups(main, enabled):
    group = main["subgroup"]
    status = {
        "above": "The average cleared the prespecified loss limit of −0.010.",
        "below": "The mean fell short of the prespecified loss limit of −0.010.",
        "unclear": "The data leave the loss limit of −0.010 unresolved.",
    }
    return (
        f"Within the artificial subgroup, the change from pooling was {delta(group['mean'])} "
        f"(simultaneous interval {band(group)}). {status[group['verdict']]} "
        f"The blend missed every available member in {enabled['miss_rate']:.1%} of eligible cases. "
        "An average score cannot guarantee adequate coverage in any one pool. "
        "The simulated group represents no particular patient population."
    )


def report(data):
    curves = {(r["budget"], r["policy"]): r for r in data["curves"] if r["condition"] == "all"}
    paired = paired_index(data)
    main = {r["contrast"]: r for r in data["contrasts"]}
    blend = curves[38, "blend"]
    observed = paired["all", "", "", 38, "pooled", "observed"]
    enabled = next(
        r
        for r in data["groups"]
        if r["condition"] == "all" and r["budget"] == 38 and r["policy"] == "blend"
    )
    counts = ", ".join(f"{curves[b, 'prefix']['constant_fits']:,} at {b}" for b in (4, 7, 13))
    return f"""# Step 15 · Does learning when to trust individual forecasts help?

**15 December 2026 · Synthetic validation**  
[Protocol](../docs/step15_protocol.md) · [Design and sources](../docs/step15_sources.md) · [Development pilot](STEP14.md) · [Numerical results](step15_contrasts.csv)

{conclusion(data, main, curves)}

![Paired gains in correctly ranked pairs per thousand with simultaneous confidence intervals and prespecified targets](step15_validation.svg)

## What we tested

Each simulation starts with 62 fictional records. One review reveals the follow-up duration and whether an event was observed. A censored record costs just as much to open. We ask whether choosing which records to review improves the ranking of **future event times** on 2,000 separate simulated profiles. Concordance (C) gives one point for a correct ordering, half for a tie and zero for the reverse. It averages over pairs. A change of 0.005 means five additional correctly ranked pairs per thousand, counting ties as half.

- **Random** follows a shuffled list. **Feature-only** aims for coverage using the measured features alone.
- **Pooled** gives all candidates a shared estimate of the chance of observing an event. **Individual** estimates this chance for each candidate. Both also use information about uncertain rankings and feature coverage.
- **Blend** starts with pooling. After each purchase, it updates the weight α given to individual forecasts based on errors in predictions made *before* the records were opened. At α = 0 it uses the shared estimate. At α = 1 it uses the individual estimates. The [selector](../src/oncopredict/step14_policy.py) and [penalty](../docs/step14_math.md) are unchanged from Step 14.

All rules use the same eight principal components learned from 10,000 unlabelled synthetic source profiles and the same ridge Cox model fitted to the reviewed records. The simulator's private event times, true probabilities and subgroup indicators never enter selection. Only the evaluator sees the complete event times.

We ran {N} new draws with 12 matched conditions each. Follow-up was original, shortened independently of risk, or shortened using a latent risk factor. We crossed each with added measurement noise on or off and an artificial 5% subgroup on or off. All methods see identical starting records and test cases within a condition. The independent unit is a draw. The 9,600 combinations reuse data within each draw.

## Nine planned comparisons

Each difference is **blend minus the named reference**. Most rows compare 38 reviews, equally weighting the 12 conditions within each draw. The full-review reference uses 62. The two individual comparisons with qualifiers use single conditions. Selective only has shorter risk-dependent follow-up. All three shifts adds noise and the subgroup to that condition. Curve area averages differences across budgets from 13 to 62 using the actual gaps between checkpoints. Within-subgroup C uses only pairs where both members belong to the artificial subgroup in the six settings where it exists.

{evidence(data)}

The 95% intervals use the paired standard deviation across {N} draws, divided by √{N}, with a Bonferroni adjustment across nine comparisons. “Above” means the entire interval clears the target. The sign column answers the separate question of improvement over zero. A negative target allows a limited loss. The thresholds were set for this simulation and have no clinical interpretation. These intervals quantify uncertainty about **means under this generator**. They say little about variation between individual training pools or performance on human data.

## How many reviews helped?

{learning_table(curves)}

The first three fits use the same random start for every rule. At 62 everyone has the same records. We show shared scores once. Each average includes cases with insufficient events, scored as a constant prediction (C = 0.5). Among 9,600 fits per shared checkpoint, the constant counts were {counts} reviews. At 38 the blend produced {blend["constant_fits"]:,} constant fits and averaged {blend["events"]:.2f} observed events.

{budget_table(curves, paired)}

At 38 reviews, the blend gave the individual forecasts an average weight of **{blend["mean_alpha"]:.1%}**. The blend and pooling selected an average of {blend["overlap_pooled"]:.2f} of the same 25 additional records after the common 13. In {blend["same_set_pooled"] / blend["fits"]:.1%} of comparisons they selected exactly the same set, regardless of order. In those cases the final model was identical. This overlap helps explain why the two learning curves track each other closely.

A loss in this table means the blend scored **more than 0.020 lower** in a draw and condition. The loss percentages use all 9,600 comparisons per row. The interval in this table is pointwise, with no adjustment for inspecting multiple budgets.

## Which conditions mattered?

{by_cell(data, paired)}

These are descriptive means at 38. Events and α refer to the blend. Under the secondary scoring rule that uses only pairs orderable from the observed follow-up, the blend scored {blend["observed"]:.5f} versus {curves[38, "pooled"]["observed"]:.5f} for pooling (Δ {delta(observed["mean"])}, pointwise 95% interval {band(observed)}). Shorter follow-up changes which pairs can be observed. The primary comparison uses all complete simulated times throughout.

## Could a small group be missed?

Membership changes eight features and increases the simulated event rate. The group had {enabled["rare_pool"]:.2f} records in the pool and {enabled["rare_test"]:.1f} test profiles on average. {enabled["comparisons"] - enabled["available"]:,} of {enabled["comparisons"]:,} combinations had no group member in the training pool. They remain in score averages and are excluded only from the denominator for missed reviews.

{group_table(data)}

{interpret_groups(main, enabled)}

## Scope and reproducibility

The [local specification](../configs/step15.json) fixed the budgets, comparisons and decision criteria before this run. The 800 new draws share the simulator and assumptions used to develop the method. The balanced mix of conditions is a design choice. This study cannot establish performance in an independent cohort, biological subgroup effects, individual transformation probabilities or a reduction in clinical review costs. No human data were scored.

**Next research decision.** Freeze this comparison. Tuning the blend on these 800 draws would turn them into development data. Before another biological experiment, check whether an independent cohort provides a compatible time origin, measured features and follow-up. The [existing feasibility review](VALIDATION_READINESS.md) lists the outstanding requirements.

The run produced **{data["rows"]:,} scores** including {data["constant"]:,} constant predictions. There were {data["retries"]:,} solver retries and {data["fallback"]:,} selection fallbacks. The archives store {data["blend_steps"]:,} sequential blend decisions. The protocol retains difficult draws. There was no retuning on these validation outcomes.

- `make step15 WORKERS=6` regenerates the experiment, report and verification. `make step15-report` builds the report from existing archives.
- `make step15-verify WORKERS=6` checks the input hashes, purchase order and forecast history, verifies fits against reviewed outcomes, rescores all draws and refits draws 1, 200, 400, 600 and 800. It compares the regenerated artifacts byte for byte.
- `make step15-audit` runs a [separate standard-library calculation](../scripts/audit_step15.py) using only the [score ledger](step15_results.csv) and [primary comparisons](step15_contrasts.csv).

[All learning curves](step15_curves.csv) · [Paired estimates by condition and budget](step15_paired.csv) · [Subgroup results](step15_groups.csv) · [Analysis code](../src/oncopredict/step15_analysis.py)

In the tables, `all` means the within-draw average over applicable conditions. `truth` uses complete event times and `observed` uses orderable pairs from follow-up. The `static` and `individual` keys refer to the feature-only and original adaptive rules. The exports use one row for each shared endpoint and leave inapplicable fields blank.
"""


def run(verify=False, workers=5):
    data = analyze(verify, workers)
    data["hashes"]["report"] = sha(Path(__file__))
    folder = ROOT / "reports"
    artifacts = {
        OUT / "summary.json": (
            json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + "\n"
        ).encode(),
        folder / "STEP15.md": report(data).encode(),
        folder / "step15_validation.svg": plot(data).encode(),
        folder / "step15_results.csv": (OUT / "results.csv").read_bytes(),
        **{
            folder / f"step15_{name}.csv": csv_bytes(data[name])
            for name in ("contrasts", "curves", "paired", "groups")
        },
    }
    for path, content in artifacts.items():
        if verify:
            require(path.read_bytes() == content, f"Changed artifact {path.name}")
        else:
            path.write_bytes(content)
    print(
        "Verified" if verify else "Wrote", len(artifacts), "Step 15 artifacts.", data["decisions"]
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--workers", type=int, default=5)
    args = parser.parse_args()
    run(args.verify, args.workers)
