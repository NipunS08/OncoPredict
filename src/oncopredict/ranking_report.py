"""Build the research report and reproducible exports for Step 18."""

import argparse
import json
from pathlib import Path

from . import ranking_figure
from .active import csv_bytes
from .active_report import delta, row
from .pretraining import require, sha
from .ranking import OUT
from .ranking_analysis import analyze
from .ranking_stats import BUDGETS, CELLS, CHECKPOINTS, MODELS, N, column
from .synthetic import ROOT

NAMES = {
    "cox": "Linear Cox",
    "pair": "Linear, uniform pairs",
    "balanced": "Linear, balanced events",
    "neural_cox": "Neural Cox",
    "neural_rank": "Neural, balanced events",
}
CONDITIONS = {
    "base": "Original",
    "independent": "Short independent",
    "selective": "Short selective",
}


def band(r):
    return f"{delta(r['low'])} to {delta(r['high'])}"


def evidence(data):
    main = {r["contrast"]: r for r in data["contrasts"]}
    out = [
        row("Difference", "Mean", "Simultaneous 95% interval", "Target", "Target decision", "Sign"),
        row("---", "---:", "---:", "---:", "---", "---"),
    ]
    for _, group in ranking_figure.GROUPS:
        for key, label in group:
            r = main[key]
            sign = "positive" if r["low"] > 0 else "negative" if r["high"] < 0 else "unclear"
            out.append(
                row(label, delta(r["mean"]), band(r), delta(r["threshold"]), r["verdict"], sign)
            )
    return "\n".join(out)


def models(table):
    ref = table["cox"]["truth"]
    out = [
        row("Model", "Complete C", "Change from linear Cox", "Observed C"),
        row("---", "---:", "---:", "---:"),
    ]
    for name, r in table.items():
        out.append(
            row(
                NAMES[name],
                f"{r['truth']:.5f}",
                delta(r["truth"] - ref) if name != "cox" else "Reference",
                f"{r['observed']:.5f}",
            )
        )
    return "\n".join(out)


def learning(curves):
    out = [
        row(
            "Reviews",
            "Events",
            "Anchors",
            "Pairs",
            "Constant / 4,800",
            "Cox",
            "Uniform",
            "Balanced",
            "Neural Cox",
            "Neural rank",
        ),
        row("---:", *["---:"] * 9),
    ]
    for b in BUDGETS:
        key = CHECKPOINTS[column(b)]
        r = curves[*key, "cox"]
        scores = [f"{curves[*key, m]['truth']:.5f}" for m in MODELS]
        out.append(
            row(
                b,
                f"{r['events']:.2f}",
                f"{r['anchors']:.2f}",
                f"{r['pairs']:.1f}",
                f"{r['constant_fits']:,}",
                *scores,
            )
        )
    return "\n".join(out)


def settings(data):
    table = {
        (r["condition"], r["noise"], r["rare"], r["model"]): r
        for r in data["curves"]
        if r["budget"] == 38 and r["policy"] == "static"
    }
    out = [
        row(
            "Follow-up",
            "Noise",
            "Group",
            "Events",
            "Cox",
            "Balanced",
            "Balanced − Cox",
            "Neural rank − neural Cox",
        ),
        row("---", "---", "---", "---:", "---:", "---:", "---:", "---:"),
    ]
    for cell in CELLS:
        c, _, b, nc, nr = [table[*cell, m]["truth"] for m in MODELS]
        events = table[*cell, "cox"]["events"]
        condition, noise, rare = cell
        flags = ("off", "on")
        out.append(
            row(
                CONDITIONS[condition],
                flags[noise],
                flags[rare],
                f"{events:.2f}",
                f"{c:.5f}",
                f"{b:.5f}",
                delta(b - c),
                delta(nr - nc),
            )
        )
    return "\n".join(out)


def report(data):
    main = {r["contrast"]: r for r in data["contrasts"]}
    curves = {
        (r["budget"], r["policy"], r["model"]): r for r in data["curves"] if r["condition"] == "all"
    }
    focus = {m: curves[38, "static", m] for m in MODELS}
    paired = {
        r["endpoint"]: r
        for r in data["paired"]
        if r["budget"] == 38
        and r["policy"] == "static"
        and r["condition"] == "all"
        and r["model"] == "balanced"
    }
    p = main["primary"]
    b = focus["balanced"]
    neural = main["neural"]
    # Only describe the verified, fixed experiment. Never reuse these sentences after a changed decision.
    require(
        not any(data["decisions"].values())
        and p["high"] < 0
        and main["uniform"]["low"] > 0
        and neural["low"] > 0
        and main["capacity"]["high"] < 0
        and main["neural_vs_cox"]["high"] < 0
        and all(
            main[k]["verdict"] == "unclear"
            for k in ("area", "random", "full", "full_cox", "interaction")
        )
        and main["random"]["low"] > 0
        and all(focus[m]["truth"] < focus["cox"]["truth"] for m in MODELS[1:]),
        "The text needs a fresh interpretation for these results",
    )
    return f"""# Step 18 · Does training on event order help?

**Synthetic study · 400 new draws · 12 matched conditions · Five models**

**Keep linear Cox as the reference.** With 38 of 62 records reviewed, Cox ranked future events correctly on average in {focus["cox"]["truth"]:.2%} of test pairs. Direct linear ranking with equal weight per eligible event reached {b["truth"]:.2%}. Its mean change was **{delta(p["mean"])}** in concordance (simultaneous 95% Monte Carlo interval **{band(p)}**). The comparison favours Cox by a small amount. The planned improvement was +0.005.

**The same change in training objective helped the small neural network.** Direct ranking gained {delta(neural["mean"])} over neural Cox ({band(neural)}). It still trailed linear Cox by {abs(main["neural_vs_cox"]["mean"]):.5f}. These findings apply to the fixed architecture, optimization settings and fictional data tested here. They leave open how other networks would perform.

[Protocol](../docs/ranking_protocol.md) · [Worked example and prior work](../docs/ranking_sources.md) · [All 11 comparisons](ranking_contrasts.csv) · [Learning curves](ranking_curves.csv)

## Same reviews, five ways to learn

For each draw, eight principal components were learned from 10,000 unlabelled fictional profiles. A separate training pool contained 62 profiles. Reviewing one released either an event time or the end of observation without an event. **A censored record cost one review too.** Every model received the same paid outcomes at a given checkpoint. We saved the fits before evaluating them on 2,000 separate test profiles in each condition.

A Cox loss compares the event with its whole risk set. Pairwise losses compare the event with one later observation at a time. Uniform weighting lets early events with many comparisons count more. Balancing gives every event with at least one later comparison the same total influence on the loss. The two neural models share the same eight hidden units, 80 parameters, initialization and 48 optimization steps. No settings were selected on these results.

{models(focus)}

The table uses **38 feature-only reviews**. The selector sees the pool's measurements and ignores outcomes when choosing the next record. C awards one point for ranking a pair correctly and half a point for a tie. Complete C uses all simulated event times. Observed C uses only pairs whose earlier follow-up ended in an observed event. This secondary difference for balanced versus Cox was {delta(paired["observed"]["mean"])} (pointwise 95% interval {band(paired["observed"])}). C measures ordering. It cannot tell someone their probability of developing cancer.

![Paired changes in concordance with individual thresholds and simultaneous intervals](ranking_ranking.svg)

## What passed the planned tests?

{evidence(data)}

Terms without “neural” refer to linear models. Unless specified, both sides use 38 feature-only reviews and complete event times. The pooled comparison applies the earlier [pooled selector](../docs/forecast_protocol.md) to both models. The interaction subtracts the balanced-minus-Cox gain under random selection from the gain under feature-only selection.

Each interval uses one paired average over 12 conditions per independent draw, with a Student critical value adjusted by Bonferroni across 11 comparisons. “Above” requires the whole interval above the target. “Below” requires the whole interval below it. “Unclear” includes the threshold. The last column compares the interval with zero, an independent question from clearing a stated target. Thresholds describe a simulation research goal. They have no clinical interpretation.

- **Weighting mattered.** Balanced linear ranking improved on uniform pairs by {delta(main["uniform"]["mean"])}. This only establishes an advantage within the two linear pair losses. The area difference against Cox across the seven budgets remains uncertain.
- **The neural comparison did not clear all three criteria.** Ranking helped within the network, while both comparisons against linear models favoured the linear models. The linear and neural models also use different penalties and optimizers, so this experiment cannot isolate network size as the cause.
- **Review savings remain unresolved.** Balanced ranking at 38 reviews gained {delta(main["random"]["mean"])} over random selection, with a lower limit of {delta(main["random"]["low"])} against the +0.005 target. The lower limits against balanced ranking and Cox at all 62 reviews were {delta(main["full"]["low"])} and {delta(main["full_cox"]["low"])}. Both extend past the tolerated loss of 0.010. The interaction is unresolved too.

## How much information did the reviews buy?

{learning(curves)}

The first three budgets use common random prefixes. The intermediate rows use feature-only selection. The last uses all records. “Events” counts observed events, “anchors” counts events with at least one later record, and “pairs” counts known orderings. These are means over 4,800 matched draw and condition combinations at each budget. At 38 reviews, {b["pairs"]:.1f} pairs came from just **{b["anchors"]:.2f} anchors** on average. The comparisons reuse records. Treating each comparison as an independent training example would overstate the information available.

Fewer than three events or no comparable pairs trigger a constant prediction for all five methods, with C = 0.5. The constant counts refer to subsets. These cases remain in every mean. At 38, balanced ranking beat Cox in {paired["truth"]["wins"]:,} matched conditions, tied in {paired["truth"]["ties"]:,} and lost in {paired["truth"]["losses"]:,}. These are descriptive counts. Statistical uncertainty uses {N} independent draws.

## What changed across conditions?

{settings(data)}

These means are descriptive. Each row uses 38 feature-only reviews. Noise alters the measurements. The artificial group occurs with 5% probability when enabled and changes both measurements and event rates. Short selective follow-up depends on a latent risk factor. Short independent follow-up uses an independent clock with the same marginal distribution. The [generator specification](../docs/blend_protocol.md) defines all shifts. These are matched scenarios under one simulator, with no evidence about human subgroups.

## What this changes

Retain the simple benchmark and archive these draws for reporting. If pursuing neural models, use fresh evaluation draws and separate the effect of regularization from the training loss. Choose architecture settings on development draws only. A larger study of neural capacity should include an unchanged linear comparator and report how often sparse follow-up makes a model unusable.

The study reuses the earlier generator and gives equal weight to 12 designed conditions. The intervals measure Monte Carlo error under those assumptions. They cannot establish generalization to human cohorts, calibrated transformation risk or savings in clinical annotation. The [independent validation requirements](VALIDATION_READINESS.md) remain open. No biological records entered this experiment.

## Reproduction and audit

There were **{data["subsets"]:,}** reviewed subsets including **{data["constant"]:,}** constant cases. Across five models that gives {(data["subsets"] - data["constant"]) * 5:,} supported fits, {data["constant"] * 5:,} constant predictions and {data["subsets"] * 10:,} concordance values across the two endpoints. The existing linear Cox solver needed {data["retries"]} retries on the same objective. All planned draws are included.

- `make ranking WORKERS=6` reruns the experiment, builds the report and verifies it. `make ranking-report` regenerates artifacts from local results.
- `make ranking-verify WORKERS=6` checks the [configuration](../configs/ranking.json), hashes, paid histories, training support and linear gradients. It rescores all saved models, refits draws 1, 100, 200, 300 and 400, and compares the exports byte for byte.
- `make ranking-audit` runs a [second calculation](../scripts/audit_ranking.py) from the [score ledger](ranking_results.csv) and [comparison table](ranking_contrasts.csv) using only Python's standard library.

The [learning curves](ranking_curves.csv) include both endpoints, Monte Carlo standard errors and training support. The [matched comparisons](ranking_paired.csv) give pointwise, unadjusted intervals against linear Cox at each checkpoint. The key `all` averages equally across conditions within a draw. `static` means feature-only selection, `prefix` means common initial reviews and `full` means all 62 records. In the score ledger `failed` denotes the planned constant fallback. The [analysis](../src/oncopredict/ranking_analysis.py) and [decision rules](../src/oncopredict/ranking_stats.py) are separate from [training](../src/oncopredict/ranking.py).
"""


def run(verify=False, workers=5):
    data = analyze(verify, workers)
    data["hashes"].update(report=sha(Path(__file__)), figure=sha(Path(ranking_figure.__file__)))
    folder = ROOT / "reports"
    artifacts = {
        OUT / "summary.json": (
            json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + "\n"
        ).encode(),
        folder / "RANKING.md": report(data).encode(),
        folder / "ranking_ranking.svg": ranking_figure.plot(data).encode(),
        folder / "ranking_results.csv": (OUT / "results.csv").read_bytes(),
        **{
            folder / f"ranking_{k}.csv": csv_bytes(data[k])
            for k in ("contrasts", "curves", "paired")
        },
    }
    for path, content in artifacts.items():
        if verify:
            require(path.read_bytes() == content, f"Changed artifact {path.name}")
        else:
            path.write_bytes(content)
    print(
        "Verified" if verify else "Wrote", len(artifacts), "Step 18 artifacts.", data["decisions"]
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--workers", type=int, default=5)
    args = parser.parse_args()
    run(args.verify, args.workers)
