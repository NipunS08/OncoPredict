"""Export and verify the development choice, paired results, figures and teaching notes."""

import argparse
from pathlib import Path

from . import hybrid_figure as figure
from .active import csv_bytes
from .active_report import delta, row
from .hybrid import LOCK, OUT, json_bytes
from .hybrid_analysis import EVENT_BANDS, analyze
from .hybrid_stats import BUDGETS, DEV, EVAL, MODELS, B
from .pretraining import require, sha
from .synthetic import ROOT

NAMES = {
    "cox": "Linear Cox",
    "balanced": "Linear, balanced ranking",
    "original": "Original network, eight units",
    "strong": "Stronger penalty, eight units",
    "narrow": "Four units, lighter penalty",
    "compact": "Four units, stronger penalty",
    "dropout": "Dropout, eight units",
    "early": "Early stopping, eight units",
    "deep": "Two layers, four units each",
    "residual": "Hybrid, Cox plus two layers",
    "ensemble": "Three networks, stronger penalty",
}


def band(r):
    return f"{delta(r['low'])} to {delta(r['high'])}"


def model_table(data, curves):
    development = data["choice"]["means"]
    out = [
        row("Method", "Development C", "Evaluation C", "Change from Cox", "Observed C"),
        row("---", "---:", "---:", "---:", "---:"),
    ]
    for name in MODELS:
        r = curves[38, name]
        label = NAMES[name]
        if name == data["choice"]["selected"]:
            label = f"**{label}**"
        out.append(
            row(
                label,
                f"{development[name]:.5f}",
                f"{r['truth']:.5f}",
                delta(r["minus_cox"]) if name != "cox" else "Reference",
                f"{r['observed']:.5f}",
            )
        )
    return "\n".join(out)


def comparison_table(main):
    out = [
        row("Comparison", "Mean change", "Simultaneous 95% interval", "Target", "Decision"),
        row("---", "---:", "---:", "---:", "---"),
    ]
    for key, label in figure.LABELS.items():
        r = main[key]
        out.append(row(label, delta(r["mean"]), band(r), delta(r["threshold"]), r["verdict"]))
    return "\n".join(out)


def budget_table(data, curves):
    out = [
        row(
            "Reviews",
            "Mean events",
            "Constant",
            "No split",
            "Usable split",
            "Shorter fit",
            "Cox",
            "Original",
            "Hybrid",
        ),
        row(*["---:"] * 9),
    ]
    for b, r in zip(BUDGETS, data["stopping"], strict=True):
        out.append(
            row(
                b,
                f"{curves[b, 'cox']['events']:.2f}",
                *(f"{r[k]:,}" for k in ("constant", "fallback", "eligible", "shorter")),
                *(f"{curves[b, k]['truth']:.5f}" for k in ("cox", "original", "residual")),
            )
        )
    return "\n".join(out)


def event_table(data):
    table = {(r["events"], r["model"]): r for r in data["events"]}
    out = [
        row(
            "Events",
            "Subsets",
            "Distinct draws",
            "Usable split",
            "Cox",
            "Original",
            "Stronger penalty",
            "Hybrid",
            "Hybrid − Cox",
        ),
        row("---", *["---:"] * 8),
    ]
    for label, _, _ in EVENT_BANDS:
        r = table[label, "residual"]
        if r["subsets"]:
            values = [
                f"{table[label, m]['truth']:.5f}" for m in ("cox", "original", "strong", "residual")
            ]
            diff = delta(r["minus_cox"])
        else:
            values = ["—"] * 4
            diff = "—"
        out.append(
            row(
                label.replace("-", "–"),
                f"{r['subsets']:,}",
                r["draws"],
                f"{r['eligible']:,}",
                *values,
                diff,
            )
        )
    return "\n".join(out)


def report(data):
    curves = {(r["budget"], r["model"]): r for r in data["curves"] if r["condition"] == "all"}
    main = {r["contrast"]: r for r in data["contrasts"]}
    base, hybrid, original = (curves[38, k] for k in ("cox", "residual", "original"))
    p = main["primary"]
    stop = data["stopping"][B]
    counts = data["totals"]
    pairs, fix, harm = (counts[k] for k in ("pairs", "corrected", "new_errors"))
    changes = fix + harm
    require(
        data["choice"]["selected"] == "residual"
        and p["high"] < 0
        and main["area"]["high"] < 0
        and not any(data["decisions"].values())
        and all(main[k]["verdict"] == "above" for k in ("penalty", "recovery", "dropout", "skip"))
        and all(main[k]["verdict"] == "below" for k in ("depth", "early", "compact"))
        and all(main[k]["verdict"] == "unclear" for k in ("width", "full", "linear", "ensemble"))
        and harm > fix
        and changes > 0,
        "Revisit the interpretation of the capacity experiment",
    )
    return f"""# Step 19 · Can a small neural network improve on linear Cox?

**Keep linear Cox as the benchmark.** At 38 reviews, a model that added a neural correction to Cox achieved **{hybrid["truth"]:.5f}** concordance on fresh simulations. Cox alone achieved **{base["truth"]:.5f}**. The paired change was **{delta(p["mean"])}** (simultaneous 95% Monte Carlo interval {band(p)}). The planned gain was +0.005. The estimated disadvantage is small and the evidence is specific to this simulator.

**Stronger regularization helped the original network.** On these same draws, the Step 18 architecture scored {original["truth"]:.5f}. Increasing its weight penalty alone raised concordance by {main["penalty"]["mean"]:.5f}. The selected hybrid gained {main["recovery"]["mean"]:.5f} over the original network. Both still ranked events less accurately than linear Cox.

[Protocol](../docs/hybrid_protocol.md) · [Mathematics and prior studies](../docs/hybrid_sources.md) · [Development choice](hybrid_selection.json) · [All comparisons](hybrid_contrasts.csv) · [Earlier benchmark](RANKING.md)

## What did the development stage choose?

We compared nine neural approaches and two fixed linear references. In 100 development draws at 38 reviews, the highest-scoring neural candidate was the **hybrid**. It first fits a ridge Cox model on paid follow-up, freezes its score and then learns an additive correction from two layers of four tanh units. We saved the selection and the hashes of its supporting files before the first evaluation draw.

We then fit all 11 methods on 400 new draws. The primary comparison kept the selected method fixed. Every method within a draw, condition and budget received the same records, selected using measurements alone. Each review revealed either an observed event time or the end of follow-up without an observed event. Both cost one review.

{model_table(data, curves)}

Each draw used 10,000 unlabelled fictional source profiles to estimate eight standardized principal components, 62 training profiles and 2,000 separate test profiles. The 12 matched conditions cross follow-up length and selectivity, measurement noise and a simulated subgroup. [The generator](../docs/blend_protocol.md) defines all changes. The development and evaluation columns refer to different draws. Compare methods **within** a column. Step 18 estimates came from another set of draws.

Concordance (C) is the fraction of pairs ordered correctly, with half credit for a tie. Higher scores predict earlier events. Development and evaluation C use all simulated event times. The final column uses only orderable pairs from recorded evaluation follow-up. This secondary score changes the hybrid-minus-Cox difference to {delta(hybrid["observed"] - base["observed"])}. Neither score estimates an individual's probability of developing cancer.

![Paired model performance differences, with simultaneous Monte Carlo intervals](hybrid_comparisons.svg)

## Which changes helped?

- **Weight penalty.** Moving from 0.02 to 0.10 improved the eight-unit model by {delta(main["penalty"]["mean"])}. A 20% dropout rate also helped the original network ({delta(main["dropout"]["mean"])}). These were separate changes.
- **Width and depth.** Halving the width had an uncertain effect under the lighter penalty and reduced performance under the stronger one. Adding the second layer to the strongly penalized four-unit model changed C by {delta(main["depth"]["mean"])}.
- **Linear contribution.** Giving the two-layer model an existing Cox score improved its performance by {delta(main["skip"]["mean"])}. The reverse question matters most here. Starting with Cox, did the neural correction help? The primary result favours Cox alone.
- **Stopping and averaging.** The specified early-stopping rule lost {abs(main["early"]["mean"]):.5f} compared with the original network. The gain from averaging three strongly penalized networks over using one remains uncertain.
- **Review budget.** The hybrid at 38 reviews trailed Cox at 62 by {abs(main["full"]["mean"]):.5f}. The interval crosses the allowed loss of 0.010, so we cannot claim that 24 reviews were saved within the planned tolerance.

{comparison_table(main)}

Each row uses complete simulated times and 38 reviews unless specified. First subtract within matched conditions, then average the 12 differences within each draw. The interval uses the standard deviation of 400 independent draw means divided by 20, with a Student critical value adjusted across all 13 comparisons. The area comparison averages trapezoids over actual review counts from 4 to 62. “Above” and “below” require the entire interval on that side of the target. “Unclear” includes the target. A negative target allows a limited loss.

Advancing a replacement required the primary, area, original-network and linear-ranking comparisons to clear their targets together. Only the comparison with the original network passed among those four. The procedure fixes the selected network in advance. It leaves uncertainty about repeating the development search itself unmeasured.

## How many recorded events supported training?

![Early stopping feasibility and model changes against Cox across the seven review budgets](hybrid_support.svg)

{budget_table(data, curves)}

Each row includes all 4,800 matched subsets at that budget. The constant, no-split and usable-split columns partition the row. Fewer than three events or no comparable pair gave a constant prediction with C = 0.5 for every model. A supported fit with an unusable validation split received all 48 training updates. “Shorter fit” counts the usable splits that chose fewer than 48 updates.

At 38 reviews we reserved 10 paid records for validation and used 28 to fit the internal model. Of {stop["eligible"]:,} usable splits, {stop["step_8"]:,} chose the first checkpoint after eight updates. The chosen duration was then applied to all 38 records. Sparse validation outcomes may make the checkpoint choice noisy. This experiment alone cannot identify the cause of the loss. [Full checkpoint counts](hybrid_stopping.csv)

### Holding the review count at 38

{event_table(data)}

A draw can contribute to several rows through different follow-up conditions. These are descriptive means conditional on an observed outcome count. Follow-up, measurement quality and the underlying risk distribution can all affect the rows. They do not establish a causal threshold for how many events a neural model needs. [All models by event count](hybrid_events.csv)

## Which rankings did the neural correction change?

This **exploratory analysis** was added after inspecting the main results. We counted every complete test pair whose order changed between Cox and the selected hybrid at 38 reviews. Across the matched tests, the correction changed **{changes / pairs:.2%}** of the orders. Among those changes, **{fix / changes:.2%}** fixed an error and **{harm / changes:.2%}** introduced one. That small imbalance explains the negative mean difference.

Per 10,000 test pairs, about {10000 * fix / pairs:.1f} errors were corrected and {10000 * harm / pairs:.1f} were introduced. The counts reuse profiles many times. The primary interval still uses 400 draws. At the level of entire draw-condition comparisons, the hybrid won {data["wins"]:,}, tied {data["ties"]:,} and lost {data["losses"]:,}. [Reversal counts](hybrid_reversals.csv) · [Derivation](../docs/hybrid_sources.md#reading-the-exploratory-reversal-count)

## Implications for OncoPredict

Keep linear Cox as the reference. Retain the stronger-penalty network as a comparison for later transfer experiments. Before considering a biological encoder, establish that its input representation is compatible with the source assay and that its pretraining data can be checked for overlap. Use fresh evaluation data for future choices. These draws are reserved for reporting.

The findings describe one synthetic generator and one fixed selection policy. Complete event times are available by construction, including in the separate development comparisons. The results cannot establish performance on people, review savings in real cohorts, calibrated cancer risk or individual-cell transformation. [Independent biological validation](VALIDATION_READINESS.md) remains open.

## Reproducibility

The [configuration](../configs/hybrid.json) and local protocol were fixed before development. No public registration took place. The linear Cox solver retried {data["retries"][DEV]} fit in development and {data["retries"][EVAL]} in evaluation, always using the same objective. The ledgers retain every planned draw, including constant cases.

- `make hybrid WORKERS=6` runs development, locks the choice, runs evaluation and generates and verifies all exports. Use `make hybrid-report` to rebuild from the saved archives.
- `make hybrid-verify WORKERS=6` checks input and archive hashes, replays paid histories, verifies the linear gradients and stopping decisions, rescores both stages and fully refits three development draws and five evaluation draws.
- `make hybrid-audit` uses a [separate standard-library calculation](../scripts/audit_hybrid.py) to recover the selection and all 13 contrasts from the [development](hybrid_development.csv), [evaluation](hybrid_results.csv) and [comparison](hybrid_contrasts.csv) tables.

[Learning curves by condition](hybrid_curves.csv) · [Network code](../src/oncopredict/hybrid_net.py) · [Two-stage fitting](../src/oncopredict/hybrid.py) · [Statistics](../src/oncopredict/hybrid_stats.py) · [Verification](../src/oncopredict/hybrid_verify.py)

In the tables, `all` averages conditions within a draw. `truth` means complete event times and `observed` uses recorded follow-up. `failed` marks the constant fallback, `eligible` marks a usable internal split, and `epochs` is the selected full-data training duration, zero for constant cases. In the model keys `residual` means the hybrid.
"""


def run(verify=False, workers=5):
    data = analyze(verify, workers)
    data["hashes"].update(report=sha(Path(__file__)), figure=sha(Path(figure.__file__)))
    folder = ROOT / "reports"
    artifacts = {
        OUT / "summary.json": json_bytes(data),
        folder / "HYBRID.md": report(data).encode(),
        folder / "hybrid_comparisons.svg": figure.contrasts(data).encode(),
        folder / "hybrid_support.svg": figure.budgets(data).encode(),
        folder / "hybrid_selection.json": LOCK.read_bytes(),
        folder / "hybrid_development.csv": (OUT / DEV / "results.csv").read_bytes(),
        folder / "hybrid_results.csv": (OUT / EVAL / "results.csv").read_bytes(),
        **{
            folder / f"hybrid_{k}.csv": csv_bytes(data[k])
            for k in ("contrasts", "curves", "stopping", "events", "reversals")
        },
    }
    for path, content in artifacts.items():
        if verify:
            require(path.read_bytes() == content, f"Changed artifact {path.name}")
        else:
            path.write_bytes(content)
    print(
        "Verified" if verify else "Wrote", len(artifacts), "Step 19 artifacts.", data["decisions"]
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--workers", type=int, default=5)
    args = parser.parse_args()
    run(args.verify, args.workers)
