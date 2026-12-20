"""Explain the near-zero mean without treating the same simulations as a new test."""

import argparse
import csv
from math import isclose

from .active_report import delta, row
from .decomposition import REPORTS
from .decomposition import run as recount
from .pretraining import require


def crosscheck(records):
    """Match all 39 descriptive rows to the earlier, separately computed summaries."""

    def key(r):
        return tuple(str(r[field]) for field in ("condition", "noise", "rare", "budget"))

    with (REPORTS / "blend_paired.csv").open() as stream:
        paired = {
            key(r): r
            for r in csv.DictReader(stream)
            if r["reference"] == "pooled" and r["metric"] == "truth"
        }
    with (REPORTS / "blend_curves.csv").open() as stream:
        curves = {key(r): r for r in csv.DictReader(stream) if r["policy"] == "blend"}
    require(len(records) == len(curves) == len(paired) == 39, "Incomplete comparison")
    for r in records:
        p, c = paired.pop(key(r)), curves.pop(key(r))
        require(
            all(
                isclose(r[f], float(p[f]), abs_tol=1e-14, rel_tol=0)
                for f in ("low", "mean", "high")
            )
            and all(r[f] == int(p[f]) for f in ("wins", "ties", "comparisons"))
            and r["comparisons"] - r["different_sets"] == int(c["same_set_pooled"])
            and isclose(
                r["mean_replaced"] + float(c["overlap_pooled"]), r["budget"] - 13, abs_tol=1e-13
            )
            and round(r["large_loss_rate"] * r["comparisons"]) == int(p["large_losses"]),
            "Step 17 disagrees with the prior review experiment",
        )
    with (REPORTS / "blend_contrasts.csv").open() as stream:
        primary = next(r for r in csv.DictReader(stream) if r["contrast"] == "pooled")
    require(
        isclose(float(primary["mean"]), records[1]["mean"], abs_tol=1e-14, rel_tol=0)
        and float(primary["high"]) < float(primary["threshold"]),
        "Primary claim changed",
    )
    return primary


def figure(rows):
    ink, muted, amber, teal, edge = "#14363a", "#496364", "#aa5018", "#006c60", "#d9e5e0"
    out = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1050" height="530" viewBox="0 0 1050 530" role="img" aria-labelledby="title desc">',
        '<title id="title">Gains and losses relative to pooling nearly cancel</title>',
        '<desc id="desc">Horizontal bars show the mean contributions from losses and gains per thousand ranked pairs at 25, 38 and 50 reviews. At 38 the blend gains about 1.95 and loses about 1.93, for a net gain near 0.02.</desc>',
        '<rect width="1050" height="530" fill="#f6f7f2"/>',
        '<g font-family="Helvetica Neue,Arial,sans-serif">',
    ]

    def label(x, y, value, size=17, weight=400, color=ink, anchor="start"):
        out.append(
            f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" font-weight="{weight}" text-anchor="{anchor}">{value}</text>'
        )

    label(35, 39, "ONCOPREDICT   /   17     •     SYNTHETIC STUDY", 14, 700, teal)
    label(35, 85, "The blend’s gains and losses nearly cancel", 32, 700)
    label(
        35,
        118,
        "Change in correctly ordered pairs per 1,000 compared with pooling, averaged over 800 draws.",
        18,
        400,
        muted,
    )
    label(35, 177, "Reviews", 16, 600)
    label(330, 177, "Losses", 17, 600, amber, "middle")
    label(633, 177, "Gains", 17, 600, teal, "middle")
    label(886, 177, "Net", 16, 600, ink, "end")
    label(1013, 177, "Absolute", 16, 600, ink, "end")
    out.append('<rect x="20" y="270" width="1010" height="78" rx="10" fill="#e2efe9"/>')
    for j in range(-2, 3):
        px = 480 + j * 105
        out.append(
            f'<path d="M{px} 197 V421" stroke="{muted if j == 0 else edge}" stroke-width="1.5"/>'
        )
        label(px, 443, str(j).replace("-", "−"), 15, 400, muted, "middle")
    for i, r in enumerate(rows):
        y = 227 + 82 * i
        label(47, y + 7, r["budget"], 23, 600)
        for side, field, color in [(-1, "negative_part", amber), (1, "positive_part", teal)]:
            value = 1000 * r[field]
            size = value * 105
            start = 480 - size if side < 0 else 480
            out.append(
                f'<rect x="{start:.3f}" y="{y - 13}" width="{size:.3f}" height="26" fill="{color}" rx="3"/>'
            )
            label(
                480 + side * (size + 10),
                y + 6,
                f"{value * side:+.3f}".replace("-", "−"),
                16,
                600,
                color,
                "end" if side < 0 else "start",
            )
        label(886, y + 6, f"{r['mean'] * 1000:+.3f}".replace("-", "−"), 18, 700, ink, "end")
        label(1013, y + 6, f"{r['mean_abs'] * 1000:.3f}", 18, 600, ink, "end")
    label(
        35,
        482,
        "Net change subtracts the loss magnitude from the gain. Absolute change adds the two magnitudes.",
        17,
        500,
    )
    label(
        35,
        507,
        "Each comparison counts once, including ties. Values are rounded independently. All event times are simulated.",
        15,
        400,
        muted,
    )
    return "\n".join([*out, "</g></svg>", ""])


def report(rows, primary):
    m = rows[1]
    total = m["comparisons"]
    same = total - m["different_sets"]
    scores = [
        row(
            "Reviews",
            "Different sets",
            "Mean replacements",
            "Wins",
            "Ties",
            "Losses",
            "Mean ΔC",
            "Mean absolute ΔC",
        ),
        "|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    bands = [
        row(
            "Reviews",
            "Mean ΔC, pointwise 95% interval",
            "Mean absolute ΔC, pointwise 95% interval",
            "Mean ΔC when sets differ",
            "Mean absolute ΔC when sets differ",
        ),
        "|---:|---:|---:|---:|---:|",
    ]
    for r in rows:
        scores.append(
            row(
                r["budget"],
                f"{r['different_sets']:,} ({r['disagreement_share']:.1%})",
                f"{r['mean_replaced']:.3f}",
                *[f"{r[k]:,}" for k in ("wins", "ties", "losses")],
                delta(r["mean"]),
                f"{r['mean_abs']:.5f}",
            )
        )
        bands.append(
            row(
                r["budget"],
                f"{delta(r['low'])} to {delta(r['high'])}",
                f"{r['abs_low']:.5f} to {r['abs_high']:.5f}",
                delta(r["conditional_mean"]),
                f"{r['conditional_abs']:.5f}",
            )
        )
    counts = "\n".join(scores)
    intervals = "\n".join(bands)
    return f"""# Step 17 · What does the average hide?

**19 December 2026 · Exploratory analysis of the frozen synthetic experiment**  
[Open the offline explorer](OncoPredict.html) · [Worked example](../docs/decomposition_math.md) · [All 39 comparisons](decomposition_decomposition.csv) · [Original study](BLEND.md)

**The two selectors often picked different records. Neither had a consistent advantage large enough to justify switching to the blend.** At 38 reviews, their mean difference in concordance was {delta(m["mean"])}. The average size of the change, ignoring direction, was {m["mean_abs"]:.5f}. That is about {m["mean_abs"] * 1000:.2f} correctly ordered pairs per thousand in either direction. The score alone cannot tell us which pairs switched order.

![Diverging plot of mean losses and gains from blending compared with pooling](decomposition_balance.svg)

## What happened at 38 reviews?

All selectors start with the same 13 records and choose another 25. Pooling gives each candidate a common estimate of the chance of observing an event. The blend adjusts that estimate using the past accuracy of individual forecasts. Both then fit the same ridge Cox model. The score is concordance on complete simulated test times, with half credit for tied predictions.

1. **Same choices.** In {same:,} of {total:,} comparisons, both selectors picked exactly the same records. Their final training data and predictions were identical.
2. **Different choices.** In {m["different_sets"]:,} comparisons they picked different sets. The blend won {m["wins"]:,}, lost {m["losses"]:,} and tied {m["ties"] - same:,}. The mean absolute change among these comparisons was {m["conditional_abs"]:.5f}. The signed mean was {delta(m["conditional_mean"])}.
3. **Opposing changes.** Gains added {m["positive_part"] * 1000:.3f} correctly ordered pairs per thousand, averaged over all comparisons. Losses removed {m["negative_part"] * 1000:.3f}. Their difference was {m["mean"] * 1000:+.3f} per thousand. More wins can coexist with a tiny net gain when losses are larger on average.
4. **Larger swings.** In {round(total * m["large_gain_rate"]):,} comparisons the gain exceeded 0.020 concordance. In {round(total * m["large_loss_rate"]):,} the loss exceeded 0.020. These cutoffs describe the simulation and have no clinical meaning.

## Does this depend on the budget?

{counts}

At each budget there are {total:,} paired comparisons. A replacement counts one record selected by the blend that pooling did not select. Mean replacements include identical sets. With more reviews, fewer unreviewed choices remain. At 62, both selectors must agree. At the first three checkpoints they share the same random start. At 25, 38 and 50 reviews, the mean absolute changes decrease even though disagreement is most frequent at 38.

{intervals}

The unit of uncertainty is one draw. For each of 800 independent draws, calculate differences within each of 12 matched conditions. Average those differences for the signed analysis, and average their magnitudes for the absolute analysis. The intervals use a Student multiplier with 799 degrees of freedom for each mean separately. Conditioning on different sets is descriptive. It cannot estimate the causal effect of replacing a record.

## What the evidence supports

The absolute change is a measure of variation. A method can have a large absolute change and improve nothing on average. Even equal concordance scores need not imply equal predictions. The observed pattern provides no rule for identifying a favourable pool before reviewing its records.

We examined this question after seeing the [Step 15 results](BLEND.md). The simulation draws, targets and coefficients were reused. The planned comparison remains {delta(m["mean"])} with a simultaneous 95% interval of {delta(float(primary["low"]))} to {delta(float(primary["high"]))}, below the +0.005 target. **Keep the simpler benchmarks.** Additional tuning requires new evaluation draws. The [external data audit](LEADS.md) still precludes a claim about patient performance or real review savings.

## Reproduction

- `make decomposition` checks the [frozen ledger](blend_results.csv), reconstructs the differences and rebuilds this report and figure. `make decomposition-verify` checks the saved bytes.
- [Calculation](../src/oncopredict/decomposition.py) validates the order of all 182,400 scores, the budget and record overlap. [Report checks](../src/oncopredict/decomposition_report.py) compare all 39 summaries with the earlier [paired results](blend_paired.csv) and [coverage counts](blend_curves.csv).
- In the explorer, select a condition and a budget, then open **Trade-offs**. This panel always compares the blend with pooling on complete simulated times. The earlier decision thresholds remain fixed.
"""


def run(verify=False):
    records = recount(verify=verify)
    primary = crosscheck(records)
    rows = records[:3]
    for name, content in (
        ("DECOMPOSITION.md", report(rows, primary)),
        ("decomposition_balance.svg", figure(rows)),
    ):
        p = REPORTS / name
        if verify:
            require(p.read_bytes() == content.encode(), f"Step 17 artifact differs: {name}")
        else:
            p.write_bytes(content.encode())
    print("Verified" if verify else "Built", "39 summaries, paired comparisons, figure and report.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    run(parser.parse_args().verify)
