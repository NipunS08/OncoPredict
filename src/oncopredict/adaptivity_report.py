"""Report the eight fixed stresses and keep the supplementary control separate."""

import argparse
import json
from pathlib import Path

from .active_report import band, delta, row
from .adaptivity import FACTORS, OUT, POLICIES, ROOT, SCENARIOS, N, csv_bytes, require, sha
from .adaptivity_analysis import GROUPS, TOTAL, analyze
from .adaptivity_followup import PATH, read_summary

ORDER = ("000", "100", "001", "101", "010", "110", "011", "111")
LABELS = {
    "000": "Baseline",
    "001": "Rare subgroup",
    "010": "Short selective follow-up",
    "011": "Selective + subgroup",
    "100": "Noise",
    "101": "Noise + subgroup",
    "110": "Noise + selective",
    "111": "All three",
    "noise": "Noise",
    "rare": "Rare subgroup",
    "selective": "Short selective follow-up",
}
PAIR_TYPES = ("Two subgroup members", "Two other profiles", "One from each")
CONTROL = {"base": "Original", "independent": "Short independent", "selective": "Short selective"}


def interval(r):
    return f"{delta(r['low'])} to {delta(r['high'])}"


def chart(family):
    """One aligned scale and a readable numeric column. Units are pairs per thousand."""

    def position(value):
        require(-0.0105 <= value <= 0.0055, "Effect outside the display range")
        return 302 + 34000 * (value + 0.010)

    def number(value):
        return f"{value * 1000:+.2f}".replace("-", "−")

    require(set(ORDER) == set(SCENARIOS), "Missing stress condition")
    lines = [
        '<svg xmlns="http://www.w3.org/2000/svg" role="img" aria-labelledby="title desc" viewBox="0 0 1170 730">',
        '<title id="title">What did adapting the review order add?</title>',
        '<desc id="desc">Mean change in correctly ranked pairs per thousand for adaptive minus feature-only selection. All eight upper bounds fall below five. All four intervals under shorter selective follow-up lie below zero.</desc>',
        '<rect width="1170" height="730" fill="#fbfcff"/>',
        '<g font-family="system-ui, sans-serif" fill="#142f46">',
        '<text x="28" y="44" font-size="27" font-weight="700">What did adapting the review order add?</text>',
        '<text x="28" y="77" font-size="17">Correctly ranked pairs per 1,000 · Adaptive minus feature-only · 38 of 62 reviews · 800 matched simulations</text>',
        '<rect x="16" y="136" width="1138" height="219" rx="8" fill="#eaf4f4"/>',
        '<rect x="16" y="370" width="1138" height="219" rx="8" fill="#f8efea"/>',
        '<g font-size="15" font-weight="600">',
        '<text x="32" y="118">Profile measurements</text>',
        '<text x="854" y="118">Mean [simultaneous 95% interval]</text>',
        '<text x="32" y="163" fill="#006963">Original follow-up</text>',
        '<text x="32" y="397" fill="#8b451c">Short selective follow-up</text></g>',
    ]
    for tick in (-10, -7.5, -5, -2.5, 0, 2.5, 5):
        x = position(tick / 1000)
        ink = "#364f64" if tick == 0 else "#a06000" if tick == 5 else "#c8d3dc"
        label = f"{tick:+g}".replace("-", "−") if tick else "0"
        dash = ' stroke-dasharray="5 4"' if tick == 5 else ""
        lines.extend(
            [
                f'<path d="M{x} 136 V355 M{x} 370 V589" stroke="{ink}" stroke-width="{2 if tick in (0, 5) else 1}"{dash}/>',
                f'<text x="{x}" y="118" text-anchor="middle" font-size="15">{label}</text>',
            ]
        )
    for i, key in enumerate(ORDER):
        r = family[key]
        y = 201 + 44 * (i % 4) + (i // 4) * 234
        label = ("Standard", "Noise", "Rare subgroup", "Noise + rare subgroup")[i % 4]
        lo, mid, hi = (position(r[x]) for x in ("low", "mean", "high"))
        ink = "#006963" if i < 4 else "#9c431e"
        lines.extend(
            [
                f'<text x="32" y="{y + 6}" font-size="17">{label}</text>',
                f'<path d="M{lo:.2f} {y} H{hi:.2f} M{lo:.2f} {y - 6} v12 M{hi:.2f} {y - 6} v12" stroke="{ink}" stroke-width="3"/>',
                f'<circle cx="{mid:.2f}" cy="{y}" r="6.8" fill="{ink}" stroke="white" stroke-width="1.5"/>',
                f'<text x="854" y="{y + 6}" font-family="monospace" font-size="17">{number(r["mean"])} [{number(r["low"])}, {number(r["high"])}]</text>',
            ]
        )
    lines.extend(
        [
            '<path d="M34 613 v24" stroke="#a06000" stroke-width="3" stroke-dasharray="5 4"/>',
            '<text x="50" y="631" font-size="16">The dashed line marks the research target of five additional correct rankings per 1,000 pairs.</text>',
            '<text x="29" y="667" font-size="16">Intervals left of zero favour feature-only selection. The intervals cover the eight conditions and three switch effects jointly.</text>',
            '<text x="29" y="702" font-size="15" fill="#475e71">OncoPredict · Step 12 · Complete simulated event times · No clinical data</text>',
            "</g></svg>",
        ]
    )
    return "\n".join(lines) + "\n"


def tables(data):
    family, cases = data["family"], data["conditions"]
    parts = {
        k: [] for k in ("scores", "factors", "observed", "support", "rare", "groups", "control")
    }
    for key in ORDER:
        r, case = family[key], cases[key]
        stats = case["means"]
        diff = case["difference"]
        name = LABELS[key]
        parts["scores"].append(
            row(
                name,
                *[f"{stats[p]['truth']:.5f}" for p in POLICIES],
                delta(r["mean"]),
                interval(r),
            )
        )
        parts["observed"].append(
            row(
                name,
                f"{case['fraction_observed']:.1%}",
                *[f"{stats[p]['observed']:.5f}" for p in POLICIES],
                delta(diff["observed"]["mean"]),
            )
        )
        parts["support"].append(
            row(
                name,
                *[f"{stats[p]['events']:.2f}" for p in ("static", "proposed")],
                f"{case['overlap']:.1f}",
                " / ".join(str(stats[p]["failed"]) for p in POLICIES),
                diff["truth"]["wins"],
                diff["truth"]["losses"],
            )
        )
        if key[-1] == "1":
            parts["rare"].append(
                row(
                    name,
                    *[f"{stats[p]['rare_paid']:.2f}" for p in POLICIES[:-1]],
                    *[stats[p]["rare_missed"] for p in POLICIES[:-1]],
                )
            )
            for field, label in zip(GROUPS, PAIR_TYPES, strict=True):
                parts["groups"].append(
                    row(
                        name,
                        label,
                        f"{stats['static'][field]:.5f}",
                        f"{stats['proposed'][field]:.5f}",
                        delta(diff[field]["mean"]),
                        band(diff[field]),
                    )
                )
    for name in FACTORS:
        r = family[name]
        meaning = {"above": "Increased", "below": "Decreased", "unclear": "Unresolved"}
        parts["factors"].append(
            row(
                LABELS[name],
                delta(r["mean"]),
                interval(r),
                meaning[r["verdict"]],
            )
        )
    for k, label in CONTROL.items():
        c = data["control"]["cases"][k]
        parts["control"].append(
            row(
                label,
                f"{c['censor_mean']:.4f}",
                f"{c['events']:.2f}",
                f"{c['static']:.5f}",
                f"{c['proposed']:.5f}",
                delta(c["gain"]),
            )
        )
    return {k: "\n".join(v) for k, v in parts.items()}


def check_narrative(data):
    """Do not carry these empirical conclusions into a changed study."""
    f = data["family"]
    c = data["control"]["contrast"]["interval"]
    require(
        all(f[k]["verdict"] == "below" and f[k]["mean"] < 0 for k in SCENARIOS)
        and all(
            f[k]["high"] < 0 if k[1] == "1" else f[k]["low"] < 0 < f[k]["high"] for k in SCENARIOS
        )
        and f["selective"]["high"] < 0
        and all(f[k]["verdict"] == "unclear" for k in ("noise", "rare"))
        and c[0] < 0 < c[1]
        and all(
            v["means"]["full"]["truth"]
            > v["means"]["static"]["truth"]
            > v["means"]["random"]["truth"]
            for v in data["conditions"].values()
        )
        and all(
            v["means"]["proposed"]["events"] > v["means"]["static"]["events"]
            for v in data["conditions"].values()
        ),
        "Revisit conclusions before writing a changed report",
    )


def report(data):
    check_narrative(data)
    t = tables(data)
    cases = data["conditions"]
    all_on = cases["111"]
    group = all_on["means"]
    original = cases["000"]
    shift = data["family"]["selective"]
    control = data["control"]
    extra = control["contrast"]
    constant = sum(p["failed"] for v in cases.values() for p in v["means"].values())
    fallback = sum(p["fallback"] for v in cases.values() for p in v["means"].values())
    no_group = all_on["rare_absent"]
    return f"""# Step 12 · When does using earlier outcomes help select the next record?

**15 December 2026 · Synthetic survival study**  
[Protocol](../docs/adaptivity_protocol.md) · [Methods and sources](../docs/adaptivity_sources.md) · [All scores](adaptivity_results.csv) · [Paired comparisons](adaptivity_contrasts.csv) · [Supplementary control](../docs/adaptivity_followup.md)

**Use the feature-only selector as the default in the next simulation.** At the same 38-review budget it had the higher mean ranking score in all eight conditions. The adaptive rule fell clearly behind in the four conditions with short, selective follow-up. The other four differences remain uncertain around zero. All eight simultaneous upper bounds were below the preset gain of +0.005.

In [Step 11](ACTIVE.md), choosing records adaptively improved on random review. Here the feature-only rule also beat random review on average in every condition. The important comparison for deciding whether earlier outcomes help guide selection is adaptive against feature-only. **Full review still had the highest mean score in all eight conditions.** These simulations give no assurance that 38 reviews can replace 62.

![Adaptive minus feature-only concordance per thousand test pairs in all eight conditions](adaptivity_contrasts.svg)

## What did the models see?

A review opens a follow-up time and an event flag. It costs one record even when the event has yet to be observed at last follow-up. All three limited-budget methods started with the same 13 random records. Each chose 25 more from the same 62 profiles.

- **Random** continued the random order.
- **Feature-only** used the eight principal components of each profile and which profiles were already represented. It ignored outcomes when deciding whom to review next.
- **Adaptive** used the [Step 11 rule](../docs/active_method.md). After each review it updated its estimates of event and censoring rates to choose among profiles.
- **Full** included all 62 records. All four methods trained the same ridge Cox ranking model on the follow-up they acquired. The feature-only restriction applies to selection. Its final model also used the purchased outcomes.

For each of {N} fresh draws we fitted PCA on 10,000 fictional unlabelled source profiles and used 2,000 independent test profiles. We reused the same random streams across eight conditions within a draw. The switches added measurement noise, shortened follow-up more for higher values of one risk factor and introduced a 5% subgroup with shifted features and event rates. No named genes, patients or clinical measurements entered the study.

## Primary result · Ordering all simulated event times

The evaluator knows when every simulated event happens, including events hidden by censoring. Each score is the fraction of pairs for which the model gave the earlier event higher risk, with half credit for tied rankings. Higher is better. A score of 0.61 means about 61% of pairs were ordered correctly. It is not an individual's probability of developing cancer.

| Condition | Random 38 | Feature-only 38 | Adaptive 38 | Full 62 | Adaptive − feature-only | Simultaneous 95% interval |
|---|---:|---:|---:|---:|---:|---|
{t["scores"]}

The intervals quantify Monte Carlo uncertainty in the **average paired difference** over fresh draws from this generator. The family covers the eight differences above and three changes below with a Bonferroni adjustment. We used one paired value per draw and 799 degrees of freedom. The 6,400 conditions share draws. The independent sample size for each comparison is 800. The +0.005 research target represents five additional correct orderings per 1,000 pairs. No clinical margin was used.

### Which challenge changed the comparison?

For each switch we averaged the adaptive advantage over the four conditions with it on, then subtracted the corresponding average with it off in the same draw. Positive means more benefit from adapting. This is a change in the difference between selectors, separate from changes in the absolute performance of either model.

| Switch | Change in advantage | Simultaneous 95% interval | Relative advantage |
|---|---:|---|---|
{t["factors"]}

Short selective follow-up changed the relative score by **{delta(shift["mean"])}** ({interval(shift)}). The noise and rare-subgroup intervals include zero. A small change in relative advantage can coexist with substantial deterioration in both models.

## Additional check · Is the loss specific to who loses follow-up?

We designed this **after looking at the first eight conditions**. The main follow-up switch changes both the duration and dependence of censoring. On 800 additional matched draws with no extra measurement noise or subgroup, we compared two short censoring clocks with identical population distributions. One depends on the first risk factor. The other depends on an independent random value. The observed event count can still differ.

| Training follow-up | Mean censor time | Events in 62 | Feature-only 38 | Adaptive 38 | Difference |
|---|---:|---:|---:|---:|---:|
{t["control"]}

The adaptive advantage changed by **{delta(extra["mean"])}** from independent to selective shortening (ordinary 95% interval {band(extra)}). This interval spans zero. We cannot attribute the relative loss specifically to the dependence of follow-up on risk. We also cannot infer equal effects. The [additional protocol](../docs/adaptivity_followup.md), [scores](adaptivity_followup.csv) and [contrast](adaptivity_followup_contrast.csv) stay separate from the original 11 comparisons.

## Secondary checks

### Does the observed follow-up tell the same story?

[Step 11](ACTIVE.md) scored only pairs where the earlier follow-up ended in an event. This secondary analysis uses that definition. At baseline it includes {original["fraction_observed"]:.1%} of test pairs. Under short selective follow-up alone it includes {cases["010"]["fraction_observed"]:.1%}. A score can change simply because a different subset of pairs is observable.

| Condition | Pairs retained | Random 38 | Feature-only 38 | Adaptive 38 | Full 62 | Adaptive − feature-only |
|---|---:|---:|---:|---:|---:|---:|
{t["observed"]}

### What did each budget buy?

The adaptive rule acquired slightly more observed events on average in each condition. That did not translate into a better mean ranking. Overlap counts shared purchases among the 25 decisions after the identical starting records. Constant fits count draws with fewer than three events or no usable pair. They received C = 0.5. The four counts follow the order random, feature-only, adaptive and full. Wins and large losses compare adaptive with feature-only on all event times, out of {N} draws per row.

| Condition | Feature-only events | Adaptive events | Overlap / 25 | Constant fits | Adaptive wins | Loss > 0.020 |
|---|---:|---:|---:|---:|---:|---:|
{t["support"]}

### How often did the selectors miss the small subgroup?

The subgroup appeared in **{N - no_group} of {N}** training pools. The average pool contained {all_on["rare_pool"]:.2f} such profiles including the {no_group} pools with none. Group membership was hidden from both selection and fitting. The models could detect correlated features. The first three columns count the mean number reviewed per draw. The last three count pools where a method reviewed none despite having at least one available.

| Condition | Random | Feature-only | Adaptive | Random misses | Feature-only misses | Adaptive misses |
|---|---:|---:|---:|---:|---:|---:|
{t["rare"]}

With all three challenges, the feature-only rule missed every available subgroup member in {group["static"]["rare_missed"]} pools, compared with {group["proposed"]["rare_missed"]} for the adaptive rule. This is a descriptive property of one artificial group with a particular measurement shift.

### Which pairs contribute to the overall score?

A typical test pool here had {all_on["rare_test"]:.2f} subgroup members on average. Of {TOTAL:,} test pairs, the mean counts were {all_on["rare_pairs"]:,.0f} within the subgroup ({all_on["rare_pairs"] / TOTAL:.2%}), {all_on["common_pairs"]:,.0f} within the remaining profiles and {all_on["cross_pairs"]:,.0f} across groups. Each draw's overall concordance weights its three partition scores by the corresponding pair counts. This explains why the overall score gives little information about ranking two subgroup members. These supplementary intervals are pointwise 95% Monte Carlo intervals without multiplicity adjustment.

| Condition | Pair | Feature-only | Adaptive | Difference | 95% interval |
|---|---|---:|---:|---:|---|
{t["groups"]}

## Implications and limits

- Retain feature-only selection as a parsimonious benchmark for this simulation family. The adaptive rule would need new evidence on independent data to justify the extra modelling. No changes to the existing real-data benchmark follow from this result.
- Further investigation could vary the number of initially observed events at a fixed total budget, or isolate errors in the two auxiliary clocks. Either would need a new protocol. These results alone cannot identify why a selector underperformed.
- The assumptions include free access to all baseline profiles, one cost per reviewed outcome and no acquisition delay. The event process, noise levels and subgroup effect are artificial. The full event-time metric is available only in simulation. These experiments cannot establish patient-level validity, clinical safety, fair treatment of real subgroups or prediction of individual cell fate.

## Reproduce and inspect

Run `make adaptivity WORKERS=6` from the project root after setup. Use `make adaptivity-verify WORKERS=6` to check saved outputs without replacing them and `make adaptivity-audit` for the separate standard-library arithmetic check. No biological downloads or GPU are required.

- [Simulation](../src/oncopredict/adaptivity_data.py) and [runner](../src/oncopredict/adaptivity.py) use seeds 961701–962500 and keep all {N} draws. The primary study has {data["rows"]:,} scored model fits, including {constant} constant fits. There were {data["retries"]} optimizer retries on the same data and {fallback} fallback purchases. [Supplementary draws](../src/oncopredict/adaptivity_followup.py) use seeds 971701–972500 with {control["retries"]} optimizer retries. No draw was discarded.
- A guard for tied event times across groups was strengthened after the first run. The full rerun reproduced the primary score file and every one of the 800 parameter archives byte for byte. No decision rule changed.
- [Verification](../src/oncopredict/adaptivity_analysis.py) reloads all orders and weights, checks fit support and ridge gradients on paid rows, rescores every model, refits draws 1, 400, 401 and 800, and checks the input and output digests. The supplementary control refits all 800 draws. A [separate recount](../scripts/audit_adaptivity.py) checks the comparisons and subgroup pair arithmetic from the exported tables.
- The result file labels the conditions with three binary digits in the order noise, selective follow-up and subgroup. Read `scenario` as text to preserve leading zeros. The `truth` and `observed` columns contain complete-time and observable-pair concordance. Empty group fields indicate the subgroup switch was off. All score tables and intervals in this report are reproducible from the two per-draw CSV files.
"""


def run(verify=False, workers=5):
    data = analyze(verify, workers)
    data["control"] = read_summary()
    data["hashes"]["report"] = sha(Path(__file__))
    follow = data["control"]["contrast"]
    contrast = {
        "mean": follow["mean"],
        "sd": follow["sd"],
        "se": follow["se"],
        "low": follow["interval"][0],
        "high": follow["interval"][1],
    }
    folder = ROOT / "reports"
    files = {
        OUT / "summary.json": (
            json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + "\n"
        ).encode(),
        folder / "ADAPTIVITY.md": report(data).encode(),
        folder / "adaptivity_contrasts.svg": chart(data["family"]).encode(),
        folder / "adaptivity_results.csv": (OUT / "results.csv").read_bytes(),
        folder / "adaptivity_contrasts.csv": csv_bytes(list(data["family"].values())),
        folder / "adaptivity_followup.csv": PATH.read_bytes(),
        folder / "adaptivity_followup_contrast.csv": csv_bytes([contrast]),
    }
    for path, blob in files.items():
        if verify:
            require(path.read_bytes() == blob, f"Stale output {path.name}")
        else:
            path.write_bytes(blob)
    print("Verified" if verify else "Wrote", "Step 12 report, chart, summary and four CSVs.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    run(args.verify, args.workers)
