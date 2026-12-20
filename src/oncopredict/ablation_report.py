"""Generate Step 13 tables and an interval plot directly from the audited score files."""

import argparse
import json
from pathlib import Path

from .ablation import CASES, CHECKS, OUT, ROOT, N
from .ablation_analysis import analyze
from .ablation_policy import ADAPTIVE, FACTORS, STATIC
from .active import csv_bytes
from .active_report import band, delta, row
from .pretraining import require, sha

LABEL = {"base": "Original", "independent": "Short independent", "selective": "Short selective"}
TERMS = {
    "total": "Adaptive − feature-only",
    "candidate": "Candidate event forecast",
    "precision": "Precision matrix",
    "margin": "Pair margin",
    "pair": "Pair observability",
}
EXAMPLES = (
    ("random", "Random"),
    (STATIC, "Feature-only"),
    (ADAPTIVE, "Adaptive"),
    ("0111", "Fixed weight 0.5"),
    ("pooled", "Pooled weight"),
    ("full", "Full review"),
)


def interval(record):
    return f"{delta(record['low'])} to {delta(record['high'])}"


def chart(data):
    """Three groups with a common concordance scale and simultaneous intervals."""

    def position(v):
        require(-0.010 <= v <= 0.003, "Check chart scale")
        return 315 + (v + 0.010) * 38500

    def number(v):
        return f"{v * 1000:+.2f}".replace("-", "−")

    lines = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1170 994" role="img" aria-labelledby="t d">',
        '<title id="t">Which part of adaptive selection changed the ranking?</title>',
        '<desc id="d">Adaptive minus feature-only concordance per 1,000 pairs. The candidate forecast has a negative contribution with original and short selective follow-up. The other components have intervals spanning zero.</desc>',
        '<rect width="1170" height="994" fill="#fbfcfe"/>',
        '<g font-family="system-ui,sans-serif" fill="#18334b">',
        '<text x="28" y="44" font-size="27" font-weight="700">Which part of adaptive selection changed the ranking?</text>',
        '<text x="28" y="78" font-size="17">Change in correct rankings per 1,000 pairs · 38 reviews · 800 matched simulations</text>',
        '<text x="31" y="119" font-size="15" font-weight="600">Follow-up and component</text>',
        '<text x="846" y="119" font-size="15" font-weight="600">Mean [simultaneous 95% interval]</text>',
    ]
    for i, case in enumerate(CASES):
        y = 138 + 250 * i
        lines.extend(
            [
                f'<rect x="16" y="{y}" width="1138" height="237" rx="8" fill="#edf3f8"/>',
                f'<text x="31" y="{y + 26}" font-size="18" font-weight="650">{LABEL[case]}</text>',
                f'<path d="M30 {y + 82} H1138" stroke="#bdcdd8"/>',
            ]
        )
        for tick in (-10, -8, -6, -4, -2, 0, 2):
            x = position(tick / 1000)
            color = "#384f62" if not tick else "#cfdae2"
            lines.append(
                f'<path d="M{x} {y} v237" stroke="{color}" stroke-width="{1.8 if tick == 0 else 1}"/>'
            )
            if i == 0:
                label = f"{tick:+d}".replace("-", "−") if tick else "0"
                lines.append(
                    f'<text x="{x}" y="119" text-anchor="middle" font-size="15">{label}</text>'
                )
        for j, r in enumerate(t for t in data["contrasts"] if t["condition"] == case):
            term = r["contrast"]
            pivot = y + (60 if j == 0 else 72 + j * 35)
            ink = "#18334b" if j == 0 else "#a14420" if term == "candidate" else "#14665f"
            lo, mid, hi = (position(r[k]) for k in ("low", "mean", "high"))
            lines.extend(
                [
                    f'<text x="31" y="{pivot + 5}" font-size="16" font-weight="{600 if not j else 400}" fill="{ink}">{TERMS[term]}</text>',
                    f'<path d="M{lo:.2f} {pivot} H{hi:.2f} M{lo:.2f} {pivot - 5} v10 M{hi:.2f} {pivot - 5} v10" stroke="{ink}" stroke-width="{3 if not j else 2.5}"/>',
                    f'<circle cx="{mid:.2f}" cy="{pivot}" r="5.5" fill="{ink}" stroke="white" stroke-width="1.2"/>',
                    f'<text x="846" y="{pivot + 5}" font-family="monospace" font-size="16">{number(r["mean"])} [{number(r["low"])}, {number(r["high"])}]</text>',
                ]
            )
    lines.extend(
        [
            '<text x="29" y="915" font-size="16">The top row in each group shows the total difference. The four contributions below it add to that total before rounding.</text>',
            '<text x="29" y="946" font-size="16">Negative values favour the feature-only setting. Each contribution averages over all 24 orders of enabling the switches.</text>',
            '<text x="29" y="976" font-size="15" fill="#52677a">OncoPredict · Step 13 · Complete simulated event times · No clinical data</text></g></svg>',
        ]
    )
    return "\n".join(lines) + "\n"


def secondary(data):
    rows = []
    for key, case in data["conditions"].items():
        for section in ("changes", "post_hoc"):
            for name, result in case[section].items():
                rows.append((key, section, name, "", result))
        for n, item in case["diagnostics"].items():
            for field in ("event_change", "pair_change"):
                rows.append((key, "brier", field, n, item[field]))
    return [
        {
            "condition": key,
            "section": section,
            "contrast": name,
            "reviews": n or 38,
            "mean": v["mean"],
            "sd": v["sd"],
            "se": v["se"],
            "low": v["interval"][0],
            "high": v["interval"][1],
        }
        for key, section, name, n, v in rows
    ]


def tables(data):
    t = {k: [] for k in ("endpoint", "primary", "removal", "review", "errors", "pooled", "plain")}
    for r in data["contrasts"]:
        t["primary"].append(
            row(
                LABEL[r["condition"]],
                TERMS[r["contrast"]],
                delta(r["mean"]),
                interval(r),
                r["verdict"],
            )
        )
    for key in CASES:
        name = LABEL[key]
        case = data["conditions"][key]
        m, changes = case["methods"], case["changes"]
        t["endpoint"].append(row(name, *[f"{m[k]['truth']:.5f}" for k, _ in EXAMPLES]))
        for factor in (*FACTORS, "pooled"):
            label = TERMS.get(factor, "Use pooled weight")
            v = changes[factor]
            t["removal"].append(row(name, label, delta(v["mean"]), band(v)))
        for k, label in EXAMPLES:
            item = m[k]
            overlap = (
                "—"
                if k == "full"
                else f"{item['overlap_static']:.2f} / {item['overlap_adaptive']:.2f}"
            )
            t["review"].append(
                row(
                    name,
                    label,
                    f"{item['events']:.2f}",
                    item["failed"],
                    overlap,
                    f"{item['observed']:.5f}",
                )
            )
        t["plain"].append(
            row(
                name,
                *[
                    delta(changes[k]["mean"])
                    for k in ("plain_static", "plain_adaptive", "plain_gap", "gap_change")
                ],
                band(changes["gap_change"]),
            )
        )
        for n in CHECKS:
            d = case["diagnostics"][str(n)]
            t["errors"].append(
                row(
                    name,
                    n,
                    f"{d['paid_events']:.2f}",
                    *[
                        f"{d[k]:.5f}"
                        for k in ("event_brier", "pooled_brier", "pair_brier", "static_brier")
                    ],
                )
            )
        post = case["post_hoc"]
        t["pooled"].append(
            row(
                name,
                *[
                    f"{delta(post[k]['mean'])} ({band(post[k])})"
                    for k in ("pooled_static", "fixed_static", "pooled_fixed")
                ],
            )
        )
    return {k: "\n".join(rows) for k, rows in t.items()}


def check_narrative(data):
    """Refuse to silently attach the observed interpretation to a different dataset."""
    for r in data["contrasts"]:
        case, term = r["condition"], r["contrast"]
        negative = (term == "candidate" and case != "independent") or (
            term == "total" and case == "selective"
        )
        require(r["verdict"] == ("negative" if negative else "unclear"), "Review primary results")
    for case in data["conditions"].values():
        require(
            all(
                row["event_change"]["interval"][0] > 0 and row["pair_change"]["interval"][1] < 0
                for row in case["diagnostics"].values()
            ),
            "Review Brier results",
        )
        require(
            all(v["interval"][0] < 0 < v["interval"][1] for v in case["post_hoc"].values())
            and case["changes"]["pooled"]["interval"][0] > 0
            and case["changes"]["candidate"]["interval"][0] > 0
            and case["changes"]["gap_change"]["interval"][0]
            < 0
            < case["changes"]["gap_change"]["interval"][1],
            "Review supplementary contrasts",
        )


def report(data):
    check_narrative(data)
    t = tables(data)
    cases = data["conditions"]
    m = cases["selective"]["methods"]
    changed = cases["selective"]["changes"]["pooled"]
    post = cases["selective"]["post_hoc"]["pooled_static"]
    primary = {r["contrast"]: r for r in data["contrasts"] if r["condition"] == "selective"}
    candidate = primary["candidate"]
    early = cases["selective"]["diagnostics"]["13"]
    constant = sum(r["failed"] for c in cases.values() for r in c["methods"].values())
    fallback = sum(r["fallback"] for c in cases.values() for r in c["methods"].values())
    return f"""# Step 13 · Why did adaptive selection lose accuracy?

**15 December 2026 · Synthetic survival study**  
[Pre-scoring plan](../docs/ablation_protocol.md) · [Mathematics and sources](../docs/ablation_sources.md) · [Primary comparisons](ablation_contrasts.csv) · [Secondary comparisons](ablation_secondary.csv)

**The strongest evidence points to how the selector used an individual record’s chance of revealing an event.** Under short, selective follow-up the adaptive method lost {abs(primary["total"]["mean"]) * 1000:.2f} correct rankings per 1,000 pairs relative to feature-only selection. The contribution assigned to the individual event forecast was {delta(candidate["mean"])} concordance, with a simultaneous 95% interval of {interval(candidate)}. The other three components partly offset that loss in the mean. Their individual directions remain uncertain.

The adaptive method used early outcomes to estimate how likely an event was to be recorded before follow-up ended. It gave more weight to candidates with a higher estimated chance. At the first decision under short selective follow-up, the model had seen just **{early["paid_events"]:.2f} events on average**. Its individual forecasts were less accurate than a common probability based on the paid records. That pattern persisted through review 37. The experiments isolate the effect of using the forecast in this score. They cannot establish whether forecast error alone explains the loss.

**Recommendation.** Keep the feature-only rule as the benchmark for the next simulation. Replacing individual weights with one shared weight improved the adaptive rule in these draws. Its advantage over feature-only selection remains uncertain. All outcomes here were simulated.

## The experiment in brief

We used {N} new draws of 62 fictional training records and 2,000 independent test profiles. The same 13 random follow-up reviews started each limited-budget method. Each method then chose 25 more records. All methods used the same eight principal components learned on 10,000 unlabelled profiles and the same ridge Cox prediction model. Only the review order changed. The feature-only method still used reviewed outcomes to train its final model.

We repeated each draw under the original follow-up process, shorter follow-up independent of underlying risk, and shorter follow-up related to a risk factor. The two shorter censoring clocks have the same population distribution. They can produce different observed event counts. All methods faced the same underlying simulated event times. The primary score is the fraction of test pairs ordered correctly by event time, with half credit for a tied prediction. Higher is better.

| Follow-up | Random 38 | Feature-only 38 | Adaptive 38 | Fixed weight 38 | Pooled weight 38 | Full 62 |
|---|---:|---:|---:|---:|---:|---:|
{t["endpoint"]}

**One example.** Under short selective follow-up, the adaptive model averaged {m[ADAPTIVE]["truth"]:.5f}. Replacing just the candidate probability by the shared, smoothed fraction of observed events gave {m["pooled"]["truth"]:.5f}, a paired change of {delta(changed["mean"])} (ordinary 95% interval {band(changed)}). Feature-only selection averaged {m[STATIC]["truth"]:.5f}. The pooled rule’s edge over it was {delta(post["mean"])} ({band(post)}), an exploratory comparison added after the primary analysis.

## Which parts contributed?

We replayed all 16 combinations of four switches. Each switch replaces one feature-only input with an estimate learned from the records purchased so far.

| Switch | What changes when enabled |
|---|---|
| Candidate event forecast | Each unopened record gets its own estimated probability of revealing an event before censoring. The default is 0.5 for everyone. |
| Precision matrix | The uncertainty calculation uses the observed follow-up and the fitted event model. The default uses only the reviewed features and fixed regularization. |
| Pair margin | The selector uses fitted log-rate differences to weight uncertain rankings. The default centers every comparison at zero. |
| Pair observability | Each pair gets its own probability that the earlier observation ends in an event. The default gives the same weight to every pair. |

A switch can change the first purchase and therefore everything learned afterward. To share the effect of interactions, we averaged the gain from turning on each component across all 24 possible orders. These **Shapley contributions** sum to the observed difference in every draw, up to rounding. They depend on the chosen defaults. They describe parts of this algorithm and have no interpretation as effects of genes.

![Component contributions and simultaneous intervals for all three follow-up settings](ablation_contrasts.svg)

| Follow-up | Total or component | Change in concordance | Simultaneous 95% interval | Direction |
|---|---|---:|---|---|
{t["primary"]}

The candidate contribution was negative under original and short selective follow-up. Under short independent follow-up its interval included zero. The original condition’s total difference also included zero. Different components can move in opposite directions, and the paired uncertainty differs across contrasts. The results do not establish that the candidate contribution differs between the two short conditions.

We computed all 15 intervals from the SD of the {N} paired draw-level values, divided by √{N} and multiplied by the two-sided Bonferroni Student critical value (799 degrees of freedom). This describes uncertainty about generator means. The 24 switch orders and the individual test pairs provide no additional independent draws.

## Did the auxiliary models forecast well?

These checks use the adaptive policy’s actual purchase history. At each checkpoint we reconstructed the estimates from the paid prefix alone and scored them on the independent test profiles. **Lower Brier score means smaller mean squared probability error.** Compare the two event columns with each other and the two ordering columns with each other. They predict different quantities.

- The first pair of columns scores whether an event becomes observable before censoring. Compare the individual estimate with a shared fraction of observed events, smoothed by adding half an event and one record.
- The second pair scores which profile in each of 1,000 disjoint test pairs has the higher underlying simulated log rate. Both estimates use the same fitted difference in log rates. We changed only the precision matrix in the probability calculation. A forecast of 0.5 for every pair scores 0.25.

| Follow-up | Reviews | Mean paid events | Event · individual | Event · pooled | Ordering · fitted precision | Ordering · static precision |
|---|---:|---:|---:|---:|---:|---:|
{t["errors"]}

The individual event forecast had larger mean error in **all nine** checks. Fitted precision lowered the ordering error in all nine, yet its contribution to final test concordance remained uncertain. Changing the uncertainty scale can improve a probability estimate without changing which of two rates is ranked higher. A useful auxiliary forecast also needs to lead to better purchases to improve the final model.

## Secondary comparisons

The following intervals are ordinary paired 95% Monte Carlo intervals, without multiplicity adjustment. Use them to formulate further tests. They do not expand the primary family.

### Change just one input of the adaptive rule

The difference below is **modified minus original adaptive**. Positive values mean the change improved ranking. The first four rows in each block turn off a single switch, leaving the other three enabled. The last uses a common estimated candidate probability. This asks a different question from the average contribution across all 24 orders.

| Follow-up | Switch disabled or substitution | Change | 95% interval |
|---|---|---:|---|
{t["removal"]}

### Does the coverage weight explain the gap?

Both original selectors give extra weight to pairs whose profiles have limited representation among reviewed records. We removed this weight at both endpoints. The first two columns show the changes in those selectors. The third gives the adaptive minus feature-only score with the weight removed. The final difference compares that gap to the original gap. All three intervals for the change in gap include zero.

| Follow-up | Feature-only change | Adaptive change | Unweighted gap | Change in gap | 95% interval for change |
|---|---:|---:|---:|---:|---|
{t["plain"]}

### How do the replacements compare with feature-only selection?

These comparisons were added **after inspecting the planned results**. Fixed sets the candidate probability to 0.5. Pooled estimates one probability from the paid set. Both retain the other three adaptive components. Every interval includes zero. The data do not establish an improvement over feature-only selection or equivalence between methods.

| Follow-up | Pooled − feature-only (95% interval) | Fixed − feature-only (95% interval) | Pooled − fixed (95% interval) |
|---|---|---|---|
{t["pooled"]}

### What was purchased?

Overlap is the mean number of the 25 new records shared with feature-only and adaptive selection respectively. Constant fits were retained at concordance 0.5 when there were fewer than three events or no usable ordering. Observed C uses only pairs whose earlier follow-up ends in an event, as in [Step 11](ACTIVE.md). Its comparability changes with censoring. The primary score above uses the hidden complete event times available only in simulation.

| Follow-up | Method | Mean events | Constant fits / {N} | Overlap with feature-only / adaptive | Observed C |
|---|---|---:|---:|---:|---:|
{t["review"]}

## Decision and limits

Keep the existing feature-only reference. A focused next experiment could test the pooled rule against it on fresh draws with a fixed performance threshold. To distinguish estimation error from a flaw in the selection objective, a separate simulation could compare the fitted probabilities with probabilities known only to the simulator. Such privileged information would be restricted to a diagnostic control.

This study deliberately isolates the follow-up mechanisms. It does not cover the rare subgroup and measurement perturbations together, alternate budgets, other disease processes or real people. The component allocation includes interactions and depends on the exact policies. No change to a clinical workflow, reduction in real follow-up, or prediction of individual malignant transformation is supported.

## Files and reproduction

- [Selection code](../src/oncopredict/ablation_policy.py) · [Simulator and scoring](../src/oncopredict/ablation.py) · [Analysis](../src/oncopredict/ablation_analysis.py) · [Independent arithmetic audit](../scripts/audit_ablation.py)
- [All {data["rows"]:,} scores](ablation_results.csv) and [all {data["forecasts"]:,} diagnostic rows](ablation_diagnostics.csv) use seeds 981701–982500. Read the policy column as text to preserve leading zeros. The digits encode candidate, precision, margin and pair switches in that order. The additional names denote pooled, two unweighted variants, random and full review.
- Run `make ablation WORKERS=6` after setup. Use `make ablation-verify WORKERS=6` to verify without replacing results or `make ablation-audit` to recount the primary comparisons from CSV. The runner saved all 800 sets of coefficients and orders before scoring their corresponding test pools. There were {constant} constant fits, {data["retries"]} numerical retries on the same loss and {fallback} fallback selections. All draws were retained.
- Verification checks hashes, common starts, unique purchases, gradient agreement using only paid records, all ranking and forecast scores and the decomposition in every draw. Draws 1, 400, 401 and 800 are retrained and compared with the original Step 11 selectors. The independent audit uses explicit permutations to check the subset-weighted calculation.
"""


def run(verify=False, workers=5):
    data = analyze(verify, workers)
    data["hashes"]["report"] = sha(Path(__file__))
    folder = ROOT / "reports"
    files = {
        OUT / "summary.json": (
            json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n"
        ).encode(),
        folder / "ABLATION.md": report(data).encode(),
        folder / "ablation_contrasts.svg": chart(data).encode(),
        folder / "ablation_results.csv": (OUT / "results.csv").read_bytes(),
        folder / "ablation_diagnostics.csv": (OUT / "diagnostics.csv").read_bytes(),
        folder / "ablation_contrasts.csv": csv_bytes(data["contrasts"]),
        folder / "ablation_secondary.csv": csv_bytes(secondary(data)),
    }
    for path, raw in files.items():
        if verify:
            require(path.read_bytes() == raw, f"Stale output {path.name}")
        else:
            path.write_bytes(raw)
    print("Verified" if verify else "Wrote", "Step 13 report, chart, summary and four tables.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    run(args.verify, args.workers)
