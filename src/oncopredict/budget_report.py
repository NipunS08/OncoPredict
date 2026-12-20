"""Generate the aggregate Step 4 report and its paired uncertainty plot."""

import argparse
import json
import math
from pathlib import Path

from .budget import OUT, PLAN, POLICIES, REFS, save
from .budget_summary import assemble
from .cohort import ROOT, require
from .shared_genes import sha

DOC = ROOT / "reports/BUDGET.md"
FIGURE = ROOT / "reports/budget_intervals.svg"
NAMES = {
    "random": "Random",
    "coverage": "Coverage",
    "diversity": "Farthest-first",
    "order": "Order + coverage",
}
LABELS = {"original": "Original", "common": "Shared"}


def signed(x):
    return f"{x:+.4f}".replace("-", "−")


def interval(limits):
    return " to ".join(signed(v) for v in limits)


def plot(results):
    """Place both references on the same axis, including zero and the provisional margin."""
    colors = ("#00685e", "#6249a5")
    entries = [
        (i, j, results[r]["policies"][p])
        for i, p in enumerate(POLICIES)
        for j, r in enumerate(REFS)
    ]
    vals = [
        v for _, _, r in entries for v in (*r["intervals"]["vs_full"], r["estimates"]["vs_full"])
    ]
    left = min(-3, math.floor(min(vals) * 50))
    right = max(2, math.ceil(max(vals) * 50))

    def x(v):
        return round(225 + 690 * (v * 50 - left) / (right - left), 2)

    cut = x(-PLAN["provisional_tolerance"])
    lines = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="960" height="426" viewBox="0 0 960 426" role="img" aria-labelledby="title desc">',
        '<title id="title">Change in concordance with 60% of records reviewed</title>',
        '<desc id="desc">Paired 95% percentile intervals by policy and gene reference. The vertical line at zero marks full performance. The shaded region represents losses exceeding the provisional 0.020 tolerance. Exact values appear in the tables.</desc>',
        '<rect width="960" height="426" fill="#ffffff"/>',
        '<g font-family="system-ui, sans-serif" fill="#152c41">',
        '<text x="25" y="33" font-size="22" font-weight="700">60% review minus full review</text>',
        '<text x="25" y="57" font-size="14">Held-out concordance · Paired 95% bootstrap intervals</text>',
        f'<circle cx="592" cy="33" r="6" fill="{colors[0]}"/><text x="606" y="38" font-size="15">Original genes</text>',
        f'<rect x="749" y="27" width="12" height="12" fill="{colors[1]}"/><text x="771" y="38" font-size="15">Shared genes</text>',
        f'<rect x="225" y="82" width="{cut - 225:.2f}" height="260" fill="#fbede2"/>',
    ]
    for i in range(left, right + 1):
        at = x(i / 50)
        shade = "#203346" if i == 0 else "#b36427" if i == -1 else "#d5dfe5"
        mark = f"{i / 50:+.2f}".replace("-", "−") if i else "0"
        lines.extend(
            [
                f'<path d="M {at} 82 V 342" stroke="{shade}" stroke-width="{2 if i == 0 else 1}"/>',
                f'<text x="{at}" y="365" font-size="13" text-anchor="middle">{mark}</text>',
            ]
        )
    for i, p in enumerate(POLICIES):
        y = 115 + 65 * i
        lines.append(f'<text x="25" y="{y + 5}" font-size="17" font-weight="600">{NAMES[p]}</text>')
        if i < 3:
            lines.append(f'<path d="M 25 {y + 32} H 915" stroke="#e4e9ec"/>')
    for i, j, r in entries:
        lo, hi = map(x, r["intervals"]["vs_full"])
        at = x(r["estimates"]["vs_full"])
        y = 105 + 65 * i + j * 20
        color = colors[j]
        lines.append(
            f'<path d="M {lo} {y} H {hi} M {lo} {y - 5} v10 M {hi} {y - 5} v10" stroke="{color}" stroke-width="2.3"/>'
        )
        if j == 0:
            lines.append(f'<circle cx="{at}" cy="{y}" r="6" fill="{color}"/>')
        else:
            lines.append(
                f'<rect x="{at - 5.5:.2f}" y="{y - 5.5}" width="11" height="11" fill="{color}"/>'
            )
    lines.extend(
        [
            '<rect x="25" y="390" width="15" height="15" fill="#fbede2" stroke="#b36427"/>',
            '<text x="49" y="403" font-size="14">Loss greater than 0.020</text>',
            '<text x="913" y="403" font-size="14" text-anchor="end">Positive values favour partial review →</text>',
            "</g></svg>",
        ]
    )
    return "\n".join(lines) + "\n"


def render(study, committee, sim, precision):
    results = study["results"]
    info = study["audit"]
    original = results["original"]
    main = original["policies"]["coverage"]
    d = main["estimates"]["vs_full"]
    full = original["full"]
    lo, hi = main["intervals"]["vs_full"]
    loss = main["loss_checks"]["0.020"]
    n = info["trajectories"]
    a = info["partition_differences"]["original"]["coverage"]
    now = info["eligible60"]
    valid = study["supported"]
    matched = {}
    for method in ("coverage", "random"):
        distribution = original["policies"][method]["crossing_counts"]
        matched[method] = sum(distribution.get(b, 0) for b in ("40", "60"))
    msg = (
        "The lower bound clears the provisional loss threshold."
        if loss
        else "The data leave open a loss larger than the provisional 0.020 tolerance."
    )
    lines = [
        "# Step 4 · Can OncoPredict learn from fewer follow-up records?",
        "",
        "**14 December 2026 · Retrospective development study · No external outcome evaluation**",
        "",
        f"We selected records to represent the range of molecular profiles in the training pool. This strategy, called coverage, used **16 fewer records per training fold**. Its concordance was **{main['c60']:.4f}** against **{full:.4f}** with full review. The paired difference was **{signed(d)}** and the exploratory 95% interval was **{interval([lo, hi])}**. {msg} We cannot establish a reliable number of reviews saved.",
        "",
        f"At the same budget, coverage minus random was **{signed(main['estimates']['vs_random'])}** (95% interval {interval(main['intervals']['vs_random'])}). The first comparison asks how much performance changes when fewer records are available. The second asks whether choosing particular records helps.",
        "",
        "[Protocol](../docs/budget_protocol.md) · [Study settings](../configs/budget.json) · [Original experiment](RESULTS.md) · [Shared genes](COMPATIBILITY.md) · [Simulation](BUDGET_SIMULATION.md) · [Precision extension](BUDGET_PRECISION.md) · [Committee check](BUDGET_COMMITTEE.md)",
        "",
        "![Paired change in concordance for four selection methods at 60% review under both gene references](budget_intervals.svg)",
        "",
        "## The comparison",
        "",
        "Each of 62 baseline participants in [GSE26549](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26549) supplies a molecular profile. The outcomes are 21 recorded oral cancers and 41 censored follow-ups. Reviewing a record reveals the recorded time and event status and costs one, even when censored. Expression is assumed available for everyone. The [historical study](https://doi.org/10.1158/1940-6207.CAPR-10-0155) enriched the sample for future cases. All arrays had already undergone joint processing. The analysis inherits these limitations.",
        "",
        "For every training pool the strategies first review the same nine randomly chosen records. They then review another 16 or 17. That is 25/41 or 26/42 records, a reduction of 39.0% or 38.1% by design. Evaluation still requires follow-up on all held-out participants. These counts exclude assay, recruitment and evaluation costs.",
        "",
        "| Selection rule | How the next record is chosen |",
        "|---|---|",
        "| Random | Continue along the seeded shuffle. |",
        "| Coverage | Maximize the increase in average similarity between each training profile and its nearest reviewed neighbour. This is the principal strategy. |",
        "| Farthest-first | Choose the profile least similar to its nearest reviewed neighbour. An isolated outlier can dominate this criterion. |",
        "| Order + coverage | A 20-member committee estimates how much models disagree about the ordering of event times. Discount by the chance of observing the ordering and mix this utility with coverage at 25% weight. Revert to coverage when there is insufficient support. |",
        "",
        "Each method fits the same two-feature ridge Cox model with Efron ties. The two inputs are scores for E2F targets and inflammatory response. The original ranks use 19,036 genes. The sensitivity analysis uses the 11,879 genes fixed in Step 3. Availability of measurements in Taiwan informed that second list. Step 4 reads only the stored list and source study data. No Taiwan risk score or external clinical record enters this analysis.",
        "",
        "Concordance measures how often the earlier observed event receives the higher ranking among comparable held-out pairs. A prediction tie gets half credit and equal follow-up times are excluded. A change of 0.020 corresponds to about two additional correct orderings per 100 comparable pairs. Those pairs share participants. This measure cannot tell an individual their cancer probability.",
        "",
        "## Paired results at the 60% checkpoint",
        "",
        "Differences are partial minus full and partial minus random at equal cost. Positive values favour the named method. Intervals come from paired patient resampling. The order heuristic uses fewer draws, so its interval endpoints are less precise.",
        "",
        "| Gene list | Strategy | C at 60% | Change from full [95% interval] | Change from random [95% interval] | Draws |",
        "|---|---|---:|---|---|---:|",
    ]

    def contrast(r, key):
        return f"{signed(r['estimates'][key])} [{interval(r['intervals'][key])}]"

    for ref in REFS:
        for p, r in results[ref]["policies"].items():
            vsrand = contrast(r, "vs_random") if p != "random" else "Reference"
            lines.append(
                f"| {LABELS[ref]} | {NAMES[p]} | {r['c60']:.4f} | {contrast(r, 'vs_full')} | {vsrand} | {r['draws']:,} |"
            )
    lines.extend(
        [
            "",
            f"On the original list, order minus coverage was {contrast(original['policies']['order'], 'vs_coverage')}. Farthest-first minus coverage was {contrast(original['policies']['diversity'], 'vs_coverage')}. The same people were used to explore several policies. Choosing the highest row as a new primary model would introduce selection bias.",
            "",
            f"After averaging the five starts in each partition, coverage minus full review ranged from {signed(min(a))} to {signed(max(a))}. It was positive in {sum(x > 1e-12 for x in a)}, negative in {sum(x < -1e-12 for x in a)} and tied in {sum(abs(x) <= 1e-12 for x in a)} of {len(a)} partitions. These splits reuse participants and do not supply independent confidence intervals.",
            "",
            "### How much loss could the data rule out?",
            "",
            "The project plan suggested a tolerance of 0.020. It has no independent clinical or statistical endorsement. The 60% comparison was chosen with some point estimates already visible. The table asks whether the lower end of each paired 95% interval is strictly above the negative tolerance. A positive entry is an exploratory check only.",
            "",
            "| Gene list | Strategy | Lower endpoint | 0.010 | 0.020 | 0.030 |",
            "|---|---|---:|---:|---:|---:|",
        ]
    )
    for ref in REFS:
        for p, r in results[ref]["policies"].items():
            decisions = " | ".join(
                "Yes" if r["loss_checks"][f"{m:.3f}"] else "No" for m in PLAN["tolerances"]
            )
            lines.append(
                f"| {LABELS[ref]} | {NAMES[p]} | {signed(r['intervals']['vs_full'][0])} | {decisions} |"
            )
    lines.append("")
    for ref in REFS:
        r = results[ref]
        low, high = r["interval"]
        lines.append(
            f"- {LABELS[ref]} full-review C was {r['full']:.4f} (95% interval {low:.4f} to {high:.4f}). In {r['weak']}/{valid} draws, full C was at or below the 0.55 usefulness guard. The lower endpoint {'cleared' if low > PLAN['full_guard'] else 'did not clear'} that guard."
        )
    lines.extend(
        [
            "",
            "### Does a result near full performance persist at higher budgets?",
            "",
            "The crossing diagnostic seeks the first main checkpoint where C is within **absolute** distance 0.020 of full and remains there at all later checkpoints. For example, a close match at 40% followed by a larger deviation at 60% fails the 40% check. Weak full performance makes this diagnostic undefined. Every result remains in the signed comparison above.",
            "",
            "| Gene list | Method | C40 | C60 | C80 | C100 | First sustained match | Draw counts at 40 / 60 / 80 / 100 / weak |",
            "|---|---|---:|---:|---:|---:|---:|---|",
        ]
    )
    for ref in REFS:
        for p, r in results[ref]["policies"].items():
            counts = r.get("crossing_counts")
            freq = (
                " / ".join(str(counts.get(key, 0)) for key in ("40", "60", "80", "100", "weak"))
                if counts
                else "60% resampled only"
            )
            curve = " | ".join(f"{v:.4f}" for v in info["curves"][ref][p][3:])
            lines.append(
                f"| {LABELS[ref]} | {NAMES[p]} | {curve} | {r['point_crossing']}% | {freq} |"
            )
    lines.extend(
        [
            "",
            f"On the original gene list, coverage met the sustained match criterion by 60% in {matched['coverage']:,} of {valid:,} draws. Random review did so in {matched['random']:,}. The denominators include weak full models, shown separately in the table. These frequencies describe resampling the same cohort. They cannot estimate the chance that a future study will succeed.",
            "",
            "We inspected multiple budgets. This diagnostic does not supply a simultaneous confidence bound or a recommended minimum budget. The 5%, 10% and 20% checkpoints use the same records by design and are excluded from this search.",
            "",
            "## Which records changed when the genes changed?",
            "",
            "The first overlap includes the forced nine-record prefix. The second compares only the choices made after it. The last column measures how the partial-minus-full contrast changed when using the shared list, with both lists evaluated in each matched draw.",
            "",
            "| Strategy | All reviewed | Beyond prefix | Identical sets | Shared minus original change [95% interval] |",
            "|---|---:|---:|---:|---|",
        ]
    )
    for p, r in info["between"].items():
        shift = study["changes"][p]
        lines.append(
            f"| {NAMES[p]} | {r['overlap']:.1%} | {r['tail']:.1%} | {r['identical']}/{n} | {signed(shift['change'])} [{interval(shift['interval'])}] |"
        )
    lines.extend(
        [
            "",
            f"If the two sets of records after the shared start were selected independently at random, they would overlap by {info['chance_tail']:.1%} on average. The actual random control is deliberately paired. Coverage and order chose exactly the same 60% set in {info['within']['original']['identical']}/{n} original and {info['within']['common']['identical']}/{n} shared comparisons.",
            "",
            "## Where the methods struggled",
            "",
            "Order fallback counts reviews made by coverage after the initial random prefix. A failed final fit instead gives all held-out patients a tied prediction. Such fits stay in the evaluation.",
            "",
            "| Gene list | Order reviews reverting to coverage | Bootstrap fallback share for order | Failed fits at 60%, R / C / F / O | Largest failed-fit count at any main checkpoint | Folds without test pairs |",
            "|---|---:|---:|---:|---:|---:|",
        ]
    )
    for ref in REFS:
        r = study["support"][ref]
        fails = " / ".join(str(info["failed"][ref][p][4]) for p in POLICIES)
        lines.append(
            f"| {LABELS[ref]} | {info['fallback60'][ref]:,}/{now:,} ({info['fallback60'][ref] / now:.1%}) | {results[ref]['policies']['order']['reverted_rate']:.1%} | {fails} | {r['max_failures']}/{n} | {r['missing']}/30 |"
        )
    lines.extend(
        [
            "",
            "R, C, F and O denote random, coverage, farthest-first and order. A budget with over 25% failed fits or a design with over 10% unscorable folds would trigger the feasibility rule. Sparse events make the order method depend on coverage even when the final Cox model fits successfully.",
            "",
            f"In the [committee sensitivity test](BUDGET_COMMITTEE.md), requiring three distinct sampled people with events inside each committee fit changed {committee['changed_sets']}/{n} selected sets. The change in concordance was {committee['strict_minus_original']:+.6f}. The main risk model always requires three distinct paid event patients.",
            "",
            "## Stress tests with known data-generating mechanisms",
            "",
            "Each row below uses 200 independent synthetic training pools of 42, each evaluated on 2,000 fresh test profiles. These are selected examples from the fixed simulation grid. The last column counts draws where coverage lost more than 0.020 relative to full review.",
            "",
            "| Scenario | Full C | Coverage − full | Coverage − random | Order − coverage | Loss > 0.020 |",
            "|---|---:|---:|---:|---:|---:|",
        ]
    )
    for s in sim["settings"]:
        if s["n"] == 42 and s["scenario"] != "enrichment":
            v = s["policies"]["coverage"]
            lines.append(
                f"| {s['scenario'].capitalize()} | {s['full']['mean']:.4f} | {signed(v['vs_full']['mean'])} | {signed(v['vs_random']['mean'])} | {signed(s['order_minus_coverage']['mean'])} | {v['loss_gt_002']:.1%} |"
            )
    lines.extend(
        [
            "",
            "Under the null, matching a near-chance full model has little practical value. With crossing hazards a small mean loss can conceal frequent larger losses. The simulations estimate behaviour under the specified mechanisms. They supply no additional biological participants.",
            "",
            f"The [full grid](BUDGET_SIMULATION.md) includes 20 settings and {sim['rows']:,} paired evaluations. {sim['above_target']} of {sim['paired_contrasts']} comparisons exceeded the 0.005 Monte Carlo standard error target. A [fixed additional block](BUDGET_PRECISION.md) of 200 draws for the 42-person enrichment scenario brought the maximum to {precision['all_max_mcse']:.6f} across the updated grid. The extra simulations were chosen after examining precision. Both reports remain available.",
            "",
            "## How uncertainty was estimated",
            "",
            f"Each strategy used ten event-stratified three-fold partitions and five initial permutations per fold. Feature scaling used the unlabelled training pool. The evaluator summed concordant and comparable pairs over held-out folds within each partition and start before averaging. No scores crossed fold boundaries. The audit checked {n * len(REFS) * len(POLICIES):,} review trajectories, including all seven budgets.",
            "",
            f"Of {PLAN['bootstraps']:,} attempted paired patient draws, {valid:,} were scorable. They averaged {study['distinct_mean']:.2f} distinct people and {study['events_mean']:.2f} distinct events. Copies stay together in one fold. A distinct patient is reviewed once. Multiplicity weights scaling, coverage, model fitting and held-out pairs. The first {PLAN['adaptive_bootstraps']} draws also reran the more expensive order committee through 60% review. Its interval endpoints have more simulation noise.",
            "",
            "The interval is the 2.5th to 97.5th percentile of within-draw differences. The bootstrap reselects records and refits models. Its smaller distinct training pools can distort performance and fallback rates. It does not correct outcome enrichment, joint array processing, limited censoring information or selection of the question after inspecting these data.",
            "",
            "For the original coverage comparison, interval endpoints by cumulative draw count were "
            + ", ".join(
                f"{int(k):,} draws [{interval(v)}]"
                for k, v in sorted(main["stability"].items(), key=lambda item: int(item[0]))
            )
            + ".",
            "",
            "## Decision and reproduction",
            "",
            "**Keep coverage as the simple benchmark.** Continue reporting random review and farthest-first. The order committee has no established incremental benefit here. A new independent cohort with documented timing, a compatible assay and an independently justified tolerance would be needed to test whether the smaller budget is adequate. The [external eligibility decision](FOLLOWUP_AUDIT.md) remains unchanged.",
            "",
            "From a prepared workspace run `make budget-verify` to recount the ledgers, rebuild the summaries and check deterministic refits. Run `make budget WORKERS=5` to regenerate the full experiment after Step 3. On a fresh checkout, use the [setup instructions](../README.md#reproduce-locally) and complete [Step 3](COMPATIBILITY.md) first. The local `runs/budget/` directory includes individual data and must remain private.",
            "",
            "[Study runner](../src/oncopredict/budget.py) · [Resampling](../src/oncopredict/budget_resampling.py) · [Audit](../src/oncopredict/budget_audit.py) · [Tests](../tests/test_budget.py) · [Study history](../docs/status.md)",
            "",
        ]
    )
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    verify = parser.parse_args().verify
    study, committee, sim = assemble(verify)
    precision = json.loads((OUT / "precision.json").read_text())
    text = render(study, committee, sim, precision)
    svg = plot(study["results"])
    study["report_code"] = sha(Path(__file__).read_bytes())
    if verify:
        require(study == json.loads((OUT / "study.json").read_text()), "Study summary drift")
        require(text == DOC.read_text() and svg == FIGURE.read_text(), "Report drift")
        print("Verified source trajectories, paired summaries, bootstrap spot refits and report.")
    else:
        DOC.write_text(text)
        FIGURE.write_text(svg)
        save("study.json", study)
        print(text.splitlines()[4])


if __name__ == "__main__":
    main()
