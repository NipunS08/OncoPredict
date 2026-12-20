"""Produce aggregate Step 8 outputs or verify them from the study ledgers."""

import argparse
import csv
import io
import json
from math import ceil, floor

from .cohort import ROOT, require
from .ordering import COUNT, OUT, POLICIES, SETTINGS, store
from .ordering_analysis import checks

REPORTS = ROOT / "reports"
SUMMARY = OUT / "summary.json"
LABEL = {
    "random": "Random",
    "coverage": "Coverage",
    "diversity": "Farthest-first",
    "order": "Order committee",
    "proposed": "Proposed",
    "sign_only": "Sign only",
    "no_censor": "Constant observability",
    "no_entropy": "Constant uncertainty",
    "uniform": "Uniform pairs",
    "entropy_mix": "Entropy + coverage",
    "logdet": "Log determinant",
    "logdet_mix": "Log determinant + coverage",
}
SCENARIO = {
    "heavy": "Heavy censoring",
    "null": "No signal",
    "linear": "Linear",
    "strong": "Strong signal",
    "selective": "Selective censoring",
    "rare": "Rare subgroup",
    "crossing": "Crossing hazards",
    "enriched": "Event enrichment",
    "shift": "Follow-up shift",
}


def change(x):
    return f"{x:+.5f}".replace("-", "−")


def band(obj):
    lo, hi = obj["interval"]
    return f"[{change(lo)}, {change(hi)}]"


def row(*values):
    return "| " + " | ".join(map(str, values)) + " |"


def export(study):
    """Only aggregate output for generated observations. Keep full precision."""
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    contrasts = ["candidate_minus_method_60", "candidate_minus_method_area", "method_60_minus_full"]
    writer.writerow(
        [
            "setting",
            "policy",
            "replicates",
            "mean_train_events",
            "mean_test_events",
            "mean_c40",
            "mean_c60",
            "mean_c80",
            "mean_area",
            "mean_full",
            "failed40",
            "failed60",
            "failed80",
            "failed_full",
            "mean_paid_events60",
            "mean_overlap60",
            "same_sets60",
            "change_rate60",
            "fallback_rate60",
            *(
                f"{contrast}_{field}"
                for contrast in contrasts
                for field in ("mean", "sd", "mcse", "lo95", "hi95", "below_minus_002")
            ),
        ]
    )
    for setting in SETTINGS:
        values = study[setting]
        for p in POLICIES:
            m = values["methods"][p]
            stats = []
            for name in ("paired", "area_paired", "vs_full"):
                a = m[name]
                stats.extend([a["mean"], a["sd"], a["se"], *a["interval"], a["losses"]])
            writer.writerow(
                [
                    setting,
                    p,
                    COUNT,
                    values["train_events"],
                    values["test_events"],
                    *m["mean"],
                    m["area"],
                    values["full"],
                    *m["failures"],
                    values["full_failures"],
                    m["mean_events"],
                    m["overlap"],
                    m["identical"],
                    m["changed"],
                    m["fallback"],
                    *stats,
                ]
            )
    return out.getvalue()


def forest(study):
    """Paired effects on a common axis in units of one thousandth of concordance."""
    stats = [study[s]["methods"]["coverage"]["paired"] for s in SETTINGS]
    start = min(-2, 2 * floor(500 * min(a["interval"][0] for a in stats)))
    end = max(2, 2 * ceil(500 * max(a["interval"][1] for a in stats)))

    def scale(z):
        return 246 + 535 * (z - start) / (end - start)

    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1100 642" role="img" aria-labelledby="title desc">',
        '<title id="title">Proposed policy minus coverage at 60% review</title>',
        '<desc id="desc">Points are the mean paired differences in concordance multiplied by 1,000. Lines show 95% Monte Carlo intervals. The primary interval includes zero. Data are tabulated in the report.</desc>',
        '<rect width="1100" height="642" fill="#ffffff"/>',
        '<g font-family="system-ui, sans-serif" fill="#142f44">',
        '<text x="32" y="43" font-size="26" font-weight="700">Does the new rule improve the ranking?</text>',
        '<text x="32" y="77" font-size="17">Proposed minus coverage at 60% review  ·  Mean change in concordance × 1,000</text>',
        '<rect x="17" y="133" width="1066" height="47" rx="6" fill="#e0f2ef"/>',
        '<text x="32" y="117" font-size="15" font-weight="600">Simulation setting</text>',
        '<text x="818" y="117" font-size="15" font-weight="600">Mean [95% simulation interval]</text>',
    ]
    for t in range(start, end + 1, 2):
        x = scale(t)
        color = "#31495c" if t == 0 else "#d5e0e7"
        parts.append(
            f'<path d="M{x:.2f} 131 V551" stroke="{color}" stroke-width="{2 if t == 0 else 1}"/>'
        )
        parts.append(f'<text x="{x:.2f}" y="117" font-size="15" text-anchor="middle">{t}</text>')
    for j, (s, a) in enumerate(zip(SETTINGS, stats)):
        y = 156 + 46 * j
        m, left, right = (1000 * z for z in [a["mean"], *a["interval"]])
        x, lo, hi = map(scale, (m, left, right))
        ink = "#006356" if j == 0 else "#315d88"
        parts.extend(
            [
                f'<text x="32" y="{y + 6}" font-size="17" font-weight="{700 if j == 0 else 450}">{SCENARIO[s]}</text>',
                f'<path d="M{lo:.2f} {y} H{hi:.2f} M{lo:.2f} {y - 6} v12 M{hi:.2f} {y - 6} v12" stroke="{ink}" stroke-width="2.6"/>',
                f'<circle cx="{x:.2f}" cy="{y}" r="6.5" fill="{ink}" stroke="white" stroke-width="1.4"/>',
                f'<text x="818" y="{y + 6}" font-family="monospace" font-size="16">{m:+.2f} [{left:+.2f}, {right:+.2f}]</text>',
            ]
        )
    parts.extend(
        [
            '<text x="246" y="576" font-size="15">← Favours coverage</text>',
            '<text x="781" y="576" font-size="15" text-anchor="end">Favours proposed →</text>',
            '<text x="32" y="617" font-size="16">400 independent experiments per row. Only heavy censoring was primary. Intervals measure simulation error.</text>',
            "</g></svg>",
        ]
    )
    return "\n".join(parts) + "\n"


def scenario_rows(study):
    lines = []
    for key in SETTINGS:
        s = study[key]
        m = s["methods"]
        c = m["proposed"]
        a, b = m["coverage"]["paired"], c["vs_full"]
        lines.append(
            row(
                SCENARIO[key],
                *(f"{m[p]['mean'][1]:.5f}" for p in ("random", "coverage", "proposed")),
                f"{s['full']:.5f}",
                change(a["mean"]),
                band(a),
                change(b["mean"]),
                f"{a['losses']} / {b['losses']}",
            )
        )
    return "\n".join(lines)


def arm_rows(methods):
    lines = []
    for policy in POLICIES:
        m = methods[policy]
        a = m["paired"]
        lines.append(
            row(
                LABEL[policy],
                *(f"{v:.5f}" for v in m["mean"]),
                f"{m['area']:.5f}",
                change(a["mean"]) if policy != "proposed" else "—",
                band(a) if policy != "proposed" else "—",
                f"{m['mean_events']:.2f}",
                "/".join(map(str, m["failures"])),
                f"{m['overlap']:.1%}",
                f"{m['fallback']:.1%}",
            )
        )
    return "\n".join(lines)


def diagnostic_rows(study):
    lines = []
    for key in SETTINGS:
        s = study[key]
        m = s["methods"]["proposed"]
        q = s["proxy"]
        lines.append(
            row(
                SCENARIO[key],
                f"{s['train_events']:.1f}",
                f"{m['mean_events']:.2f}",
                f"{q['probability']:.1%}",
                f"{q['frequency']:.1%}",
                f"{q['brier']:.5f}",
                f"{q['naive']:.5f}",
                change(q["difference"]["mean"]),
                f"{m['changed']:.1%}",
                f"{m['overlap']:.1%}",
            )
        )
    return "\n".join(lines)


def source_rows(methods):
    lines = []
    for p in POLICIES:
        a = methods[p]
        lines.append(
            row(
                LABEL[p],
                *(f"{v:.5f}" for v in a["curve"]),
                f"{a['area']:.5f}",
                f"{a['events']:.2f}",
                a["failures"],
                f"{a['changed']:.1%}",
                f"{a['overlap']:.1%}",
                f"{a['fallback']:.1%}",
            )
        )
    return "\n".join(lines)


def math_rows(grid):
    return "\n".join(
        row(
            r["k"],
            r["r"],
            f"{r['exact']:.8f}",
            f"{r['first_order']:.8f}",
            f"{abs(r['first_order'] - r['exact']):.3g}",
        )
        for r in grid
        if r["k"] in (0.0, 1.0)
    )


def report(data):
    study = data["synthetic"]
    primary = study["heavy"]
    arms = primary["methods"]
    candidate = arms["proposed"]
    coverage = arms["coverage"]
    main = coverage["paired"]
    full = candidate["vs_full"]
    random = arms["random"]["paired"]
    area = coverage["area_paired"]
    source = data["source"]
    methods = source["methods"]
    a, b = (methods[p]["curve"][1] for p in ("proposed", "coverage"))
    ties = data["ties"]
    shifts = source["shift"]
    npos = sum(x > 1e-12 for x in shifts)
    nneg = sum(x < -1e-12 for x in shifts)
    err = max(abs(r["exact"] - r["first_order"]) for r in data["math"] if r["r"] == 0.0001)
    require(
        main["interval"][0] < 0 < main["interval"][1]
        and random["mean"] > 0
        and abs(a - b) < 0.001
        and arms["sign_only"]["paired"]["mean"] < 0
        and arms["logdet"]["paired"]["mean"] < 0
        and all(
            arms[p]["paired"]["interval"][0] < 0 < arms[p]["paired"]["interval"][1]
            for p in ("logdet_mix", "uniform", "no_censor", "no_entropy")
        )
        and [k for k in SETTINGS if study[k]["methods"]["coverage"]["paired"]["interval"][0] > 0]
        == ["linear", "strong"]
        and all(
            study[k]["proxy"]["difference"]["mean"] > 0 for k in ("null", "selective", "crossing")
        )
        and all(study[k]["proxy"]["difference"]["mean"] < 0 for k in ("heavy", "strong", "shift")),
        "Changed results require a fresh interpretation",
    )
    return f"""# Step 8 · Which follow-up record should we review next?

**14 December 2026 · Exploratory methods study**  
[Protocol](../docs/ordering_protocol.md) · [Derivation](../docs/ordering_derivation.md) · [Prior work](../docs/ordering_prior_art.md) · [Simulation results in CSV](ordering_results.csv) · [Selection code](../src/oncopredict/ordering_policy.py)

**Keep molecular coverage and random review as the reference methods.** The proposed rule changed many selections. Its estimated gain over coverage was **{change(main["mean"])}** in the main simulation, with a 95% Monte Carlo interval of **{band(main)}**. This leaves the advantage uncertain. On the 62 previously studied participants, the rankings differed by about {abs(a - b):.5f} in concordance. Neither analysis establishes a safe reduction in follow-up review.

## What changed

Imagine having every training profile but funding to open only 26 of 42 follow-up records. A record reveals the observed duration and whether oral cancer occurred by then. A record ending in censoring still costs one review. All methods start with the same nine reviews. Coverage chooses the next profile that best represents parts of the training pool still poorly covered.

The candidate asks an additional question. **Which review could clarify who has the higher underlying event rate across many pairs of profiles?** It fits separate event and censoring models using only records already opened. It estimates the information a new record would provide about uncertain rankings, allows for how often a pair would be observable and combines this score with coverage using a geometric mean. It repeats after each purchase. The [mathematical note](../docs/ordering_derivation.md) specifies the approximations, penalties, zero-information fallback and computational cost.

Every method trains the same two-feature ridge Cox predictor. Higher scores should rank earlier observed events first. Strict concordance (C) is the fraction of comparable test pairs ordered correctly, with half credit for score ties. A pair counts when its earlier observed time is an event, and equal follow-up times are excluded. Changes in censoring can change which pairs contribute. A C of 0.64 describes rankings among comparable pairs and gives no individual's cancer probability.

## Main comparison

Each of the {COUNT} independent experiments in the primary setting used a new 42-person synthetic training pool, about 70% censoring and a separate 2,000-person test cohort. All methods shared the training data, initial permutation and test cohort within that experiment. At the nominal 60% budget they saw 26 records. Numbers below use the difference within each experiment before averaging.

| Comparison | Proposed C | Reference C | Mean difference | SD of differences | Monte Carlo SE | Approximate 95% interval |
|---|---:|---:|---:|---:|---:|---:|
{row("Coverage · primary", f"{candidate['mean'][1]:.5f}", f"{coverage['mean'][1]:.5f}", change(main["mean"]), f"{main['sd']:.5f}", f"{main['se']:.5f}", band(main))}
{row("Random · secondary", f"{candidate['mean'][1]:.5f}", f"{arms['random']['mean'][1]:.5f}", change(random["mean"]), f"{random['sd']:.5f}", f"{random['se']:.5f}", band(random))}
{row("Full review · secondary", f"{candidate['mean'][1]:.5f}", f"{primary['full']:.5f}", change(full["mean"]), f"{full['sd']:.5f}", f"{full['se']:.5f}", band(full))}

- The candidate scored higher on average than random review. Coverage alone recovered much of that difference. The main interval crosses zero, so the planned criterion for an improvement over coverage was unmet. Equivalence remains untested.
- The candidate lost **more than 0.020 C** in **{main["losses"]}/{COUNT}** experiments against coverage and **{full["losses"]}/{COUNT}** against full review. The 0.020 threshold is an illustrative loss screen. The observed frequency depends on this generator, the start and the finite test size.
- The interval is the sample mean plus or minus the 97.5th percentile of Student's t with {COUNT - 1} degrees of freedom times the paired SD divided by √{COUNT}. It describes numerical precision for the mean under the fixed generator. The much larger SD describes variation across individual experiments. Neither measures uncertainty in real patients.

## What happens when the assumptions change?

![Paired effect of the proposed rule versus coverage. The primary interval includes zero. The table below gives estimates in original units.](ordering_contrasts.svg)

The figure multiplies effects by 1,000 for readability. All tables use the original concordance scale. Δ is proposed minus coverage at 60%. Δ full is proposed at 60% minus full review. Losses count differences below −0.020 against coverage and full review respectively, each out of {COUNT}. Only the first row was primary.

| Setting | Random | Coverage | Proposed | Full | Δ | 95% interval for Δ | Δ full | Losses |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
{scenario_rows(study)}

The linear and strong-signal settings had positive intervals against coverage. These are exploratory comparisons without multiplicity correction. The no-signal setting stayed near chance. In the follow-up shift experiment the association between the first feature and censoring reversed from training to testing. The candidate lost more than 0.020 against coverage in {study["shift"]["methods"]["coverage"]["paired"]["losses"]} runs, despite a positive average difference. A favourable average can coexist with important losses on particular datasets.

The [protocol](../docs/ordering_protocol.md) gives the full design. Selective censoring shares a hidden factor with the event process. The rare subgroup changes the features and event hazard for about 5% of profiles. Crossing hazards reverse the direction of the effect after time 0.5. Enrichment preferentially retains observed events in both pools. Each setting changes the data-generating process, so interpret policy differences within rows.

## Which components helped?

All twelve policies at the primary setting share budgets of 17, 26 and 34 records. Area is the normalized trapezoidal average of the 40%, 60% and 80% checkpoints with weights ¼, ½ and ¼. The proposed-minus-coverage change in area was {change(area["mean"])} with interval {band(area)}.

| Policy | C40 | C60 | C80 | Area | Proposed − policy at 60% | 95% interval | Events | Failed 40/60/80 | Overlap | Fallback |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
{arm_rows(arms)}

Events is the mean observed event count among 26 reviews. A failed fit had fewer than three events or no comparable training pair. It contributes a tied ranking with C = 0.5. These fits remain in the denominator. Overlap is the fraction of the 17 reviews after the shared start also chosen by coverage at 60%, regardless of order. Fallback counts the fraction of decisions through 60% after the shared start that used coverage because the policy lacked support or information.

- **Does the sign calculation add value?** Against log determinant with the same coverage term, the estimated difference was {change(arms["logdet_mix"]["paired"]["mean"])}. That interval and those against constant uncertainty, constant observability and uniform pairs all include zero. The comparisons do not isolate a reliable gain from the extra terms. Constant observability changes both the individual and pair weights together.
- **Does combining the scores help?** Sign only and log determinant alone each had higher point estimates than the planned mixture in this setting. Their relative performance raises a question about how much the geometric mean gives up by requiring both kinds of gain. We retain the original candidate in every comparison. Picking a new winner here would reuse the evaluation data.
- **Did it actually change choices?** In the primary setting, {candidate["changed"]:.1%} of the candidate's decisions differed from the coverage choice given its current history. The final post-start sets still overlapped by {candidate["overlap"]:.1%} on average. They matched exactly in {candidate["identical"]} of {COUNT} experiments. Different routes can lead to many of the same records.

## Did the event proxy predict what a review would reveal?

Before opening each record after the initial nine up to review 26, we saved the candidate's estimated chance of observing an event before censoring. The reference was the number of events already seen plus 0.5, divided by the number of prior reviews plus one. Both forecasts are evaluated on the **same candidate-selected records**. The Brier score averages squared differences from the observed event flag. Smaller is better. This checks a working assumption for selection. It has no fixed clinical prediction horizon.

| Setting | Pool events | Reviewed events | Mean forecast | Observed | Proxy Brier | Reference | Difference | Choices changed | Overlap |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
{diagnostic_rows(study)}

Pool and reviewed event counts use 42 and 26 records respectively. Forecast, observed frequency and both errors cover only the 17 additional reviews. In the primary setting the mean forecast exceeded the observed frequency even though squared error improved slightly. The proxy improved on the simple reference with strong signal and during training under the follow-up shift. It did worse with no signal, selective censoring and crossing hazards. Good forecasts on an adaptively chosen training sample cannot establish transport to another cohort.

## How accurate was the mathematical approximation?

For a pair of profiles, k is the fitted log-rate difference in posterior standard deviations. The quantity r is the fractional variance reduction from one hypothetical Gaussian observation. Numerical integration over a standard normal variable from −10 to 10 evaluates the [conditional entropy expression](../docs/ordering_derivation.md#deriving-the-first-order-information-weight). This is a check inside the Gaussian approximation to the two event clocks.

| k | r | Integrated gain in bits | First-order gain in bits | Absolute error |
|---:|---:|---:|---:|---:|
{math_rows(data["math"])}

The maximum absolute error at r = 0.0001 across k = 0, 0.5, 1, 2 and 4 was {err:.3g} bits. For large changes the approximation can materially understate the integrated gain. Neither expression calculates the true gain from a historical survival record. The rule uses expected curvature, assumes independent exponential clocks conditional on observed features, treats the fitted censoring model as fixed and approximates uncertainty in the auxiliary coefficients. The Cox model ultimately used to rank people has a different objective.

## Descriptive check on GSE26549

The [source study](../docs/source_review.md) contains 62 baseline participants and 21 recorded oral cancer events. The outcome is time from trial entry to a recorded oral cancer in the person. These bulk expression profiles cannot identify which cells or lesions eventually became malignant. Cohort selection and joint array processing limit interpretation.

At 60% review the proposed rule scored **{a:.5f}** versus **{b:.5f}** for coverage, a difference of **{change(a - b)}**. Random review scored {methods["random"]["curve"][1]:.5f}. Full review scored {source["full"]:.5f}. For the proposed-minus-coverage comparison the ten partition averages ranged from {change(min(shifts))} to {change(max(shifts))}. There were {npos} positive, {nneg} negative and {len(shifts) - npos - nneg} effectively tied within 10⁻¹². These are repeated views of the same people. We make no split-level interval or significance claim.

| Policy | C40 | C60 | C80 | Area | Events | Failed | Choices changed | Overlap | Fallback |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
{source_rows(methods)}

The table uses the existing ten participant-level three-fold partitions and five starting permutations. There were {source["trajectories"]} training trajectories per policy. Each fold paid for 25 or 26 of 41 or 42 training records at 60%. We pooled comparable pairs **within** each partition and start across its three held-out folds ({source["pairs"][0]}–{source["pairs"][1]} total pairs), then averaged those concordances. No pairs span folds. Events and failures describe the 60% checkpoint. Selection diagnostics cover the decisions after the common start through 60%.

**Why the coverage score differs from the original table.** The [original benchmark](RESULTS.md) used the raw maximum and gave {ties["original"]:.5f} at 60%. Step 8 follows the [Step 7 tie convention](../docs/intervals_protocol.md) across policies, using the first candidate within 10⁻¹² of the maximum in the shared permutation. Recounting both ledgers found {ties["changed_orders"]} changed coverage orders and {ties["changed_sets"]} changed sets by 60% across {source["trajectories"]} trajectories. The largest gap from the maximum for either choice at the first disagreement was {ties["max_first_gap"]:.3g}. Tiny numerical differences can change which outcomes are purchased. Random and full-review concordance reproduce the earlier results within 10⁻¹². Use the matched Step 8 comparison for this experiment.

The source had already informed model development. Even the held-out scores here cannot provide independent validation of the design. [Step 7](STATISTICAL_VALIDATION.md) explains why the uncertainty from repeatedly developing a selector is different from that of a fixed model. The [independent cohort assessment](VALIDATION_READINESS.md) remains open.

## What this contributes and what to test next

The reusable result is a testable selection rule and a matched comparison with established simpler objectives when both event status and follow-up duration are hidden until review. The [prior-work review](../docs/ordering_prior_art.md) identifies precedents for these ingredients. Mathematical priority, a reliable incremental advantage and clinical utility all remain unestablished.

1. Keep the simpler reference policies. On fresh generated streams, compare sign information alone against log determinant alone with the same observation weights and budget. Freeze one primary contrast before inspecting new results. Both choices looked promising here, which makes this a new hypothesis.
2. Test whether early high-leverage reviews are where first-order information departs most from integrated sign information. Compare their actual selected records and downstream rankings. Preserve a no-signal control and a shift in follow-up.
3. For a real external experiment, obtain an independently eligible cohort with a compatible endpoint, baseline sampling, follow-up and assay processing. Keep the existing source out of any new claim of validation. No label savings, assay savings or individual predictions follow from Step 8.

## Reproduce and audit

Run from the project root with the locked environment. A fresh workspace needs `make setup`, `make fetch` and `make primary` first. The simulation alone can run after setup without biological downloads.

```sh
make ordering WORKERS=5
make ordering-verify
```

The combined target runs [simulation](../src/oncopredict/ordering.py), the [source check](../src/oncopredict/ordering_source.py), [analysis](../src/oncopredict/ordering_analysis.py) and [report generation](../src/oncopredict/ordering_report.py), including verification. Use `make ordering-report` to regenerate only the outputs from complete ledgers. Use `make ordering-verify` to check existing outputs without rewriting them.

- The verifier checks configuration and code hashes, the {COUNT * len(SETTINGS):,} simulation records, cohort counts, review sequences and support at each checkpoint. It replays the first and last replicate per setting and three source trajectories. It recounts held-out source comparisons and checks the previous coverage ledger. Sampled refits do not constitute an exhaustive independent reimplementation.
- The [separate arithmetic check](../scripts/audit_ordering.py) runs as part of verification or with `make ordering-audit`. It recomputes 324 paired simulation contrasts from individual experiments and 37 source concordances using the original follow-up fields and stored scores. It uses the Python standard library and shares no scoring implementation with the study package.
- The [CSV](ordering_results.csv) has one row per generated setting and policy. Paired contrasts use candidate minus policy for C60 and area, then policy at 60% minus full review. Columns ending in `below_minus_002` count differences below −0.020. The [plot](ordering_contrasts.svg) uses only generated results. Local ledgers and participant-level scores stay under `runs/`. No external participants were scored.
"""


def artifacts(data):
    return {
        "ORDERING.md": report(data),
        "ordering_results.csv": export(data["synthetic"]),
        "ordering_contrasts.svg": forest(data["synthetic"]),
    }


def run(verify=False):
    data = checks(verify)
    outputs = artifacts(data)
    if verify:
        require(json.loads(SUMMARY.read_text()) == data, "Stale Step 8 summary")
        for name, expected in outputs.items():
            require((REPORTS / name).read_bytes() == expected.encode("utf-8"), f"Stale {name}")
    else:
        store(SUMMARY, data)
        for name, content in outputs.items():
            (REPORTS / name).write_text(content, encoding="utf-8")
    print("Verified" if verify else "Wrote", "Step 8 report, aggregate CSV, figure and summary.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    run(parser.parse_args().verify)
