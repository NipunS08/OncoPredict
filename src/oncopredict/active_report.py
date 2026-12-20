"""Human-readable results for the fixed eight-policy synthetic acquisition study."""

import argparse
import json

from .active import KEYS, MATCH, OUT, PLAN, POLICIES, ROOT, N, require
from .active_analysis import analyze

METHODS = {
    "random": "Random",
    "coverage": "Coverage",
    "diversity": "Farthest-first",
    "logdet": "Log determinant",
    "sign_only": "Sign only",
    "product": "Step 8 product",
    "proposed": "Proposed",
    "static": "Geometry only",
}
SCENARIOS = {
    "pca/nonlinear": "PCA · nonlinear",
    "pca/linear": "PCA · linear",
    "pca/null": "PCA · no signal",
    "masked/nonlinear": "Encoder · nonlinear",
    "masked/linear": "Encoder · linear",
    "masked/null": "Encoder · no signal",
}


def delta(v):
    return f"{v:+.5f}".replace("-", "−")


def band(s):
    return " to ".join(delta(v) for v in s["interval"])


def row(*cells):
    return "| " + " | ".join(map(str, cells)) + " |"


def plot(main):
    """Two decision thresholds on a shared scale and six exploratory comparisons."""
    series = [
        ("Random · 38", main["vs_random"], PLAN["minimum_gain"]),
        ("Full review · 62", main["vs_full"], -PLAN["mean_loss_margin"]),
        *(
            (METHODS[k] + " · 38", main["methods"][k]["38"]["proposed_minus"], None)
            for k in ("coverage", "diversity", "logdet", "sign_only", "product", "static")
        ),
    ]

    def at(v):
        require(-0.016 <= v <= 0.012, "Check axis limits")
        return 256 + 20000 * (v + 0.016)

    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1160 700" role="img" aria-labelledby="t d">',
        '<title id="t">What changed when the algorithm chose 38 reviews?</title>',
        '<desc id="d">Proposed minus each reference in 400 nonlinear PCA simulations. The two primary intervals straddle their prespecified thresholds. Differences from sign-only and geometry-only selection are uncertain.</desc>',
        '<rect width="1160" height="700" fill="white"/>',
        '<g font-family="system-ui,sans-serif" fill="#16344c">',
        '<text x="30" y="44" font-size="26" font-weight="700">What changed when the algorithm chose 38 reviews?</text>',
        '<text x="30" y="77" font-size="17">Proposed minus comparison  ·  Change in concordance × 1,000  ·  PCA, 400 nonlinear simulations</text>',
        '<rect x="14" y="133" width="1132" height="128" fill="#e9f4f7" rx="6"/>',
        '<text x="31" y="117" font-size="15" font-weight="650">Comparison · reviews</text>',
        '<text x="853" y="117" font-size="15" font-weight="650">Mean [95% simulation interval]</text>',
        '<text x="31" y="298" font-size="16" font-weight="650">Other selection methods at the same budget</text>',
    ]
    for tick in (-15, -10, -5, 0, 5, 10):
        x = at(tick / 1000)
        ink = "#3d5269" if tick == 0 else "#cddce2"
        svg.append(
            f'<path d="M{x} 133 V261 M{x} 315 V600" stroke="{ink}" stroke-width="{2 if tick == 0 else 1}"/>'
        )
        svg.append(f'<text x="{x}" y="117" font-size="15" text-anchor="middle">{tick}</text>')
    for i, (name, a, threshold) in enumerate(series):
        y = 167 + 61 * i if i < 2 else 337 + (i - 2) * 48
        lo, hi = a["interval"]
        m = a["mean"]
        ink = "#006a62" if i < 2 else "#3e6196"
        svg.extend(
            [
                f'<text x="31" y="{y + 6}" font-size="17" font-weight="{650 if i < 2 else 450}">{name}</text>',
                f'<path d="M{at(lo):.2f} {y} H{at(hi):.2f} M{at(lo):.2f} {y - 6} v12 M{at(hi):.2f} {y - 6} v12" stroke="{ink}" stroke-width="3"/>',
                f'<circle cx="{at(m):.2f}" cy="{y}" r="6.5" fill="{ink}" stroke="white" stroke-width="1.5"/>',
                f'<text x="853" y="{y + 6}" font-family="monospace" font-size="16">{m * 1000:+.2f} [{lo * 1000:+.2f}, {hi * 1000:+.2f}]</text>',
            ]
        )
        if threshold is not None:
            svg.append(
                f'<path d="M{at(threshold)} {y - 20} v40" stroke="#b0440e" stroke-width="3" stroke-dasharray="5 3"/>'
            )
    svg.extend(
        [
            '<path d="M33 619 v24" stroke="#b0440e" stroke-width="3" stroke-dasharray="5 3"/>',
            '<text x="49" y="636" font-size="16">Target threshold. Both primary intervals must lie entirely to the right of their own dashed line.</text>',
            '<text x="30" y="672" font-size="16">Zero indicates equal mean ranking performance. Positive differences favour the proposed selection rule.</text>',
            "</g></svg>",
        ]
    )
    return "\n".join(svg) + "\n"


def approaches(m):
    lines = []
    for p in POLICIES:
        low, r = m[p]["25"], m[p]["38"]
        a = r["proposed_minus"]
        lines.append(
            row(
                METHODS[p],
                f"{low['mean']:.5f}",
                f"{r['mean']:.5f}",
                delta(a["mean"]) if p != "proposed" else "—",
                band(a) if p != "proposed" else "—",
                f"{r['events']:.2f}",
                f"{r['coverage']:.3f}",
                f"{r['overlap']:.1%}",
                f"{low['failed']} / {r['failed']}",
            )
        )
    return "\n".join(lines)


def robustness(settings):
    lines = []
    for k in KEYS:
        group = settings[k]
        a, b = group["vs_random"], group["vs_full"]
        lines.append(
            row(
                SCENARIOS[k],
                a["n"],
                *(f"{group['methods'][p]['38']['mean']:.5f}" for p in ("random", "proposed")),
                f"{group['full']:.5f}",
                delta(a["mean"]),
                band(a),
                delta(b["mean"]),
                band(b),
            )
        )
    return "\n".join(lines)


def comparisons(main):
    lines = []
    for n in ("38", "25"):
        m = main["methods"]["proposed"][n]
        for key, label in (("vs_random", f"Random, {n}"), ("vs_full", "All 62")):
            c = m[key]
            lines.append(
                row(
                    n,
                    label,
                    delta(c["mean"]),
                    band(c),
                    f"{c['sd']:.5f}",
                    f"{c['se']:.5f}",
                    c["wins"],
                    c["losses"],
                )
            )
    return "\n".join(lines)


def report(data):
    settings = data["settings"]
    main = settings["pca/nonlinear"]
    m = main["methods"]
    r = main["vs_random"]
    f = main["vs_full"]
    prop = m["proposed"]["38"]
    sign = m["sign_only"]["38"]
    product = m["product"]["38"]
    geom = m["static"]["38"]
    contrast = data["matched"]["nonlinear"]["38"]
    gain = contrast["masked_minus_pca"]
    gap = main["full"] - m["random"]["38"]["mean"]
    require(
        data["decision"] == {"vs_random": "unresolved", "vs_full": "unresolved"}
        and r["interval"][0] > 0
        and f["interval"][1] < 0
        and gap > 0
        and all(
            c["interval"][0] <= 0 <= c["interval"][1]
            for c in (
                gain,
                sign["proposed_minus"],
                geom["proposed_minus"],
                product["proposed_minus"],
            )
        )
        and all(
            abs(settings[key]["methods"][k]["38"]["mean"] - 0.5) < 0.01
            for key in ("pca/null", "masked/null")
            for k in POLICIES
        ),
        "Check the interpretation against the new results",
    )
    return f"""# Step 11 · Can active learning close the gap between 38 and 62 reviews?

**15 December 2026 · Synthetic survival study**  
[Protocol](../docs/active_protocol.md) · [Mathematical derivation](../docs/active_method.md) · [Closest research](../docs/active_prior_art.md) · [Policy code](../src/oncopredict/active_policy.py) · [All scores](active_results.csv)

**Choosing which 38 records to open improved ranking over random review, but the evidence falls short of the target for replacing 62 reviews.** On {N} fresh nonlinear simulations with eight principal components (PCA), the proposed rule averaged **{prop["mean"]:.5f}**, random selection **{m["random"]["38"]["mean"]:.5f}** and full review **{main["full"]:.5f}**. The algorithm closed {r["mean"] / gap:.1%} of the mean gap in this experiment. That fraction is descriptive and uses the ratio of two mean differences.

**The simpler comparison matters.** Geometry alone reached **{geom["mean"]:.5f}** without using outcomes to decide the order. The added value of adapting selection to earlier outcomes remains uncertain. Keep the simpler rule as a reference for the next experiment.

![Mean differences with 95% Monte Carlo intervals. Both primary intervals cross their required thresholds.](active_contrasts.svg)

## The two decisions at 38 reviews

We set both criteria locally after reviewing [the earlier learning curves](PRETRAINING.md) and before scoring the new draws. They are illustrative research thresholds. No clinical meaning has been established for these margins. Both had to pass.

| Proposed minus reference | Target for lower endpoint | Mean difference | 95% Monte Carlo interval | Decision |
|---|---:|---:|---:|---|
{row("Random at 38", "Above +0.005", delta(r["mean"]), band(r), data["decision"]["vs_random"])}
{row("All 62", "Above −0.010", delta(f["mean"]), band(f), data["decision"]["vs_full"])}

The estimated gain over random selection was positive and its interval excluded zero. The interval still includes gains smaller than 0.005. The observed mean loss against full review exceeded 0.010, with its interval spanning that threshold. **Reviewing 24 fewer records is a 38.7% budget reduction by design. Comparable performance at that reduction remains unproven.**

### How often did a training draw go badly?

Each row subtracts the reference score from the proposed score on the same test profiles. A win means strictly higher concordance. The last column counts decreases greater than 0.020, an illustrative loss screen. Both counts are out of {N}. The two rows for 25 reviews are exploratory.

| Proposed reviews | Reference | Mean ΔC | 95% interval | Paired SD | Monte Carlo SE | Wins | Losses > 0.020 |
|---:|---|---:|---:|---:|---:|---:|---:|
{comparisons(main)}

The proposed rule lost more than 0.020 against full review in **{f["losses"]}/{N}** draws ({f["losses"] / N:.1%}). It beat random selection in {r["wins"]}/{N} draws. Variation across new training and test samples was much larger than the uncertainty around the average. A mean gain does not make this a dependable way to reduce follow-up review on every dataset.

## What changed in the algorithm?

Every method started with the same 13 randomly chosen records and the same eight features for all 62 training profiles. Each new review revealed a follow-up time and whether the event was observed. Even a censored record cost one review. The proposed rule refit two auxiliary models after each purchase to estimate how events and censoring depend on the visible features. It scored each remaining profile by the information its follow-up might provide about uncertain risk orderings across the pool.

The [Step 8 rule](ORDERING.md) rewarded a candidate for covering previously neglected profiles. Step 11 instead gives extra weight to **comparisons involving a poorly represented profile**. For instance, reviewing one record can clarify the relative ordering of two other profiles. The [derivation](../docs/active_method.md) connects this score to a local approximation of sign entropy and explains its limits.

Only the review order changes within each comparison. A separate ridge Cox model learns the final ranking on the selected records at each budget. The measured outcome is strict concordance (C). A pair is comparable if the earlier follow-up ended in an observed event. Higher scores should belong to that earlier event. Equal times are excluded and tied scores get half credit. A C of 0.624 means about 62.4% of comparable pairs were ordered correctly. It gives no individual's event probability.

## Did the new ingredient help?

| Selection rule | C at 25 | C at 38 | Proposed − rule at 38 | 95% interval | Events | Coverage | Overlap | Failed 25 / 38 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
{approaches(m)}

Events, coverage and overlap refer to the 38-review checkpoint. Events is the average number of observed events purchased. Coverage is mean similarity to the nearest reviewed profile, including the reviewed profiles themselves. Overlap measures the fraction of 25 post-start purchases also selected by the proposed rule, regardless of order. Failed fits lacked three observed events or a comparable training pair. They remain in the analysis with tied predictions. All methods use the same complete fit at 62 reviews.

- **Do the new weights matter?** Without the pair coverage weights, sign-only selection shared {sign["overlap"]:.1%} of the proposed rule's additional purchases. The two methods selected exactly the same set in {sign["equal_sets"]}/{N} runs. Their mean difference of {delta(sign["proposed_minus"]["mean"])} had an interval spanning zero. The comparison with the Step 8 product also spans zero.
- **Did seeing earlier outcomes help?** Geometry alone used the same residual weights and equal working event and censor rates. Its choice of the next record depended only on features and earlier choices. The proposed rule bought {prop["events"] - geom["events"]:.2f} more events on average but gained just {delta(geom["proposed_minus"]["mean"])} C against geometry alone ({band(geom["proposed_minus"])}). A higher event yield did not guarantee an appreciable improvement in ranking.
- **What can we claim?** The [prior-work assessment](../docs/active_prior_art.md) identifies precedents for censored queries, experimental design, ranking information and coverage. This study contributes a reproducible test of a particular weighting hypothesis. It cannot establish mathematical priority or a reliable benefit from that weighting.

## Does this carry over to a learned representation?

For {MATCH} of the draws we ran both PCA and a frozen neural encoder using [the previous masked reconstruction procedure](PRETRAINING.md). Each was learned from the same 10,000 unlabelled source profiles. The encoder additionally used 1,000 unlabelled validation profiles. No source outcomes were consumed. All methods received fresh data and independent 2,000-profile target test cohorts for each draw. Within each draw the methods shared the test profiles.

| Setting | Draws | Random at 38 | Proposed at 38 | Full | Δ vs random | 95% interval | Δ vs full | 95% interval |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
{robustness(settings)}

**Matched comparison.** On just the first {MATCH} nonlinear draws, the proposed-minus-random change was {delta(contrast["pca"]["mean"])} with PCA and {delta(contrast["masked"]["mean"])} with the encoder. Subtracting these changes within each draw gave {delta(gain["mean"])} ({band(gain)}) for encoder minus PCA. There is no clear evidence here that one representation gains more from the selection rule. The null scenarios stayed close to chance.

### Scope of the evidence

- The primary results use seeds 951701–952100. Each seed generates a new source sample, training pool, review permutation and held-out sample. The additional five settings share the first {MATCH} seeds. We keep their estimates separate and never count multiple policies or individual pairs as independent experiments.
- Each interval is the observed mean plus or minus a Student critical value times the paired SD divided by the square root of the replicate count. This quantifies simulation error in the mean under this generator. The supplementary intervals have no adjustment for multiple comparisons.
- The outcome and eight-factor feature structure are simulated. The assumed exponential clocks approximate event observability. They can be wrong, and the acquisition objective differs from the final Cox ranking objective. Input assays, target evaluation and the availability of unlabelled profiles are outside the review budget.
- No patient data entered this experiment. It cannot establish clinical performance, prediction of malignant cell fate or a safe reduction in real follow-up.

## Next research decision

Retain random review, the geometry-only control and full review. Before tuning more components, test whether the difference between adaptive and geometry-only selection changes under altered follow-up, noisy outliers and rare feature groups. Use fresh draws with a fixed primary comparison. This addresses the extra information supplied by prior reviews, which a comparison with random selection alone cannot isolate.

## Reproduction and audit

Run `make active WORKERS=6` at the project root after setup. This trains all policies, generates the results and verifies them on CPU. The synthetic generator needs no external downloads. Use `make active-report` to rebuild the report from complete ledgers and `make active-verify` to verify without replacing them.

- [Simulation runner](../src/oncopredict/active.py) saves reviewed indices, event counts, auxiliary diagnostics, representation weights and Cox coefficients before test scoring. The {N} local archives in `runs/active/weights/` cover {data["rows"]:,} complete acquisition orders and two partial budgets per order. There were {data["retries"]} retries using the existing alternate optimizer on the same loss and data. No draw was excluded.
- [Verification](../src/oncopredict/active_analysis.py) checks hashes, unique purchases, shared starts, support, event counts and marginal fit gradients using the paid rows. It rescores every saved coefficient set and retrains draws 1, 100, 101 and 400. A [standard-library recount](../scripts/audit_active.py) checks the CSV structure and independently recomputes 12 paired contrasts. [Policy tests](../tests/test_active_policy.py) include scalar pair calculations, numerical curvature and masking of unpaid outcomes.
- [Score CSV](active_results.csv) contains one row per policy, setting and draw. The fields `c25` and `c38` are the two checkpoint scores. `full` repeats the same reference for all methods in that draw and setting. Overlap excludes the common prefix. Fallback counts refer to the selector, whereas failure indicators refer to the downstream Cox fit.
"""


def run(verify=False):
    data = analyze(verify)
    files = {
        OUT / "summary.json": (
            json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + "\n"
        ).encode(),
        ROOT / "reports/ACTIVE.md": report(data).encode(),
        ROOT / "reports/active_contrasts.svg": plot(data["settings"]["pca/nonlinear"]).encode(),
        ROOT / "reports/active_results.csv": (OUT / "results.csv").read_bytes(),
    }
    for path, blob in files.items():
        if verify:
            require(path.read_bytes() == blob, f"Stale Step 11 output {path.name}")
        else:
            path.write_bytes(blob)
    print("Verified" if verify else "Wrote", "Step 11 report, summary, figure and score table.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    run(parser.parse_args().verify)
