"""Step 14 development report. Keep privileged probes and ordinary policies separate."""

import argparse
import json
from pathlib import Path

from .active import csv_bytes
from .active_report import delta, row
from .forecast import CASES, OUT, PLAN, ROOT, STAGES
from .forecast_analysis import analyze
from .pretraining import require, sha

LABEL = {"base": "Original", "independent": "Short independent", "selective": "Short selective"}
NAMES = {
    "static": "Feature-only",
    "pooled": "Pooled",
    "individual": "Individual",
    "oracle": "Feature oracle",
    "latent": "Latent oracle",
    "blend": "Blend",
}
COLORS = {"base": "#156c63", "independent": "#3b5dae", "selective": "#ac451b"}


def contrast(data, stage, key, comparison):
    return next(
        r
        for r in data["contrasts"]
        if (r["stage"], r["condition"], r["contrast"]) == (stage, key, comparison)
    )


def interval(r):
    return f"{delta(r['low'])} to {delta(r['high'])}"


def chart(data):
    """Paired intervals and mean weight before each of the 25 sequential purchases."""

    def pos(x):
        require(-0.01 <= x <= 0.006, "Check Step 14 axis")
        return 264 + 36500 * (x + 0.01)

    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1200 940" role="img" aria-labelledby="t d">',
        '<title id="t">What did individual event forecasts add over pooling?</title>',
        '<desc id="d">The feature oracle reduced concordance in two settings. All three pilot intervals for the adaptive blend crossed zero. The mean individual weight stayed below 25 percent.</desc>',
        '<rect width="1200" height="940" fill="#fbfcfe"/>',
        '<g font-family="system-ui,sans-serif" fill="#18334b">',
        '<text x="31" y="44" font-size="27" font-weight="700">What did individual event forecasts add over pooling?</text>',
        '<text x="31" y="79" font-size="17">Change in correctly ranked pairs per 1,000 · 38 reviews · Complete simulated event times</text>',
        '<text x="33" y="120" font-size="15" font-weight="600">Follow-up</text>',
        '<text x="879" y="120" font-size="15" font-weight="600">Mean [95% interval]</text>',
    ]
    for j, stage in enumerate(STAGES):
        y = 136 + 196 * j
        title = (
            "Feature oracle − pooled  ·  800 draws  ·  simultaneous intervals",
            "Adaptive blend − pooled  ·  200 new pilot draws  ·  pointwise intervals",
        )[j]
        svg.extend(
            [
                f'<rect x="15" y="{y}" width="1170" height="183" fill="#ebf2f8" rx="8"/>',
                f'<text x="32" y="{y + 28}" font-size="17" font-weight="650">{title}</text>',
            ]
        )
        for tick in range(-10, 7, 2):
            x = pos(tick / 1000)
            color = "#334d65" if tick == 0 else "#ccdae4"
            svg.append(
                f'<path d="M{x} {y + 38} v145" stroke="{color}" stroke-width="{2 if tick == 0 else 1}"/>'
            )
            if j == 0:
                label = f"{tick:+d}".replace("-", "−") if tick else "0"
                svg.append(
                    f'<text x="{x}" y="120" font-size="15" text-anchor="middle">{label}</text>'
                )
        for k, key in enumerate(CASES):
            pivot = y + 65 + 46 * k
            v = contrast(data, stage, key, "oracle-pooled" if stage == "oracle" else "blend-pooled")
            lo, mid, hi = [pos(v[f]) for f in ("low", "mean", "high")]
            nums = [f"{v[f] * 1000:+.2f}".replace("-", "−") for f in ("mean", "low", "high")]
            ink = COLORS[key]
            svg.extend(
                [
                    f'<text x="32" y="{pivot + 6}" font-size="16" fill="{ink}">{LABEL[key]}</text>',
                    f'<path d="M{lo:.2f} {pivot} H{hi:.2f} M{lo:.2f} {pivot - 5} v10 M{hi:.2f} {pivot - 5} v10" stroke="{ink}" stroke-width="3"/>',
                    f'<circle cx="{mid:.2f}" cy="{pivot}" r="6.3" fill="{ink}" stroke="white" stroke-width="1.4"/>',
                    f'<text x="879" y="{pivot + 6}" font-family="monospace" font-size="16">{nums[0]} [{nums[1]}, {nums[2]}]</text>',
                ]
            )
    svg.extend(
        [
            '<text x="32" y="554" font-size="21" font-weight="650">How much weight did the blend give individual forecasts?</text>',
            '<text x="32" y="583" font-size="16">Pilot means just before each review. The pooled forecast receives the remaining weight.</text>',
        ]
    )

    def height(a):
        require(0 <= a <= 0.25, "Update weight axis")
        return 826 - 860 * a

    for tick in range(0, 26, 5):
        y = height(tick / 100)
        svg.extend(
            [
                f'<path d="M89 {y} H873" stroke="#c8d6de"/>',
                f'<text x="75" y="{y + 5}" font-size="15" text-anchor="end">{tick}%</text>',
            ]
        )
    for tick in (14, 18, 22, 26, 30, 34, 38):
        x = 90 + (tick - 14) * 32.6
        svg.append(f'<text x="{x}" y="851" font-size="15" text-anchor="middle">{tick}</text>')
    for j, key in enumerate(CASES):
        path = data["trace"][key]["mean_by_review"]
        pts = " ".join(f"{90 + i * 32.6:.1f},{height(a):.2f}" for i, a in enumerate(path))
        color = COLORS[key]
        svg.extend(
            [
                f'<polyline points="{pts}" fill="none" stroke="{color}" stroke-linejoin="round" stroke-width="3.4"/>',
                f'<circle cx="872.4" cy="{height(path[-1]):.2f}" r="4.5" fill="{color}"/>',
                f'<text x="909" y="{652 + 63 * j}" font-size="16" font-weight="600" fill="{color}">{LABEL[key]}</text>',
                f'<text x="909" y="{675 + 63 * j}" font-size="16" fill="{color}">{path[-1]:.1%} at review 38</text>',
            ]
        )
    svg.extend(
        [
            '<text x="482" y="881" font-size="16" text-anchor="middle">Review number, including the initial 13 records</text>',
            '<text x="32" y="920" font-size="15" fill="#475e71">OncoPredict · Step 14 · Separate simulation and development samples · No human records</text></g></svg>',
        ]
    )
    return "\n".join(svg) + "\n"


def tables(data):
    t = {
        k: []
        for k in ("initial", "pilot", "trace", "losses", "oracle_diff", "pilot_diff", "purchases")
    }
    for key in CASES:
        label = LABEL[key]
        for stage in STAGES:
            methods = data[stage]["methods"][key]
            for p in PLAN[stage]["policies"]:
                r = methods[p]
                if stage == "oracle":
                    brier = "—" if p == "static" else f"{r['initial_brier']:.5f}"
                    t["initial"].append(
                        row(label, NAMES[p], brier, f"{r['events']:.2f}", f"{r['truth']:.5f}")
                    )
                t["purchases"].append(
                    row(
                        "Diagnostic" if stage == "oracle" else "Pilot",
                        label,
                        NAMES[p],
                        f"{r['observed']:.5f}",
                        f"{r['events']:.2f}",
                        r["failed"],
                        f"{r['overlap_pooled']:.2f}",
                        f"{r['overlap_individual']:.2f}",
                    )
                )
            for name in PLAN[stage]["contrasts"]:
                v = contrast(data, stage, key, name)
                a, b = name.split("-")
                direction = {"positive": "Positive", "negative": "Negative", "unclear": "Unclear"}[
                    v["verdict"]
                ]
                t[stage + "_diff"].append(
                    row(
                        label,
                        NAMES[a] + " − " + NAMES[b].lower(),
                        delta(v["mean"]),
                        interval(v),
                        direction,
                    )
                )
        m = data["pilot"]["methods"][key]
        t["pilot"].append(row(label, *[f"{m[p]['truth']:.5f}" for p in PLAN["pilot"]["policies"]]))
        u = data["trace"][key]
        t["trace"].append(
            row(
                label,
                f"{u['mean_alpha']:.1%}",
                f"{u['mean_by_review'][-1]:.1%}",
                u["all_zero"],
                m["blend"]["equal_pooled"],
                f"{m['blend']['overlap_pooled']:.2f}",
            )
        )
        t["losses"].append(
            row(label, *[f"{u[p + '_brier']:.5f}" for p in ("pooled", "individual", "blend")])
        )
    return {k: "\n".join(v) for k, v in t.items()}


def check_claims(data):
    for key in CASES:
        m = data["oracle"]["methods"][key]
        require(
            m["oracle"]["initial_brier"]
            < m["pooled"]["initial_brier"]
            < m["individual"]["initial_brier"]
            and m["oracle"]["events"] > m["pooled"]["events"]
            and contrast(data, "oracle", key, "oracle-pooled")["verdict"]
            == ("unclear" if key == "selective" else "negative")
            and contrast(data, "pilot", key, "blend-pooled")["verdict"] == "unclear"
            and contrast(data, "pilot", key, "blend-static")["verdict"] == "unclear",
            "Reassess the Step 14 interpretation",
        )
    require(
        contrast(data, "pilot", "selective", "blend-individual")["verdict"] == "positive"
        and contrast(data, "oracle", "selective", "oracle-individual")["verdict"] == "positive",
        "Review comparison against individual probabilities",
    )


def report(data):
    check_claims(data)
    t = tables(data)
    sel = data["pilot"]["methods"]["selective"]
    oracle = data["oracle"]["methods"]["base"]
    diff = contrast(data, "pilot", "selective", "blend-individual")
    pooled = contrast(data, "pilot", "selective", "blend-pooled")
    same = data["trace"]["selective"]
    check = data["sensitivity"]
    changed = sum(int(r["different_positions"] > 0) for r in check)
    error = max(r["max_absolute_difference"] for r in check)
    failures = sum(
        v["failed"] for stage in STAGES for m in data[stage]["methods"].values() for v in m.values()
    )
    retries = sum(data[stage]["retries"] for stage in STAGES)
    return f"""# Step 14 · Can better forecasts improve review selection?

**15 December 2026 · Simulator diagnostic and development pilot**  
[Protocol](../docs/forecast_protocol.md) · [Worked example and proof](../docs/forecast_math.md) · [Prior work](../docs/forecast_sources.md) · [Paired differences](forecast_contrasts.csv)

**Keep pooling as the reference for candidate probabilities.** The new blend recovered much of the loss associated with the original individual forecast under short, selective follow-up. Its advantage over the simpler pooled forecast was unclear in all three pilot settings.

The simulator exposed a problem with the selection objective. With original follow-up, the feature oracle reduced average forecast error from {oracle["pooled"]["initial_brier"]:.5f} to {oracle["oracle"]["initial_brier"]:.5f} and found {oracle["oracle"]["events"]:.2f} events per 38 reviews compared with {oracle["pooled"]["events"]:.2f} for pooling. Yet the final model correctly ordered **{abs(contrast(data, "oracle", "base", "oracle-pooled")["mean"]) * 1000:.2f} fewer pairs per thousand**. A better forecast of whether a record contains an observed event does not guarantee that reviewing it will help rank future event times.

![Differences from pooling and mean weight given to individual forecasts](forecast_comparison.svg)

## What changed?

A review reveals the duration of follow-up and whether an event was recorded. The first 13 random reviews supply the same starting information to every policy. Each method chooses another 25 out of 49 unopened records. It trains the same ridge Cox model on the 38 reviewed records. All profiles and follow-up times are simulated.

The original adaptive selector estimates an event probability for every candidate. It uses this probability to weight the expected information from opening that candidate's record. We tried three replacements. The pooled version gives all candidates one smoothed probability. The simulator diagnostic uses the known data-generating process. The new blend starts pooled and learns from errors on earlier purchases. The rest of the adaptive score stays fixed. The **feature-only** comparison ignores outcomes entirely when selecting records and uses them to fit the final model.

Every draw uses 10,000 unlabelled source profiles to fit eight principal components, a pool of 62 training profiles and 2,000 independent test profiles. Original follow-up uses the base censoring process. Short independent follow-up ends sooner, independently of the risk factors. Short selective follow-up ends sooner for some risk profiles. The short censor times share the same population distribution, but observed event counts can differ.

The primary score is complete-time concordance. It gives one point when the earlier simulated event receives higher predicted risk and half credit for tied scores. Higher is better. The evaluator can use event times hidden by censoring because this is a simulation. No clinical outcome, diagnosis or individual-cell fate was predicted.

## 1 · Simulator diagnostic on 800 new draws

The **feature oracle** averages event probabilities over the hidden factors consistent with the model's eight visible measurements. It knows the simulator law. The **latent oracle** additionally knows the actual hidden risk factors. Both integrate over the independent shortening variable and neither sees realized event or censor times before purchase. The [derivation](../docs/forecast_protocol.md) explains the conditional Gaussian approximation and the seven-decimal measurement rounding.

The first-decision Brier score is the mean squared error of the chance that an event will be observed before censoring. We checked it on all 49 records unopened after the common prefix, only after freezing the selections. Lower is better. The event count refers to the eventual 38 reviews. The final C score refers to the independent test pool.

| Follow-up | Selector | Initial Brier ↓ | Events reviewed | Final C ↑ |
|---|---|---:|---:|---:|
{t["initial"]}

### Paired differences in test concordance

| Follow-up | Difference | Mean | Simultaneous 95% interval | Direction |
|---|---|---:|---|---|
{t["oracle_diff"]}

The feature oracle lowered initial Brier error and increased event yield relative to pooling in all three settings. Its ranking score was lower than pooling's in the original and short independent settings. Under selective shortening it improved over the original individual forecast, with an uncertain difference from pooling. Access to hidden factors also failed to establish a gain over pooling. These controls are diagnostic substitutions, with no expectation that they maximize concordance.

The nine comparisons use Bonferroni simultaneous 95% Monte Carlo intervals from 800 paired draw-level differences. The three conditions share draws. The two oracle controls use privileged knowledge of the simulated population and are excluded from the pilot.

## 2 · A blend that can learn from its mistakes

At each review let p be the smoothed observed event fraction from the records already opened. Let r be the fitted probability specific to the candidate. Each unopened record gets a weight

$$
q=(1-\\alpha)p+\\alpha r.
$$

Use the same mixing coefficient for every candidate at this decision. Initially it is zero. Before opening the selected record, save p and r. Once its flag y is known, update the coefficient for the **next** decision. With $d_s=r_s-p_s$ for each earlier purchase,

$$
\\alpha=\\operatorname{{clip}}_{{[0,1]}}\\left(\\frac{{\\sum_s d_s(y_s-p_s)}}{{1+\\sum_s d_s^2}}\\right).
$$

This is a one-variable ridge regression with an explicit unit penalty favouring pooling. Positive evidence can raise trust in individual estimates. Poor predictions can lower it again. The update needs two running sums. The [worked example and bound](../docs/forecast_math.md) show how it behaves and why controlling forecast loss on the records actually chosen cannot guarantee a better ranking. [Prior work](../docs/forecast_sources.md) motivates the update. We make no claim that the blend or its mathematical ingredients are new.

### Development pilot on 200 separate draws

No pilot method received simulator probabilities. The formula, penalty and review budget were unchanged after the diagnostic. These results inform development and leave the independent validation question open.

| Follow-up | Feature-only | Pooled | Individual | Blend |
|---|---:|---:|---:|---:|
{t["pilot"]}

| Follow-up | Difference | Mean | Pointwise 95% interval | Direction |
|---|---|---:|---|---|
{t["pilot_diff"]}

With short selective follow-up, the blend scored **{sel["blend"]["truth"]:.5f}** versus {sel["individual"]["truth"]:.5f} for the original adaptive selector and {sel["pooled"]["truth"]:.5f} for pooling. The paired gain over individual weighting was {delta(diff["mean"])} ({interval(diff)}). The change from pooling was {delta(pooled["mean"])} ({interval(pooled)}). The latter interval includes zero. All three comparisons with feature-only selection also span zero. The pilot's pointwise intervals are descriptive and have no multiplicity adjustment. They establish neither equivalence nor a validated improvement.

### How much did the blend actually change?

| Follow-up | Mean individual weight | Weight at review 38 | Always zero / 200 | Same set as pooled / 200 | Shared purchases / 25 |
|---|---:|---:|---:|---:|---:|
{t["trace"]}

Under short selective follow-up, the individual forecast received an average weight of {same["mean_alpha"]:.1%}. In {sel["blend"]["equal_pooled"]} of 200 draws the blend and pooled selector ended with exactly the same records. Different weights can still produce the same ordering. The overlap excludes the initial 13 random records.

### Forecast errors on the blend's own sequence

| Follow-up | Pooled forecast | Individual forecast | Issued blend |
|---|---:|---:|---:|
{t["losses"]}

These are Brier scores for the 25 successive purchases on the **blend's own path**. The pooled and individual columns reuse the forecasts available on that path. To measure how the other policies perform when allowed to make different choices, use the replayed model scores above. Each draw contributed one paired value to each test contrast. The number of logged purchases does not increase the number of independent draws.

## 3 · Research decision

Keep the pooled and feature-only methods as separate benchmarks. Retain the frozen blend as a challenger. The diagnostic shows that finding more observable events can come at a ranking cost. One explanation worth testing is that the acquisition score overweights the likelihood of observing an event relative to the value of learning from that record. The current comparisons cannot identify the precise reason for the loss.

For Step 15, use fresh seeds, fix the principal budget and comparator before scoring, and check how results change under noisy measurements and a rare subgroup. Preserve the original method, random selection and full review as references. This pilot intentionally covers only 38 reviews. The wider budget study, patient validation and any claim about reductions in real follow-up remain open.

## Audit and reproduction

- [Runner](../src/oncopredict/forecast.py) · [Simulator controls](../src/oncopredict/forecast_oracle.py) · [Blend](../src/oncopredict/forecast_policy.py) · [Verification](../src/oncopredict/forecast_analysis.py) · [Independent recount](../scripts/audit_forecast.py)
- [Diagnostic scores](forecast_oracle.csv) use seeds 991701–992500. [Pilot scores](forecast_pilot.csv) and [15,000 individual decisions](forecast_trace.csv) use seeds 1001701–1001900. Each stage uses three matched follow-up settings. [All 18 contrasts](forecast_contrasts.csv) include means, paired SDs, standard errors and interval endpoints.
- The [numerical sensitivity check](forecast_quadrature.csv) recalculated both simulator controls at higher precision on five draws. The largest absolute change was {error:.3g} in probability. The selected order changed in {changed} of {len(check)} sequences. This checks numerical integration at those inputs. It cannot validate the assumed population distribution.
- Across {data["oracle"]["rows"] + data["pilot"]["rows"]:,} scores there were {failures} constant rankings for insufficient support and {retries} solver retries on the same objective. All draws were retained. We saved coefficients and purchases before scoring. Verification rescores the models, checks paid-row gradients, reruns every blend sequence and refits five complete draws per stage. The separate CSV audit checks both paired comparisons and the coefficient update on every pilot decision.
- Run `make forecast WORKERS=6` to reproduce both stages from the project root. Use `make forecast-verify WORKERS=6` to verify the saved study or `make forecast-audit` to check the exported scores and decisions with the Python standard library. No GPU, clinical files or network downloads are needed after setup.

### Supplementary counts and observed follow-up

Observed C uses only comparable pairs for which the earlier follow-up ended in an event. It can change with the censoring mechanism. The last two columns show mean overlap among the 25 purchases following the shared start. A constant ranking scores 0.5.

| Stage | Follow-up | Selector | Observed C | Events | Constant fits | Shared with pooled | Shared with individual |
|---|---|---|---:|---:|---:|---:|---:|
{t["purchases"]}
"""


def run(verify=False, workers=5):
    data = analyze(verify, workers)
    data["hashes"]["report"] = sha(Path(__file__))
    folder = ROOT / "reports"
    files = {
        OUT / "summary.json": (
            json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + "\n"
        ).encode(),
        folder / "FORECAST.md": report(data).encode(),
        folder / "forecast_comparison.svg": chart(data).encode(),
        folder / "forecast_contrasts.csv": csv_bytes(data["contrasts"]),
        folder / "forecast_quadrature.csv": csv_bytes(data["sensitivity"]),
        folder / "forecast_trace.csv": (OUT / "pilot/trace.csv").read_bytes(),
        **{
            folder / f"forecast_{stage}.csv": (OUT / stage / "results.csv").read_bytes()
            for stage in STAGES
        },
    }
    for path, blob in files.items():
        if verify:
            require(path.read_bytes() == blob, f"Stale Step 14 output {path.name}")
        else:
            path.write_bytes(blob)
    print("Verified" if verify else "Wrote", "Step 14 report, figure, summary and five CSVs.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument("--verify", action="store_true")
    opts = parser.parse_args()
    run(opts.verify, opts.workers)
