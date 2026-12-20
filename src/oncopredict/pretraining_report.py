"""Reproducible report for synthetic steps 9 and 10."""

import argparse
import json

from .pretraining import ARMS, BUDGETS, COUNTS, OUT, N, require
from .pretraining_analysis import analyze
from .synthetic import ROOT

NAMES = {
    "masked": "Masked autoencoder",
    "random_encoder": "Untrained encoder",
    "pca": "PCA",
    "ridge": "Target ridge Cox",
    "scratch": "Network from scratch",
    "supervised": "Supervised + fine-tuned",
    "source_only": "Supervised, unchanged",
    "ridge_source": "Source ridge Cox",
}
TASKS = {"nonlinear": "Nonlinear", "linear": "Linear", "null": "No signal"}


def delta(x):
    return f"{x:+.5f}".replace("-", "−")


def band(stat):
    return " to ".join(delta(v) for v in stat["interval"])


def row(*values):
    return "| " + " | ".join(map(str, values)) + " |"


def chart(budgets):
    """Plot the five methods that require no source follow-up, with support counts."""
    items = [
        ("pca", "PCA", "#1461a0", ""),
        ("masked", "Masked autoencoder", "#007663", ""),
        ("ridge", "Raw features", "#994d08", "8 5"),
        ("scratch", "From scratch", "#884b93", "3 5"),
        ("random_encoder", "Untrained encoder", "#475a73", "13 5 3 5"),
    ]

    def x(n):
        return 98 + (n - 4) * 13.1

    def y(val):
        require(0.49 < val < 0.675, "Recheck learning curve limits")
        return 464 - 2000 * (val - 0.50)

    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1170 686" role="img" aria-labelledby="t d">',
        '<title id="t">Which features help when only a few outcomes are known?</title>',
        '<desc id="d">Mean concordance in the nonlinear simulation as follow-up grows from 4 to 62 records. PCA has the highest mean at full review. The bottom row counts how many training sets supported fitting at each budget.</desc>',
        '<rect width="1170" height="686" fill="white"/>',
        '<g font-family="system-ui, sans-serif" fill="#152f44">',
        '<text x="36" y="44" font-weight="700" font-size="27">Which features help when follow-up records are scarce?</text>',
        '<text x="36" y="78" font-size="18">Nonlinear simulation   ·   100 fresh cohorts   ·   All five methods use zero source outcome labels</text>',
        '<text x="36" y="128" font-size="16" font-weight="600">Mean held-out concordance</text>',
        '<text x="919" y="128" font-size="16" font-weight="600">At 62 reviews</text>',
    ]
    for val in (0.50, 0.525, 0.55, 0.575, 0.60, 0.625, 0.65):
        cy = y(val)
        svg.extend(
            [
                f'<line x1="98" y1="{cy}" x2="858" y2="{cy}" stroke="#cbd7e1"/>',
                f'<text x="81" text-anchor="end" y="{cy + 5}" font-size="15">{val:.3f}</text>',
            ]
        )
    for j, (key, label, color, dash) in enumerate(items):
        points = [
            (x(n), y(budgets[str(p)]["means"][key])) for n, p in zip(COUNTS, BUDGETS, strict=True)
        ]
        line = " ".join(f"{a:.2f},{b:.2f}" for a, b in points)
        style = f' stroke-dasharray="{dash}"' if dash else ""
        mid = 175 + j * 64
        value = budgets["100"]["means"][key]
        svg.extend(
            [
                f'<polyline points="{line}" stroke="{color}" stroke-width="3.5" fill="none"{style}/>',
                f'<path d="M914 {mid} h37" stroke="{color}" stroke-width="4"{style}/>',
                f'<text x="963" y="{mid + 5}" font-size="16" font-weight="550">{label}</text>',
                f'<text x="962" y="{mid + 28}" font-size="17" font-weight="700" fill="{color}">{value:.4f}</text>',
            ]
        )
        for a, b in points:
            svg.append(f'<circle cx="{a:.2f}" cy="{b:.2f}" r="4" fill="{color}"/>')
    svg.extend(
        [
            '<text x="478" y="532" font-weight="600" font-size="17" text-anchor="middle">Target records reviewed</text>',
            '<rect x="61" y="552" width="823" height="46" rx="6" fill="#e9f2f4"/>',
            '<text x="916" y="571" font-weight="600" font-size="16">Fits supported</text>',
            '<text x="916" y="592" font-size="15">out of 100 cohorts</text>',
        ]
    )
    for n, p in zip(COUNTS, BUDGETS, strict=True):
        count = budgets[str(p)]["supported"]
        svg.append(f'<text x="{x(n):.2f}" y="495" font-size="16" text-anchor="middle">{n}</text>')
        svg.append(
            f'<text x="{x(n):.2f}" y="581" font-size="16" font-weight="650" text-anchor="middle">{count}</text>'
        )
    svg.extend(
        [
            '<text x="36" y="636" font-size="16">A fit requires at least three observed events and one comparable pair. Unsupported fits contribute 0.5.</text>',
            '<text x="36" y="662" font-size="16">Higher is better. The lines connect measured budgets. Paired differences and intervals are in the report.</text>',
            "</g></svg>",
        ]
    )
    return "\n".join(svg) + "\n"


def main_table(data):
    rows = []
    for k, label in NAMES.items():
        rows.append(
            row(
                label,
                *(f"{data[w]['budgets']['100']['means'][k]:.5f}" for w in TASKS),
                f"{data['nonlinear']['areas'][k]:.5f}",
            )
        )
    return "\n".join(rows)


def learning(budgets):
    rows = []
    for pct, n in zip(BUDGETS, COUNTS, strict=True):
        a = budgets[str(pct)]
        rows.append(
            row(
                f"{pct}%",
                n,
                f"{a['mean_events']:.2f}",
                f"{a['supported']}/{N}",
                *(
                    f"{a['means'][k]:.5f}"
                    for k in ("masked", "random_encoder", "pca", "ridge", "scratch", "supervised")
                ),
            )
        )
    return "\n".join(rows)


def small(budgets):
    rows = []
    for pct, n in zip(BUDGETS, COUNTS, strict=True):
        a = budgets[str(pct)]
        conditional = a["supported_means"]["masked"]
        b, c = a["differences"]["pca"], a["vs_full_ridge"]
        rows.append(
            row(
                n,
                f"{conditional:.5f}" if conditional is not None else "—",
                delta(b["mean"]),
                band(b),
                delta(c["mean"]),
                band(c),
            )
        )
    return "\n".join(rows)


def comparisons(study):
    a = study["nonlinear"]
    full = a["budgets"]["100"]["differences"]
    values = [
        ("Untrained encoder · primary", a["primary"]),
        ("PCA", full["pca"]),
        ("Target ridge Cox", full["ridge"]),
        ("Network from scratch", full["scratch"]),
        ("Supervised + fine-tuned", full["supervised"]),
        ("PCA · 20–100% average", a["area"]),
        ("Untrained encoder · linear", study["linear"]["primary"]),
        ("Untrained encoder · no signal", study["null"]["primary"]),
    ]
    return "\n".join(
        row(
            name,
            delta(r["mean"]),
            f"{r['sd']:.5f}",
            f"{r['se']:.5f}",
            band(r),
            f"{r['wins']} / {r['ties']} / {r['losses']}",
        )
        for name, r in values
    )


def report(data):
    worlds = data["worlds"]
    main = worlds["nonlinear"]
    budgets = main["budgets"]
    full = budgets["100"]
    means = full["means"]
    primary = main["primary"]
    area = main["area"]
    comp = full["differences"]
    ae = data["reconstruction"]
    saved = main["example"][-1]
    retries = data["retries"]
    require(
        primary["interval"][0] > 0
        and area["interval"][1] < 0
        and comp["pca"]["interval"][1] < 0
        and comp["ridge"]["interval"][0] < 0 < comp["ridge"]["interval"][1]
        and comp["scratch"]["interval"][0] > 0
        and comp["supervised"]["interval"][1] < 0
        and all(abs(v - 0.5) < 0.01 for v in worlds["null"]["budgets"]["100"]["means"].values())
        and all(
            budgets[str(p)]["means"]["pca"] > budgets[str(p)]["means"]["masked"]
            for p in BUDGETS[1:]
        )
        and means["pca"] == max(means[k] for k in ARMS[:5]),
        "Review interpretation for changed results",
    )
    return f"""# Steps 9 and 10 · Learning from profiles without source outcomes

**15 December 2026 · Synthetic simulation only**  
[Experiment plan](../docs/pretraining_protocol.md) · [Prior work](../docs/pretraining_sources.md) · [Network](../src/oncopredict/pretraining_net.py) · [Training code](../src/oncopredict/pretraining.py) · [All results](pretraining_results.csv)

**The autoencoder learned useful features from unlabelled data. PCA performed better.** In {N} fresh nonlinear simulations with 62 target records, the masked autoencoder averaged **{means["masked"]:.5f}** concordance. An identical encoder with untrained weights averaged **{means["random_encoder"]:.5f}**. Eight principal components from the same unlabelled training profiles averaged **{means["pca"]:.5f}**.

The autoencoder beat the untrained encoder in {primary["wins"]} of {N} runs. Its mean gain of {delta(primary["mean"])} had a 95% Monte Carlo interval of {band(primary)}. Against a linear model using all 64 target features directly, the difference was {delta(comp["ridge"]["mean"])} with an interval of {band(comp["ridge"])}. We cannot conclude that the autoencoder reduces the number of follow-up records needed.

![Synthetic learning curves with numbers of supported fits. The data and paired intervals appear below.](pretraining_learning.svg)

## Step 9 · What did the network learn?

Imagine seeing 64 measurements but having no information about future events. During training, we hid 16 measurements in each profile. The network predicted those entries using the other 48. It got a new mask each epoch. This gives the network a learning signal even when no follow-up record has been opened.

1. The encoder transformed 64 measurements through 32 hidden units into eight numbers. A linear decoder reconstructed all 64 entries. Only the hidden entries counted towards reconstruction error.
2. Each draw used **10,000 unlabelled training profiles and 1,000 unlabelled validation profiles**. The encoder, random-feature control and principal component analysis (PCA) used zero source event flags or durations. The runner generated source outcomes for the supervised comparisons only after fitting every method that could operate without them.
3. We picked the lowest masked validation error among ten epochs, set the decoder aside and froze the encoder. A separate ridge Cox model learned eight coefficients from the available target follow-up. The untrained encoder and PCA used the same type of head and the same regularization.
4. We froze and saved all fitted parameters before generating 2,000 test profiles per draw. Neither the target test features nor outcomes selected the model. Training and validation draw new source data on every replication. All scenarios share the same feature matrices within a replication and have distinct outcomes.

### Reconstruction check

The mean masked validation error was {ae["zero"]:.4f} when predicting zero, {ae["initial"]:.4f} with initial weights and **{ae["selected"]:.4f}** for the selected model. The median chosen epoch was {ae["median_epoch"]:g}. Validation selected the checkpoint, so this comparison is a training diagnostic. Accurate feature reconstruction alone cannot establish useful survival ranking.

### Held-out rankings with all 62 target records available

Concordance (C) is the fraction of comparable pairs ranked correctly. The earlier observed time must be an event. Tied predictions receive half credit and pairs with equal durations are excluded. Higher scores should correspond to earlier events. Chance averages 0.5. There is no estimate of individual cancer probability. The last column is the normalized area under the nonlinear learning curve from 20% to 100% review.

| Model | Nonlinear C | Linear C | No-signal C | Nonlinear area |
|---|---:|---:|---:|---:|
{main_table(worlds)}

The first five methods need no source outcomes. The two supervised networks used 10,000 labelled training profiles and 1,000 labelled validation profiles. Source ridge used 10,000 labelled profiles. The unchanged network and source ridge spent zero target labels at every point. The supervised routes therefore answer a different cost question. The no-signal results stayed near chance, as expected when measurements carry no outcome information.

### Paired differences

Each difference below is masked minus the named comparison. The full-budget nonlinear comparison with untrained features was primary. Other rows are descriptive. The area row averages paired differences over 20%, 40%, 60%, 80% and 100% with weights ⅛, ¼, ¼, ¼ and ⅛.

| Comparison | Mean difference | SD | Monte Carlo SE | 95% interval | Wins / ties / losses |
|---|---:|---:|---:|---:|---:|
{comparisons(worlds)}

In the nonlinear scenario, the autoencoder beat the network trained from scratch but trailed PCA by {abs(comp["pca"]["mean"]):.5f} at full review. It also lagged PCA by {abs(area["mean"]):.5f} on the average learning curve. The extra source labels available to supervised pretraining gave it a substantial advantage in this simulation.

## Step 10 · What changed as we bought more follow-up?

Each simulated training pool contained 62 target profiles. We drew a random order independently of outcomes, then took longer prefixes of the same order. Each record cost one review even if follow-up ended before any event. Every approach used exactly the same paid subset when fitting on the target. Budgets round up. For example, nominal 20% buys 13 records.

The table shows the nonlinear task. A fit was supported if the reviewed records contained at least three observed events and a comparable pair. This is a training rule, with no claim that three events suffice for a reliable model. We retained unsupported runs. The first five methods returned an uninformative ranking with C = 0.5. Supervised transfer kept the original pretrained network in those runs.

| Budget | Paid | Mean events | Fits supported | Masked | Untrained | PCA | Target ridge | Scratch | Supervised |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
{learning(budgets)}

At four reviews only {budgets["5"]["supported"]} of {N} draws supported a target fit. Seven reviews raised this to {budgets["10"]["supported"]}. At 13 reviews, {budgets["20"]["supported"]} supported fitting. The change in mean performance at small budgets reflects both more information within a fit and fewer runs forced to tie. The apparent strength of supervised transfer at the smallest budgets partly reflects its ability to fall back on a fully trained source network.

### Can fewer labels match a full-review comparison?

The second column conditions on the subset of draws where target training was possible. It is a diagnostic, since that restriction selects favourable event counts. The remaining columns include every draw. PCA uses the same budget as the masked model. Full ridge always uses 62 target records.

| Paid | Masked C when supported | Masked − PCA | 95% interval | Masked − full ridge | 95% interval |
|---|---:|---:|---:|---:|---:|
{small(budgets)}

At 50 reviews the masked model differed from full ridge by {delta(budgets["80"]["vs_full_ridge"]["mean"])} with an interval of {band(budgets["80"]["vs_full_ridge"])}. An interval containing zero does not establish equivalence. There was no preset acceptable loss. We do not claim a minimum review count.

**Exploratory observation after seeing the curves.** PCA with 38 reviews averaged {budgets["60"]["means"]["pca"]:.5f} against {means["ridge"]:.5f} for raw-feature ridge with 62 reviews. The paired difference was {delta(budgets["60"]["pca_vs_full_ridge"]["mean"])} with an interval of {band(budgets["60"]["pca_vs_full_ridge"])}. At 50 reviews it was {delta(budgets["80"]["pca_vs_full_ridge"]["mean"])} with an interval of {band(budgets["80"]["pca_vs_full_ridge"])}. These comparisons suggest a question for fresh simulations. They were inspected after comparing budgets, so they do not support a claim of label savings.

## How strong is this evidence?

- Each estimate uses {N} fresh draws, seeds 941701–941800. One paired difference per draw contributes to the mean. The sample SD describes variation across datasets and initializations. The Monte Carlo SE equals SD / √{N}. Intervals use Student's t with {N - 1} degrees of freedom and quantify precision for the generator mean. The multiple secondary comparisons have no multiplicity adjustment.
- Replicate 0 was kept separate. On that earlier nonlinear example at 62 labels, masked C was {saved["masked"]:.5f}, untrained C was {saved["random_encoder"]:.5f} and PCA C was {saved["pca"]:.5f}. One draw can reverse the average ordering. All 15 comparable full-budget scores across the three scenarios matched the [prior experiment](TRANSFER.md).
- The generator uses eight independent latent factors with linear, correlated measurements. This structure favours linear compression. Both the encoder and PCA receive a dimension chosen with knowledge of that structure. A nonlinear event mechanism does not imply a nonlinear measurement mechanism. Only the final linear head learns from target outcomes after the encoder is frozen.
- All profiles are fictional. The simulated measurements have no direct mapping to human genes. No GSE26549 or external records were used. These comparisons cannot establish generalization to people, prediction of cell fate, clinical benefit or a safe reduction in follow-up.

**Next research decision.** Keep PCA, raw-feature ridge and random review as controls. To test active selection, first fix a question about which records to open in a small pool. Compare selectors under exactly the same frozen representation, review budget and random start. Then repeat with the other representation to separate better data selection from better compression.

## Reproduce and inspect

Run `make pretraining WORKERS=6` after setup for both Steps 9 and 10. No patient files, downloads or GPU are needed. `make pretraining-report` regenerates reports from complete records. `make pretraining-verify` reloads all 101 weight archives, rescores all 2,121 scenario and budget combinations, checks validation choices and repeats the fits for replicates 0, 1 and 100. `make pretraining-audit` uses a [separate standard-library implementation](../scripts/audit_pretraining.py) to recount 168 means, 21 support counts and six paired comparisons.

The [protocol amendment](../docs/pretraining_protocol.md#numerical-amendment-before-the-first-completed-run) records a numerical interruption and restart on identical seeds. BFGS retried {sum(len(v) for v in retries.values())} linear fits across replicates {", ".join(retries)}. No training draws were dropped.

[All score rows](pretraining_results.csv) · [Learning curve](pretraining_learning.svg) · [Verification code](../src/oncopredict/pretraining_analysis.py) · [Gradient checks](../tests/test_pretraining_net.py) · [Isolation and support tests](../tests/test_pretraining.py)

With `src` on the Python path, inspect the saved example as follows. The returned vectors are relative ranking scores on the fictional test set.

```python
from oncopredict.pretraining import load_weights, scores, seed_for
from oncopredict.synthetic import generate

x, _ = generate("target_test", seed_for(0))
example = scores(load_weights(0), x.round(7), "nonlinear", 60)
assert len(example["masked"]) == 2000
```
"""


def run(verify=False):
    data = analyze(verify)
    files = {
        OUT / "summary.json": (
            json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n"
        ).encode(),
        ROOT / "reports/PRETRAINING.md": report(data).encode(),
        ROOT / "reports/pretraining_learning.svg": chart(
            data["worlds"]["nonlinear"]["budgets"]
        ).encode(),
        ROOT / "reports/pretraining_results.csv": (OUT / "results.csv").read_bytes(),
    }
    for path, blob in files.items():
        if verify:
            require(path.read_bytes() == blob, f"Changed report {path.name}")
        else:
            path.write_bytes(blob)
    print(
        "Verified" if verify else "Wrote",
        "Steps 9 and 10 summary, report, SVG and all budget scores.",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    run(parser.parse_args().verify)
