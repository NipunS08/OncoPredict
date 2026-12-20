"""Render the supervised synthetic transfer results and check existing artifacts."""

import argparse
import json

from .synthetic import ROOT
from .transfer import OUT, N, check
from .transfer_analysis import analyze

NAMES = {
    "scratch": "Network from scratch",
    "pretrained": "Pretrained + fine-tuned",
    "source_only": "Pretrained, unchanged",
    "slow_tune": "Slower fine-tuning",
    "ridge_target": "Linear Cox on target",
    "ridge_source": "Linear Cox on source",
}
TASK = {"nonlinear": "Nonlinear", "linear": "Linear", "null": "No signal"}


def delta(x):
    return f"{x:+.5f}".replace("-", "−")


def interval(stat):
    return " to ".join(delta(v) for v in stat["interval"])


def plot(rows):
    """All paired draws, preserving one point per independent replication."""
    draws = [r for r in rows if r["world"] == "nonlinear" and r["rep"] > 0]
    check(len(draws) == N, "Plot needs every new draw")

    def x(v):
        check(0.48 <= v <= 0.74, "Update chart limits")
        return 254 + 650 * (v - 0.48) / 0.26

    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1070 606" role="img" aria-labelledby="title desc">',
        '<title id="title">How did pretraining affect ranking on new synthetic profiles?</title>',
        '<desc id="desc">Held-out concordance in the nonlinear scenario. Each row shows all 100 simulated experiments. The fine-tuned model improves on scratch but trails the unchanged source network. The table in the report gives the means.</desc>',
        '<rect width="1070" height="606" fill="#fff"/>',
        '<g font-family="system-ui,sans-serif" fill="#183449">',
        '<text x="25" y="40" font-size="25" font-weight="700">Pretraining helped. Updating on 62 profiles lost some of that gain.</text>',
        '<text x="25" y="73" font-size="17">Nonlinear simulation   ·   Each dot is a fresh training run evaluated on 2,000 new profiles.</text>',
        '<rect x="12" y="128" width="1046" height="133" rx="10" fill="#eaf5f4"/>',
        '<text x="25" y="113" font-size="15" font-weight="650">Training method</text>',
        '<text x="990" y="113" text-anchor="middle" font-size="15" font-weight="650">Mean C</text>',
    ]
    for tick in (0.50, 0.55, 0.60, 0.65, 0.70):
        col = "#869dad" if tick == 0.5 else "#dae2e8"
        svg.extend(
            [
                f'<line x1="{x(tick):.2f}" x2="{x(tick):.2f}" y1="127" y2="545" stroke="{col}" stroke-width="1.25"/>',
                f'<text x="{x(tick):.2f}" y="113" text-anchor="middle" font-size="15">{tick:.2f}</text>',
            ]
        )
    for j, (p, name) in enumerate(NAMES.items()):
        y = 161 + 69 * j
        points = [r[p] for r in draws]
        mean = sum(points) / len(points)
        color = ("#875019", "#00685d", "#295c8d", "#295c8d", "#68518a", "#68518a")[j]
        svg.append(
            f'<text x="25" y="{y + 6}" font-size="17" font-weight="{650 if j < 2 else 450}">{name}</text>'
        )
        for i, v in enumerate(points):
            shift = 0.4 * ((i * 37) % 100 - 49.5)
            svg.append(
                f'<circle cx="{x(v):.2f}" cy="{y + shift:.2f}" r="2.7" fill="{color}" opacity="0.43"/>'
            )
        svg.extend(
            [
                f'<path d="M{x(mean):.2f} {y - 23} v46" stroke="white" stroke-width="8"/>',
                f'<path d="M{x(mean):.2f} {y - 23} v46" stroke="{color}" stroke-width="4"/>',
                f'<text x="990" y="{y + 6}" text-anchor="middle" font-family="monospace" font-size="19" font-weight="700" fill="{color}">{mean:.5f}</text>',
            ]
        )
    svg.extend(
        [
            '<text x="25" y="579" font-size="16">Vertical bars show means. Horizontal position shows held-out concordance. Chance is 0.50. Higher is better.</text>',
            "</g></svg>",
        ]
    )
    return "\n".join(svg) + "\n"


def table_row(*args):
    return "| " + " | ".join(str(v) for v in args) + " |"


def scores(worlds, example=False):
    field = "example" if example else "means"
    return "\n".join(
        table_row(name, *(f"{worlds[w][field][p]:.5f}" for w in TASK)) for p, name in NAMES.items()
    )


def contrasts(worlds):
    lines = []
    for w, contrast, name in [
        ("nonlinear", "primary", "Nonlinear · pretrained + fine-tuned − scratch"),
        ("linear", "primary", "Linear · pretrained + fine-tuned − scratch"),
        ("null", "primary", "No signal · pretrained + fine-tuned − scratch"),
        ("nonlinear", "adaptation", "Nonlinear · fine-tuned − unchanged"),
        ("nonlinear", "slow_adaptation", "Nonlinear · slow update − unchanged"),
        ("nonlinear", "versus_ridge", "Nonlinear · fine-tuned − target ridge"),
        ("nonlinear", "source_comparison", "Nonlinear · unchanged source network − source ridge"),
    ]:
        a = worlds[w][contrast]
        lines.append(
            table_row(
                name,
                delta(a["mean"]),
                f"{a['sd']:.5f}",
                f"{a['se']:.5f}",
                interval(a),
                f"{a['wins']} / {a['ties']} / {a['losses']}",
            )
        )
    return "\n".join(lines)


def diagnostic(worlds):
    return "\n".join(
        table_row(
            name,
            f"{worlds['nonlinear']['training_means'][arm]:.5f}",
            f"{worlds['nonlinear']['means'][arm]:.5f}",
            f"{worlds['null']['training_means'][arm]:.5f}",
            f"{worlds['null']['means'][arm]:.5f}",
        )
        for arm, name in NAMES.items()
    )


def text_report(data):
    worlds = data["worlds"]
    main = worlds["nonlinear"]
    p = main["primary"]
    a = main["adaptation"]
    m = main["means"]
    check(
        p["interval"][0] > 0
        and a["interval"][1] < 0
        and main["slow_adaptation"]["interval"][0] < 0 < main["slow_adaptation"]["interval"][1]
        and m["ridge_source"] > m["source_only"]
        and m["ridge_target"] > m["scratch"]
        and all(abs(v - 0.5) < 0.01 for v in worlds["null"]["means"].values())
        and worlds["null"]["primary"]["interval"][0] < 0 < worlds["null"]["primary"]["interval"][1],
        "Revisit the interpretation of changed results",
    )
    example = main["example"]
    low, avg, high = main["target_events"]
    return f"""# Does pretraining help a deep network learn from 62 profiles?

**OncoPredict · 14 December 2026 · Synthetic data only**

[Experiment plan](../docs/transfer_protocol.md) · [Data guide](../docs/synthetic.md) · [Research context](../docs/transfer_sources.md) · [Network](../src/oncopredict/transfer_net.py) · [Per-run scores](transfer_results.csv)

**Yes, in the simulated nonlinear task.** Pretraining followed by fine-tuning beat the same network trained from scratch in **{p["wins"]} of {N}** fresh experiments. Mean held-out concordance rose from **{m["scratch"]:.5f} to {m["pretrained"]:.5f}**. The paired change was **{delta(p["mean"])}**, with a 95% Monte Carlo interval of **{interval(p)}**.

**The extra source data explain why this result needs care.** The pretrained procedure used 10,000 labelled synthetic source profiles and another 1,000 for validation. Training from scratch used only 62 target profiles. In fact, the network that stopped after pretraining averaged **{m["source_only"]:.5f}**, and a linear Cox model trained on the large source dataset averaged **{m["ridge_source"]:.5f}**. These results support the value of a large, closely related labelled dataset in this simulator. They leave the advantage of deep learning itself unproven.

![Each dot represents a new nonlinear experiment. Pretraining improves on scratch. The unchanged network and the source linear model are competitive with fine-tuning.](transfer_comparison.svg)

## What we trained

The network takes 64 correlated measurements, transforms them through two hidden layers of 32 and 8 units and outputs a single score. Its 2,352 trainable parameters were optimized by backpropagation in NumPy. The Cox loss handles incomplete follow-up. A person whose follow-up ended without an event still contributes while under observation. A higher score means the model expects an earlier event relative to other profiles.

Each new experiment used independently drawn source training, source validation, target training and target test sets. Within a scenario, all methods saw the same 2,000 test profiles. All six sets of weights were saved before that test split was loaded or generated for evaluation. The model inputs were the numbered features only. The 62 target training profiles had a mean of {avg:.2f} observed events in the nonlinear task, ranging from {low} to {high}.

- **Scratch** used 20 full-batch Adam updates on 62 target records from a random initialization.
- **Pretrained + fine-tuned** began at the same random initialization. It trained for 60 updates on 10,000 source records, retained the lowest loss on the 1,000 source validation records and made the same 20 target updates as scratch. Both target schedules used a learning rate of 0.002 and fresh optimizer state.
- **Pretrained, unchanged** used the selected source model directly with zero target labels. **Slower fine-tuning** updated that model at one tenth of the learning rate. Both controls were specified before scoring. The median selected source step for the nonlinear scenario was {main["median_step"]:g} of 60.
- The two **linear Cox** controls used the same 64 features and a ridge penalty of one. One used 62 target labels and one used 10,000 source labels. Neither needed the 1,000 validation labels.

## Results on fresh simulations

Concordance (C) is the fraction of comparable pairs ranked correctly. For a pair to count, the earlier observed time must be an event. Equal follow-up times are excluded and tied scores receive half credit. Random ordering averages 0.5. A C of 0.67 means about 67% of comparable pairs are ordered correctly. It provides no individual probability or prediction horizon.

| Method | Nonlinear C | Linear C | No signal C |
|---|---:|---:|---:|
{scores(worlds)}

In the nonlinear task two unobserved factors interact in addition to an additive signal. In the linear task only the additive signal remains. In both, measurements are noisier in the target and the signal points in closely related directions across datasets. In the no-signal task all observed features are independent of both event and censoring times. The near-chance test means are consistent with that control.

### Paired comparisons

The first row was primary. The rest are descriptive checks. Each row subtracts the second model from the first within the same experiment. Wins, ties and losses refer to the first model.

| Contrast | Mean ΔC | SD | Monte Carlo SE | Approx. 95% interval | W / T / L |
|---|---:|---:|---:|---:|---:|
{contrasts(worlds)}

Every mean gives each of the {N} fresh experiments equal weight. The intervals use the sample standard deviation of the paired differences divided by √{N}, multiplied by the two-sided Student critical value with {N - 1} degrees of freedom. They quantify precision for the simulation mean under these choices. The SD column captures variation between experiments. The three scenarios reuse features and initializations within a seed, so we analyze them separately. Secondary intervals have no multiplicity adjustment.

### What went wrong during fine-tuning?

The usual update reduced test concordance relative to the unchanged source network in **{a["losses"]} of {N}** nonlinear experiments. Slowing the update preserved most of the source performance. Its interval against the unchanged network includes zero. This experiment does not establish a best learning rate.

After seeing those results we applied each saved model to the 62 training profiles as an **exploratory overfitting check**. These scores played no role in selection. For models that never used target labels the same 62 profiles provide an additional small evaluation sample.

| Method | Nonlinear, 62 training rows | Nonlinear, 2,000 test rows | No signal, 62 training rows | No signal, 2,000 test rows |
|---|---:|---:|---:|---:|
{diagnostic(worlds)}

In **{main["improved_train_lost_test"]}** nonlinear experiments, standard fine-tuning improved the ranking on the 62 profiles while hurting the ranking on new profiles. With completely random outcomes, scratch still achieved {worlds["null"]["training_means"]["scratch"]:.3f} on those 62 profiles and {worlds["null"]["means"]["scratch"]:.3f} on the test set. These gaps are consistent with overfitting. The no-signal case is a useful reminder that excellent training scores can arise from fitting noise.

## Separate example using the saved CSV files

The default dataset (seed 931701) was excluded from the 100-run means. Its nonlinear scenario has {example["target_events"]} observed training events and {example["test_events"]} observed test events. The following scores are from this single example. It has a much larger scratch-to-pretraining gap than the average across new draws.

| Method | Nonlinear C | Linear C | No signal C |
|---|---:|---:|---:|
{scores(worlds, True)}

## What follows for OncoPredict

These are entirely synthetic profiles with anonymous features. They were never combined with the 62 human participants in GSE26549. The profile counts coincide by design. A synthetic event has no established biological counterpart. The study does not show that synthetic pretraining improves cancer prediction in people, that fewer real records can safely be collected, or that a particular cell will become malignant.

For future comparisons keep the unchanged source model and both linear controls. A useful next question is whether freezing the learned representation and fitting only a small output layer can help under a larger source-to-target change. Test it on fresh seeds with a fixed label budget. A separate experiment with feature-only pretraining would isolate what can be learned without any source labels.

## Reproduction and model access

From the project root in the locked environment, use `make transfer WORKERS=6` to rebuild the synthetic files if needed, train, score, report and verify. Use `make transfer-verify` for verification of the saved run. These targets require no downloads after setup.

The [training runner](../src/oncopredict/transfer.py) writes 303 checkpoint files under `runs/transfer/checkpoints/`. Each contains four networks and two linear coefficient vectors. The default files are `linear.npz`, `nonlinear.npz` and `null.npz`. Numbered files correspond to seeds 931702 through 931801. The manifest records input hashes, weight hashes and validation trajectories. The [CSV](transfer_results.csv) identifies the worked example with `rep=0`. Every other row is one fresh experiment in a named scenario.

To load the saved example in Python with `src` on the module path, use the following. The result contains relative scores for fictional profiles. Keep the test split reserved for evaluation.

```python
from oncopredict.synthetic import load_split
from oncopredict.transfer import ARMS, checkpoint, read_weights, scores

weights = read_weights(checkpoint(0, "nonlinear"))
x, time, event = load_split("target_test", "nonlinear")
by_method = dict(zip(ARMS, scores(weights, x), strict=True))
```

The [verification code](../src/oncopredict/transfer_analysis.py) reloads all saved weights, recalculates all 1,818 test scores and checks the validation choices. It retrains three runs per scenario. A [separate implementation](../scripts/audit_transfer.py) reconstructs all 18 default scores from weights and CSVs, counts comparable pairs directly and checks the three paired pretraining summaries. [Numerical tests](../tests/test_transfer_net.py) compare the loss to explicit risk sets and check gradients by finite differences.
"""


def run(verify=False):
    data, rows = analyze(verify)
    outputs = {
        OUT / "summary.json": (
            json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n"
        ).encode(),
        ROOT / "reports/TRANSFER.md": text_report(data).encode(),
        ROOT / "reports/transfer_comparison.svg": plot(rows).encode(),
        ROOT / "reports/transfer_results.csv": (OUT / "results.csv").read_bytes(),
    }
    for path, blob in outputs.items():
        if verify:
            check(path.read_bytes() == blob, f"Stale transfer result {path.name}")
        else:
            path.write_bytes(blob)
    print(
        "Verified" if verify else "Wrote",
        "synthetic transfer summary, report, plot and results table.",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    run(parser.parse_args().verify)
