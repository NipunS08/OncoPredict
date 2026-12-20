"""Report the complete synthetic interval and cohort growth experiments."""

import argparse
import json

from .cohort import ROOT, require
from .intervals import BASE, OUT, PLAN, SETTINGS, record
from .intervals_analysis import CONTRASTS, assemble

REPORT = ROOT / "reports" / "INTERVALS_DEVELOPMENT.md"
FIGURE = REPORT.with_name("intervals_coverage.svg")
SUMMARY = OUT / "summary.json"
LABELS = {
    "null": "No signal",
    "independent": "Independent",
    "selective": "Selective",
    "enriched": "Enriched + ties",
}


def signed(v):
    return f"{v:+.4f}".replace("-", "−") if abs(v) >= 0.00005 else "0.0000"


def rows(data):
    for setting in SETTINGS:
        for key in CONTRASTS:
            yield LABELS[setting], key, data["settings"][setting][key]


def figure(data):
    """Two independent scales. Exact binomial limits describe Monte Carlo uncertainty."""
    vals = list(rows(data))
    floor = min(0.90, min(r["all"]["percentile"]["ci"][0] for _, _, r in vals))
    floor = int(floor * 20) / 20
    biggest = max(max(r["all"]["estimate"]["sd"], r["all"]["mean_boot_sd"]) for _, _, r in vals)
    ceiling = (int(biggest * 100) + 1) / 100

    def x(p):
        return 215 + 284 * (p - floor) / (1 - floor)

    def u(v):
        return 662 + 277 * v / ceiling

    def line(a, b, c, d, color="#d7e0df", w=1):
        out.append(
            f'<path d="M{a:.2f} {b:.2f} L{c:.2f} {d:.2f}" stroke="{color}" stroke-width="{w}"/>'
        )

    def label(a, b, text, align="start", size=14, bold=400, color="#203537"):
        out.append(
            f'<text x="{a:.2f}" y="{b}" text-anchor="{align}" fill="{color}" font-size="{size}" '
            f'font-weight="{bold}">{text}</text>'
        )

    out = [
        (
            '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1040 558" '
            'role="img" aria-labelledby="title desc">'
        ),
        '<title id="title">How well did the bootstrap capture variability?</title>',
        '<desc id="desc">Left, reference inclusion with exact 95% binomial limits. Right, standard deviations over fresh samples versus mean bootstrap standard deviations. All values appear in the adjacent tables.</desc>',
        '<rect width="1040" height="558" fill="#fbfcfa"/>',
        '<g font-family="system-ui, sans-serif">',
    ]
    label(24, 34, "What did the bootstrap capture?", size=22, bold=700)
    label(
        24,
        59,
        "Simulated cohorts of 62 people   /   160 experiments per setting   /   1,000 resamples per experiment",
    )
    label(215, 95, "Intervals containing the target", size=16, bold=650)
    label(662, 95, "Spread of paired differences", size=16, bold=650)
    for j in range(3):
        v = floor + j * (1 - floor) / 2
        line(x(v), 133, x(v), 454)
        label(x(v), 124, f"{v:.1%}", "middle", 12)
        y = ceiling * j / 2
        line(u(y), 133, u(y), 454)
        label(u(y), 124, f"{y:.3f}", "middle", 12)
    line(x(0.95), 133, x(0.95), 454, "#b76528", 2)
    for j, (setting, key, r) in enumerate(vals):
        y = 153 + j * 40
        row = r["all"]
        info = row["percentile"]
        low, high = info["ci"]
        if j % 2 == 0:
            label(24, y + 5, setting, bold=600)
            if j:
                line(24, y - 20, 1016, y - 20)
        label(166, y + 5, key, bold=600)
        line(x(low), y, x(high), y, "#117166", 3)
        for v in (low, high):
            line(x(v), y - 5, x(v), y + 5, "#117166", 2)
        out.append(f'<circle cx="{x(info["rate"]):.2f}" cy="{y}" r="5" fill="#114e49"/>')
        label(521, y + 5, f"{info['rate']:.1%}", bold=600)
        for offset, value, color in [
            (-5, row["estimate"]["sd"], "#117166"),
            (5, row["mean_boot_sd"], "#675591"),
        ]:
            line(u(0), y + offset, u(value), y + offset, color, 7)
    line(24, 480, 42, 480, "#b76528", 2)
    label(50, 485, "Nominal 95%")
    label(200, 485, "Whiskers show 95% Monte Carlo limits", size=13)
    line(656, 480, 673, 480, "#117166", 7)
    label(680, 485, "Fresh cohorts", size=13)
    line(818, 480, 835, 480, "#675591", 7)
    label(843, 485, "Mean bootstrap", size=13)
    label(24, 515, "G  ·  Coverage minus random review across the 40%, 60% and 80% budgets")
    label(24, 538, "D  ·  Coverage at 60% minus full review")
    return "\n".join(out + ["</g></svg>", ""])


def render(data):
    settings = data["settings"]
    stats = list(rows(data))
    hits = [r["all"]["percentile"]["rate"] for _, _, r in stats]
    ratios = [r["all"]["mean_boot_sd"] / r["all"]["estimate"]["sd"] for _, _, r in stats]
    frequency = (
        f"{min(hits):.1%} in each of the eight comparisons"
        if min(hits) == max(hits)
        else f"between {min(hits):.1%} and {max(hits):.1%} across the eight comparisons"
    )
    lines = [
        "# Step 7 · Do the development intervals describe repeated training?",
        "",
        "**14 December 2026 · Synthetic study · No patient observations or external scores**",
        "",
        "[Step 7 conclusions](STATISTICAL_VALIDATION.md) · [Local protocol](../docs/intervals_protocol.md) · [Methods references](../docs/statistical_sources.md) · [Test sample planning](VALIDATION_SIZE.md)",
        "",
        f"The nominal 95% percentile intervals included their targets at a rate of **{frequency}**. The average bootstrap standard deviation was **{min(ratios):.2f} to {max(ratios):.2f} times** the observed standard deviation over fresh experiments. Inspect both the frequency and width of the intervals before judging them.",
        "",
        "## Which quantities are being estimated?",
        "",
        "- **G** is the change in concordance from choosing records by molecular coverage instead of randomly, using ¼, ½ and ¼ weights on the 40%, 60% and 80% budgets. Positive values favour coverage.",
        "- **D** is concordance with coverage at 60% minus full-review concordance. Negative values favour full review. A value below −0.020 means an observed loss greater than two correct rankings per 100 comparable pairs.",
        "",
        "Here the target for each contrast is the average result of repeating the specified development study on fresh, scorable cohorts. All four settings use two correlated normal inputs. The no-signal setting has independent clocks. The independent setting adds a linear log hazard. Selective censoring shares an unobserved factor with the event clock. Enrichment retains all observed cases, samples censored records and rounds times, so two effects change together.",
        "",
        "Each cohort has 62 people. The procedure reuses the ten three-fold partition seeds, five matched starts, training-only standardization, common 20% prefix, ridge Cox fits and within-fold concordance of the [original analysis](RESULTS.md). A failed fit contributes tied scores. No split or start is counted as a separate patient cohort.",
        "",
        "![Inclusion and variation for each setting and contrast](intervals_coverage.svg)",
        "",
        "## Interval inclusion",
        "",
        "The null targets are exactly zero. Other targets use 4,096 separate development cohorts per setting. Each row then evaluates 160 fresh experiments with 1,000 participant bootstrap attempts apiece. Each resample repeats selection and fitting. A miss below means the entire interval falls below the target. The binomial limits quantify Monte Carlo uncertainty conditional on the reference. The two contrasts share experiments.",
        "",
        "| Setting | Contrast | Target | Hits / evaluable | Inclusion | Exact 95% limits | Below / above | Mean width |",
        "|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for label, key, r in stats:
        a = r["all"]
        p = a["percentile"]
        lo, hi = p["ci"]
        lines.append(
            f"| {label} | {key} | {signed(r['target'])} | {p['hits']}/{a['experiments']} | {p['rate']:.2%} | {lo:.2%}–{hi:.2%} | {p['below']} / {p['above']} | {a['width']['mean']:.4f} |"
        )
    lines += [
        "",
        "A high inclusion frequency may reflect wide intervals. The exact limits quantify error in the estimated frequency, not uncertainty about a patient. The study was exploratory. We did not select a replacement interval based on these results.",
        "",
        "## Spread and centering",
        "",
        "Fresh SD measures variation across outer estimates. Boot SD is the mean of the within-experiment resampling SDs. The ratio divides the latter by the former. Shift is the mean resampled estimate minus its original cohort estimate. A shift measures a recentering of the bootstrap distribution. It does not establish bias against the true target.",
        "",
        "| Setting | Contrast | Outer mean | Fresh SD | Boot SD | Ratio | Shift | Reference MC SE |",
        "|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for label, key, r in stats:
        a = r["all"]
        sd = a["estimate"]["sd"]
        lines.append(
            f"| {label} | {key} | {signed(a['estimate']['mean'])} | {sd:.4f} | {a['mean_boot_sd']:.4f} | {a['mean_boot_sd'] / sd:.2f} | {signed(a['shift']['mean'])} | {r['target_se']:.5f} |"
        )
    lines += [
        "",
        "## Sensitivity to resampling choices",
        "",
        "Compare percentile inclusion after 199 attempts with all 1,000. The basic interval reflects the percentile endpoints around the original estimate. The final two counts check how many full percentile intervals include a target shifted down or up by 1.96 reference Monte Carlo SE. For the null this leaves the exact zero target unchanged. This check cannot capture every source of simulation or modelling uncertainty.",
        "",
        "| Setting | Contrast | First 199 | All 1,000 | Basic | Lower / upper target hits |",
        "|---|---|---:|---:|---:|---:|",
    ]
    for label, key, r in stats:
        a, e = r["all"], r["early"]
        lower, upper = a["sensitivity_hits"]
        lines.append(
            f"| {label} | {key} | {e['percentile']['hits']}/{e['experiments']} | {a['percentile']['hits']}/{a['experiments']} | {a['basic']['hits']}/{a['experiments']} | {lower} / {upper} |"
        )
    lines += [
        "",
        "### Did the intervals resolve either practical question?",
        "",
        "This descriptive check was added after examining partial simulations. It counts percentile lower endpoints above zero for the gain G and above −0.020 for D. These are illustrative thresholds only. A useful full model is a separate requirement. Neither count establishes power, clinical acceptability or savings.",
        "",
        "| Setting | Lower G above 0 | Lower D above −0.020 |",
        "|---|---:|---:|",
    ]
    for s in SETTINGS:
        g, d = (settings[s][k]["all"] for k in CONTRASTS)
        lines.append(
            f"| {LABELS[s]} | {g['lower_above_zero']}/{g['experiments']} | {d['lower_above_minus_02']}/{d['experiments']} |"
        )
    lines += [
        "",
        "## Support, resampling and fit failures",
        "",
        "A draw with fewer than three distinct people of either status or a partition with no usable pair is unsupported. All resamples charge once per distinct profile. Copies stay in the same fold and weight training and pair counts. If a resample changes the number of distinct profiles it changes the selection problem. We report the fallback fraction of all six partial-budget fits separately from full-review fits. The paired numbers are the original outer rate followed by the bootstrap rate among supported runs.",
        "",
        "| Setting | Outer supported | Unsupported draws / attempts | Distinct people | Distinct events | Partial fallback | Full fallback |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    for s in SETTINGS:
        r = settings[s]
        a, b = r["fallback"]
        lines.append(
            f"| {LABELS[s]} | {r['outer']['supported']}/{r['outer']['attempted']} | {r['boot_unsupported']:,}/{r['boot_attempts']:,} | {r['mean_unique']:.2f} | {r['mean_events']:.2f} | {a[0]:.3%} / {b[0]:.3%} | {a[1]:.3%} / {b[1]:.3%} |"
        )
    lines += [
        "",
        "## What happens as the development sample grows?",
        "",
        "Each row uses independently generated cohorts of the stated total size. The 62-person rows are the reference simulations above. Each larger row uses 400 new cohorts. C60 is the coverage score. Parentheses give Monte Carlo SE of the mean. The final column counts observed D below −0.020. That frequency includes training and held-out sampling variability. It cannot quantify the chance of true harm in a future population.",
        "",
        "| Setting | N | Training N | Supported | Mean events | Full C | C60 | G (SE) | D (SE) | Loss > 0.020 |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for s in SETTINGS:
        for n, r in zip([BASE, *PLAN["larger"]], settings[s]["training"]):
            g, d = r["G"], r["D"]
            lines.append(
                f"| {LABELS[s]} | {n} | {2 * n // 3}–{(2 * n + 2) // 3} | {r['supported']:,}/{r['attempted']:,} | {r['mean_events']:.1f} | {r['full']['mean']:.4f} | {r['partial']['mean']:.4f} | {signed(g['mean'])} ({g['se']:.5f}) | {signed(d['mean'])} ({d['se']:.5f}) | {r['loss']:.1%} |"
            )
    lines += [
        "",
        "As training size changes, both the comparison and its spread can change. The table below gives SD over fresh studies and Monte Carlo SE for the estimated loss frequency, in percentage points. These are separate from the standard errors of the means above.",
        "",
        "| Setting | G SD at 62 / 124 / 248 | D SD at 62 / 124 / 248 | Loss frequency SE at 62 / 124 / 248 |",
        "|---|---:|---:|---:|",
    ]
    for s in SETTINGS:
        a = settings[s]["training"]
        g, d = (" / ".join(f"{item[k]['sd']:.4f}" for item in a) for k in CONTRASTS)
        se = " / ".join(f"{100 * item['loss_se']:.2f}" for item in a)
        lines.append(f"| {LABELS[s]} | {g} | {d} | {se} |")
    lines += [
        "",
        "## Numerical sensitivity",
        "",
        "When gains differ by no more than 10⁻¹², the simulation selects the first candidate in the common random order within that distance of the maximum. This makes algebraic ties reproducible across arithmetic implementations. The previous studies retain their existing strict maximum. Two checks quantify the difference. In the first, the same compiled evaluator uses strict selection for every outer cohort. In the second, the original Python implementation repeats the first five cohorts per setting. A change counts if either contrast moves by more than 10⁻¹².",
        "",
        "| Setting | Comparison | Changed / checked | Mean absolute shift G / D | Maximum absolute shift G / D |",
        "|---|---|---:|---:|---:|",
    ]
    for s in SETTINGS:
        for code, label in [("native", "Strict compiled"), ("python", "Original Python")]:
            r = settings[s][code]
            g, d = r["mean_abs"]
            mg, md = r["max_abs"]
            lines.append(
                f"| {LABELS[s]} | {label} | {r['different']}/{r['pairs']} | {g:.6f} / {d:.6f} | {mg:.6f} / {md:.6f} |"
            )
    lines += [
        "",
        "## Reproduction",
        "",
        "The [estimator](../src/oncopredict/intervals_engine.cpp) uses the [original Python folds and permutations](../src/oncopredict/intervals_engine.py). The [driver](../src/oncopredict/intervals.py) records generated data summaries and digests. The [audit](../src/oncopredict/intervals_analysis.py) checks pairing, attempt counts, support, arithmetic and deterministic refits. The [parity tests](../tests/test_intervals_parity.py) independently reconstruct predictions with Python, including weighted ties and constant-score failures.",
        "",
        "Run `make intervals-development` to regenerate this study, or `make intervals-report` to rebuild this report from the local blocks. Run `make intervals-verify` to check both Step 7 studies after both have completed. The repeated folds, settings and Monte Carlo intervals provide no independent biological validation.",
        "",
    ]
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = assemble(verify=args.verify)
    doc = render(result)
    chart = figure(result)
    if args.verify:
        require(
            json.loads(SUMMARY.read_text()) == result
            and REPORT.read_text() == doc
            and FIGURE.read_text() == chart,
            "Stale Step 7 development report",
        )
        print("Verified all development ledgers, interval arithmetic, table and figure.")
    else:
        record(SUMMARY, result)
        REPORT.parent.mkdir(exist_ok=True, parents=True)
        REPORT.write_text(doc)
        FIGURE.write_text(chart)
        print(doc.splitlines()[6])


if __name__ == "__main__":
    main()
