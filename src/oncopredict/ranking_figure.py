"""Outcome comparisons on a single concordance scale for the locked ranking study."""

from math import ceil
from xml.sax.saxutils import escape

from .active_report import delta
from .pretraining import require

GROUPS = (
    (
        "01    Changing the training objective",
        (
            ("primary", "Balanced − Cox"),
            ("uniform", "Balanced − uniform pairs"),
            ("neural", "Neural ranking − neural Cox"),
            ("capacity", "Neural ranking − balanced"),
            ("neural_vs_cox", "Neural ranking − Cox"),
        ),
    ),
    (
        "02    Changing the review strategy",
        (
            ("area", "Balanced − Cox, average over budgets"),
            ("pooled", "Balanced − Cox, pooled selection"),
            ("interaction", "Change in gain, feature-only vs random"),
        ),
    ),
    (
        "03    Testing the review budget",
        (
            ("random", "Balanced − balanced, random selection"),
            ("full", "Balanced − balanced with all 62"),
            ("full_cox", "Balanced − Cox with all 62"),
        ),
    ),
)


def plot(data):
    by_name = {r["contrast"]: r for r in data["contrasts"]}
    require(set(by_name) == {k for _, group in GROUPS for k, _ in group}, "Missing plot intervals")
    span = max(abs(r[key]) * 1000 for r in by_name.values() for key in ("low", "high", "threshold"))
    gap = max(1, ceil(span / 3))
    ink, muted = "#122e43", "#425f73"
    accent, gold = "#007464", "#b35914"
    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="860" viewBox="0 0 1200 860" role="img" aria-labelledby="t d">',
        '<title id="t">Does ranking earlier events directly improve concordance?</title>',
        (
            '<desc id="d">Eleven paired estimates with simultaneous 95% Monte Carlo intervals. '
            "Positive values favour the first method. Each orange diamond marks a prespecified threshold. "
            "The accompanying report tabulates all intervals and decisions.</desc>"
        ),
        '<rect width="1200" height="860" fill="#fff"/>',
        '<g font-family="system-ui, Helvetica, sans-serif">',
    ]

    def text(x, y, label, size=16, color=ink, weight=400, anchor="start"):
        parts.append(
            f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" font-weight="{weight}" text-anchor="{anchor}">{escape(label)}</text>'
        )

    def line(x, y, x2, y2, stroke, width=1):
        parts.append(
            f'<path d="M{x:.2f} {y} L{x2:.2f} {y2}" stroke="{stroke}" stroke-width="{width}"/>'
        )

    def diamond(x, y):
        parts.append(
            f'<path d="M{x:.2f} {y - 7}l7 7 -7 7 -7 -7Z" stroke="white" stroke-width="1.4" fill="{gold}"/>'
        )

    def pos(value):
        return 650 + value * 1000 * 73 / gap

    text(32, 39, "ONCOPREDICT    /    STEP 18     •     SYNTHETIC DATA", 14, accent, 700)
    text(32, 85, "Does ranking earlier events directly improve concordance?", 31, ink, 700)
    text(
        32,
        117,
        "400 independent draws   ·   12 matched conditions   ·   38 feature-only reviews unless specified   ·   Complete event times",
        17,
        muted,
    )
    line(32, 150, 64, 150, accent, 3)
    parts.append(f'<circle cx="48" cy="150" r="5" fill="{accent}"/>')
    text(76, 156, "Mean and simultaneous 95% interval", 15)
    diamond(399, 150)
    text(416, 156, "Decision threshold", 15)
    text(1170, 156, "Positive values favour the first method", 15, muted, 500, "end")
    text(32, 198, "Comparison", 15, muted, 600)
    text(650, 185, "Change in C × 1,000", 14, muted, 600, "middle")
    text(1040, 198, "Change in C   [95% interval]", 15, muted, 600, "middle")
    for tick in range(-3, 4):
        text(
            pos(tick * gap / 1000), 207, str(tick * gap).replace("-", "−"), 14, muted, 500, "middle"
        )
    y = 222
    for title, group in GROUPS:
        parts.append(f'<rect x="18" y="{y}" width="1164" height="34" rx="5" fill="#eaf1f5"/>')
        text(32, y + 23, title, 16, ink, 700)
        y += 34
        for tick in range(-3, 4):
            x = pos(tick * gap / 1000)
            line(
                x,
                y,
                x,
                y + 40 * len(group),
                muted if tick == 0 else "#dbe4e9",
                1.6 if tick == 0 else 1,
            )
        for key, label in group:
            r = by_name[key]
            color = accent if key in ("primary", "neural", "uniform") else "#345d93"
            left, mid, right, target = (pos(r[k]) for k in ("low", "mean", "high", "threshold"))
            y += 20
            text(32, y + 6, label, 16, ink, 650 if key == "primary" else 400)
            line(left, y, right, y, color, 3)
            for x in (left, right):
                line(x, y - 6, x, y + 6, color, 2)
            parts.append(f'<circle cx="{mid:.2f}" cy="{y}" r="5.3" fill="{color}"/>')
            line(target, y - 10, target, y - 2, gold)
            diamond(target, y - 12)
            text(
                1040,
                y + 6,
                f"{delta(r['mean'])}   [{delta(r['low'])}, {delta(r['high'])}]",
                16,
                ink,
                600 if key == "primary" else 400,
                "middle",
            )
            y += 20
        y += 7
    text(
        32,
        816,
        "Cox and balanced refer to the linear models. Balanced gives each eligible event the same total weight.",
        16,
        muted,
    )
    text(
        32,
        841,
        "The scale at the top uses thousandths. The numbers on the right are in concordance units. All results apply to this simulator.",
        15,
        muted,
    )
    return "\n".join([*parts, "</g></svg>\n"])
