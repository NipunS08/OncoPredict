"""Dependency-free accessible SVG figures for platform compatibility and the simulation."""

from xml.sax.saxutils import escape

import numpy as np

from .benchmark import BUDGET
from .cohort import require

INK, BODY, LINE = "#132f43", "#405f74", "#d2dee3"
TEAL, RUST, PURPLE, AMBER = "#007568", "#b44b20", "#6651a6", "#a06510"


class Figure:
    def __init__(self, height, section, title, description):
        self.svg = [
            (
                f'<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="{height}" '
                f'viewBox="0 0 1200 {height}" role="img" aria-labelledby="title desc">'
            ),
            f'<title id="title">{escape(title)}</title><desc id="desc">{escape(description)}</desc>',
            f'<rect width="1200" height="{height}" fill="white"/>',
            '<g font-family="Helvetica, Arial, sans-serif">',
        ]
        self.label(38, 37, "ONCOPREDICT    /    STEP 20      •      " + section, 14, TEAL, 700)
        self.label(38, 82, title, 32, INK, 700)

    def label(self, x, y, s, size=16, color=INK, weight=400, anchor="start"):
        self.svg.append(
            f'<text x="{x:.2f}" y="{y:.2f}" fill="{color}" font-size="{size}" '
            f'font-weight="{weight}" text-anchor="{anchor}">{escape(str(s))}</text>'
        )

    def rect(self, x, y, w, h, fill):
        self.svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{fill}"/>')

    def line(self, points, color, width=1, dash=""):
        coordinates = " ".join(f"{x:.2f},{y:.2f}" for x, y in points)
        pattern = f' stroke-dasharray="{dash}"' if dash else ""
        self.svg.append(
            f'<polyline points="{coordinates}" stroke="{color}" stroke-width="{width}" '
            f'fill="none" stroke-linejoin="round"{pattern}/>'
        )

    def dot(self, x, y, color, r=5):
        self.svg.append(
            f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{color}" '
            'stroke="white" stroke-width="1.2"/>'
        )

    def finish(self):
        return "\n".join([*self.svg, "</g></svg>", ""])


def coverage(losses, checks):
    require(
        losses.shape == (4764, 2) and not any(checks["gates"].values()), "Unexpected eligibility"
    )
    a = checks["source"]
    b = checks["common_symbols_only"]
    fig = Figure(
        625,
        "PLATFORM CHECK",
        "How much of each expression pattern survives?",
        "Only 861 of 4,764 patterns retained 70 percent of squared loading weight on "
        "the source list. The required minimum was 2,382 patterns. Both checks failed.",
    )
    fig.label(
        38,
        116,
        "Each curve counts patterns that retain at least the share of squared loading weight shown below.",
        18,
        BODY,
    )
    for left, color, text, dash in [
        (80, TEAL, "Source list     19,036 symbols", ""),
        (404, PURPLE, "Shared list     11,879 symbols", "8 4"),
    ]:
        fig.line([(left, 157), (left + 34, 157)], color, 3, dash)
        fig.label(left + 46, 163, text, 16, color, 700)

    def x(v):
        return 84 + 630 * v

    def y(v):
        return 471 - 263 * v

    for percent in (0, 25, 50, 75, 100):
        yp = y(percent / 100)
        fig.line(
            [(x(0), yp), (x(1), yp)],
            BODY if percent == 50 else LINE,
            1.4 if percent == 50 else 1,
            "5 4" if percent == 50 else "",
        )
        fig.label(72, yp + 5, f"{percent}%", 15, BODY, 400, "end")
    for percent in (0, 20, 40, 60, 70, 80, 100):
        xp = x(percent / 100)
        fig.line(
            [(xp, y(1)), (xp, y(0))], RUST if percent == 70 else LINE, 1.6 if percent == 70 else 1
        )
        fig.label(
            xp,
            497,
            f"{percent}%",
            15,
            RUST if percent == 70 else BODY,
            700 if percent == 70 else 400,
            "middle",
        )
    fig.label(x(0.7), 198, "70% cutoff", 15, RUST, 700, "middle")
    fig.label(400, 528, "Minimum retained weight per pattern", 16, INK, 700, "middle")
    for i, (color, dash) in enumerate([(TEAL, ""), (PURPLE, "8 4")]):
        fractions = np.linspace(0, 1, 401)
        survival = [(losses[:, i] <= 1 - v + 1e-12).mean() for v in fractions]
        fig.line([(x(v), y(c)) for v, c in zip(fractions, survival)], color, 3.2, dash)
        fig.dot(x(0.70), y(survival[280]), color, 6)
    fig.rect(755, 145, 408, 383, "#eff5f6")
    fig.label(780, 179, "At the fixed 70% cutoff", 21, INK, 700)
    fig.label(780, 208, "Minimum required     2,382 of 4,764", 16, BODY)
    for j, (stats, label, color) in enumerate([(a, "Source", TEAL), (b, "Shared", PURPLE)]):
        n = stats["axes_pass"]
        sy = 255 + 88 * j
        fig.label(780, sy, label, 17, INK, 700)
        fig.label(1134, sy, f"{n:,} patterns    {n / 4764:.1%}", 17, color, 700, "end")
        fig.rect(780, sy + 14, 354, 14, "#cfdee3")
        fig.rect(780, sy + 14, 354 * n / 4764, 14, color)
        fig.line([(957, sy + 9), (957, sy + 33)], INK, 2)
    fig.line([(780, 397), (1134, 397)], LINE)
    fig.label(780, 428, "Gene coverage also fell short", 18, INK, 700)
    fig.label(780, 461, f"{a['matched']:,} of 13,934 model symbols matched", 16, BODY)
    fig.label(780, 487, f"the source list ({a['fraction']:.2%} vs 70% required).", 16, BODY)
    fig.rect(38, 557, 1125, 48, "#fbefe8")
    fig.label(
        56,
        588,
        "Decision     Stop before fitting to patient outcomes. Use the retained patterns only for a simulation.",
        18,
        RUST,
        700,
    )
    return fig.finish()


def simulations(curves, post):
    fig = Figure(
        835,
        "FICTIONAL PROFILES ONLY",
        "What survived the gene shuffle?",
        "In 50 simulations, shuffling preserved ranking in the first setting. In 100 "
        "new simulations, removing each profile's overall mean reduced the shuffled "
        "control to chance. These experiments used no patient outcomes.",
    )
    fig.label(
        38,
        117,
        "First experiment     •     50 cohorts of 62 profiles, five random review starts and three planted outcome settings.",
        17,
        BODY,
    )
    legend = [
        ("rav", "Pretrained", TEAL, ""),
        ("shuffled", "Shuffled genes", RUST, "6 4"),
        ("hallmark", "Hallmarks", PURPLE, ""),
        ("pca", "PCA", INK, "3 3"),
        ("gaussian", "Random projections", AMBER, "9 4 2 4"),
    ]
    for xp, (_, label, color, dash) in zip((46, 253, 511, 737, 884), legend):
        fig.line([(xp, 153), (xp + 36, 153)], color, 3, dash)
        fig.label(xp + 46, 159, label, 16, color, 700)
    for i, (setting, title) in enumerate(
        [
            ("rav_signal", "Pretrained signal"),
            ("pathway_signal", "Pathway signal"),
            ("null", "No signal"),
        ]
    ):
        left = 89 + i * 381

        def point(b, v, origin=left):
            require(0.47 <= v <= 0.705, "Value outside plot")
            return origin + 2.95 * b, 399 - 830 * (v - 0.47)

        fig.label(left + 148, 200, title, 19, INK, 700, "middle")
        for value in (0.50, 0.55, 0.60, 0.65, 0.70):
            u, v = point(0, value)
            fig.line([(u, v), (u + 295, v)], BODY if value == 0.50 else LINE, 1.2)
            fig.label(u - 8, v + 5, f"{value:.2f}", 14, BODY, 400, "end")
        for budget in (5, 20, 40, 60, 80, 100):
            u, v = point(budget, 0.47)
            fig.label(u, v + 18, str(budget), 14, BODY, 400, "middle")
        for name, _, color, dash in reversed(legend):
            data = curves[setting, "random", name]
            points = [point(b, c) for b, c in zip(BUDGET, data)]
            fig.line(points, color, 2.9 if name in ("rav", "shuffled", "hallmark") else 2, dash)
            fig.dot(*points[4], color, 4)
    fig.label(
        600,
        451,
        "Horizontal axis    Review budget (%)          Vertical axis    Concordance (0.50 is chance)          Dots    60% review",
        16,
        BODY,
        500,
        "middle",
    )
    fig.rect(36, 478, 1128, 323, "#f0f5f6")
    fig.label(
        58,
        514,
        "Follow-up experiment     /     100 fresh cohorts with pretrained signal",
        22,
        INK,
        700,
    )
    fig.label(
        58,
        545,
        "Subtract each profile’s average over the matched genes, then repeat the comparison at 60% random review.",
        17,
        BODY,
    )
    fig.label(58, 591, "Representation", 16, BODY, 700)
    fig.label(916, 591, "Original", 16, BODY, 700, "end")
    fig.label(1119, 591, "Mean removed", 16, BODY, 700, "end")

    def at(c):
        return 301 + 2080 * (c - 0.49)

    for tick in (0.50, 0.55, 0.60, 0.65, 0.70):
        fig.label(at(tick), 591, f"{tick:.2f}", 14, BODY, 400, "middle")
        fig.line([(at(tick), 600), (at(tick), 729)], BODY if tick == 0.50 else LINE)
    for j, (model, label, color) in enumerate(
        [
            ("rav", "Pretrained", TEAL),
            ("shuffled", "Shuffled genes", RUST),
            ("mean", "Average alone", INK),
        ]
    ):
        yp = 624 + 43 * j
        fig.label(58, yp + 6, label, 17, color, 700)
        orig = post[model]
        if model != "mean":
            centered = post["centered_" + model]
            fig.line([(at(orig), yp), (at(centered), yp)], color, 3)
            fig.dot(at(centered), yp, "white", 6)
            fig.rect(at(centered) - 5, yp - 5, 10, 10, color)
            label2 = f"{centered:.4f}"
        else:
            label2 = "—"
        fig.dot(at(orig), yp, color, 7)
        fig.label(916, yp + 6, f"{orig:.4f}", 17, color, 700, "end")
        fig.label(1119, yp + 6, label2, 17, color, 700, "end")
    fig.line([(58, 743), (1138, 743)], LINE)
    fig.label(
        58,
        776,
        "Circles show original scores. Squares show scores after subtraction. The shuffled control fell to chance.",
        17,
        INK,
        700,
    )
    return fig.finish()
