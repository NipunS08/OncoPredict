"""Accessible, stand-alone SVG figures for the fictional capacity study."""

from xml.sax.saxutils import escape

from .active_report import delta
from .hybrid_stats import BUDGETS
from .pretraining import require

INK = "#132f43"
SLATE = "#476175"
GRID = "#d5e1e6"
TEAL = "#007568"
ORANGE = "#a7471d"
BLUE = "#325f95"
LABELS = {
    "primary": "Hybrid − linear Cox",
    "recovery": "Hybrid − original network",
    "linear": "Hybrid − linear ranking",
    "area": "Hybrid − Cox, average over budgets",
    "penalty": "Stronger penalty − original",
    "width": "Four units − eight, lighter penalty",
    "compact": "Four units − eight, stronger penalty",
    "dropout": "Dropout − original",
    "early": "Early stopping − original",
    "depth": "Two layers − one, four units",
    "skip": "Hybrid − two layers alone",
    "ensemble": "Three networks − one, strong penalty",
    "full": "Hybrid at 38 − Cox at 62",
}


class Canvas:
    def __init__(self, height, title, desc):
        self.parts = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="1210" height="{height}" viewBox="0 0 1210 {height}" role="img" aria-labelledby="title desc">',
            f'<title id="title">{escape(title)}</title><desc id="desc">{escape(desc)}</desc>',
            f'<rect width="1210" height="{height}" fill="white"/>',
            '<g font-family="system-ui, Helvetica, sans-serif">',
        ]
        self.text(32, 36, "ONCOPREDICT    /    STEP 19     •     SIMULATION STUDY", 14, TEAL, 700)
        self.text(32, 80, title, 30, INK, 700)

    def text(self, x, y, label, size=16, color=INK, weight=400, anchor="start"):
        self.parts.append(
            f'<text x="{x:.2f}" y="{y:.2f}" fill="{color}" font-size="{size}" font-weight="{weight}" text-anchor="{anchor}">{escape(str(label))}</text>'
        )

    def line(self, x, y, u, v, color=GRID, width=1):
        self.parts.append(
            f'<path d="M{x:.2f} {y:.2f}L{u:.2f} {v:.2f}" stroke="{color}" stroke-width="{width}"/>'
        )

    def rect(self, x, y, w, h, color):
        self.parts.append(
            f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" fill="{color}"/>'
        )

    def dot(self, x, y, color, r=5):
        self.parts.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{color}"/>')

    def render(self):
        return "\n".join([*self.parts, "</g></svg>\n"])


def contrasts(data):
    c = Canvas(
        878,
        "Did the neural correction improve on linear Cox?",
        "The hybrid improved on the original network. Its score fell slightly below linear Cox. "
        "Intervals use 400 independent simulation draws. The report includes the numeric data.",
    )
    c.text(
        32,
        113,
        "Paired differences in complete-time concordance at 38 reviews unless stated. Each point averages 12 conditions within each draw.",
        16,
        SLATE,
    )
    c.text(32, 152, "Comparison", 15, INK, 650)
    c.text(658, 144, "Change in C × 1,000", 15, INK, 650, "middle")
    c.text(1044, 152, "Mean   [simultaneous 95% interval]", 15, INK, 650, "middle")
    records = {r["contrast"]: r for r in data["contrasts"]}
    require(records.keys() == LABELS.keys(), "Missing plot comparison")

    def at(value):
        require(-0.016 <= value <= 0.008, "Check chart limits")
        return 738 + 20000 * value

    for tick in range(-16, 9, 4):
        c.text(at(tick / 1000), 168, str(tick).replace("-", "−"), 14, SLATE, 450, "middle")
    y = 180
    for title, keys in (
        (
            "01    Frozen hybrid against its references",
            ("primary", "recovery", "linear", "area", "full"),
        ),
        (
            "02    Individual changes to network design",
            ("penalty", "width", "compact", "dropout", "early", "depth", "skip", "ensemble"),
        ),
    ):
        c.rect(18, y, 1174, 33, "#eaf1f5")
        c.text(32, y + 23, title, 16, INK, 700)
        y += 33
        for tick in range(-16, 9, 4):
            x = at(tick / 1000)
            c.line(x, y, x, y + 39 * len(keys), GRID if tick else SLATE, 1 if tick else 1.7)
        for name in keys:
            r = records[name]
            lo, x, hi = (at(r[f]) for f in ("low", "mean", "high"))
            color = TEAL if r["low"] > 0 else ORANGE if r["high"] < 0 else BLUE
            y += 20
            weight = 700 if name == "primary" else 450
            c.text(32, y + 6, LABELS[name], 16, INK, weight)
            c.line(lo, y, hi, y, color, 3)
            for edge in (lo, hi):
                c.line(edge, y - 6, edge, y + 6, color, 2)
            c.dot(x, y, color)
            c.text(
                1044,
                y + 6,
                f"{delta(r['mean'])}   [{delta(r['low'])}, {delta(r['high'])}]",
                16,
                INK,
                weight,
                "middle",
            )
            y += 19
        y += 8
    c.text(
        32,
        808,
        "Positive favours the first model. Blue intervals include zero. Colours describe direction only.",
        16,
        SLATE,
    )
    c.text(
        32,
        834,
        "The hybrid adds a two-layer network to a fixed linear Cox score. Its planned gain over Cox was +0.005.",
        16,
        SLATE,
    )
    c.text(
        32,
        858,
        "400 held-out draws   •   Monte Carlo intervals adjusted across all 13 comparisons   •   No patient data",
        14,
        SLATE,
        600,
    )
    return c.render()


def budgets(data):
    c = Canvas(
        674,
        "How often was early stopping feasible?",
        "At four reviews no split worked. At 38 reviews, 4,093 of 4,800 subsets allowed validation. "
        "The right panel shows mean score differences against Cox at seven budgets.",
    )
    c.text(
        32,
        113,
        "Each budget contains 4,800 matched subsets from 400 simulated draws. Shorter follow-up can leave few usable outcomes.",
        16,
        SLATE,
    )
    c.text(32, 167, "Training and validation support", 20, INK, 700)
    c.text(650, 167, "Change from Cox in concordance × 1,000", 20, INK, 700)
    for x, label, color in [
        (32, "Constant", "#c4d3dc"),
        (171, "Full 48 steps", "#e5a15e"),
        (339, "Usable split", TEAL),
    ]:
        c.rect(x, 194, 14, 14, color)
        c.text(x + 21, 207, label, 15)
    for x, label, color in [
        (650, "Original", ORANGE),
        (783, "Stronger penalty", BLUE),
        (986, "Hybrid", TEAL),
    ]:
        c.dot(x + 6, 201, color)
        c.text(x + 19, 207, label, 15)
    c.text(32, 250, "Reviews", 14, SLATE, 650)
    c.text(505, 250, "Usable", 14, SLATE, 650)
    for tick in (-8, -6, -4, -2, 0):
        x = 1100 + 54 * tick
        c.text(x, 250, str(tick).replace("-", "−"), 14, SLATE, 550, "middle")
        c.line(x, 264, x, 575, GRID if tick else SLATE, 1 if tick else 1.7)
    curves = {(r["budget"], r["model"]): r for r in data["curves"] if r["condition"] == "all"}
    for j, b in enumerate(BUDGETS):
        r = data["stopping"][j]
        y = 286 + 44 * j
        c.text(64, y + 6, b, 17, INK, 700 if b == 38 else 450, "middle")
        start = 117
        for name, color in (("constant", "#c4d3dc"), ("fallback", "#e5a15e"), ("eligible", TEAL)):
            w = 366 * r[name] / r["subsets"]
            c.rect(start, y - 10, w, 20, color)
            start += w
        c.text(505, y + 6, f"{r['eligible'] / r['subsets']:.1%}", 16, INK, 600)
        c.line(658, y, 1100, y, GRID)
        for i, (name, color) in enumerate(
            (("original", ORANGE), ("strong", BLUE), ("residual", TEAL))
        ):
            val = curves[b, name]["minus_cox"] * 1000
            require(-8 <= val <= 1, "Inspect budget chart scale")
            c.dot(1100 + 54 * val, y + 9 * (i - 1), color, 4.5)
    c.text(
        32,
        609,
        "Constant means too few events for any fit. Full 48 steps means the network could train but the internal split was unusable.",
        16,
        SLATE,
    )
    c.text(
        32,
        635,
        "A usable split could still select all 48 steps. The right panel shows descriptive means for three models trained on the same records.",
        16,
        SLATE,
    )
    c.text(
        32,
        659,
        "The vertical zero line is the linear Cox reference. The full report gives paired uncertainty for the planned contrasts.",
        14,
        SLATE,
        550,
    )
    return c.render()
