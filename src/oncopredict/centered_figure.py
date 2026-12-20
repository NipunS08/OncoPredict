"""Accessible SVG learning curves for the two Step 21 decision settings."""

import numpy as np

from .centered_design import BUDGETS
from .cohort import require
from .foundation_figure import AMBER, BODY, INK, LINE, PURPLE, RUST, TEAL, Figure

SERIES = (
    ("rav", "Centered RAV", TEAL, ""),
    ("shuffle", "Shuffled RAV, mean of 5", RUST, "7 4"),
    ("pca", "Principal components", PURPLE, ""),
    ("hallmark", "Hallmark ranks", AMBER, "3 4"),
    ("mean", "Profile mean only", BODY, "2 3"),
)
PANELS = (("reserved", "Reserved checkpoint signal"), ("pathway", "Hallmark pathway signal"))


def curves(lookup):
    values = [lookup[w, "random", m][b] for w, _ in PANELS for m, *_ in SERIES for b in range(7)]
    require(len(BUDGETS) == 7 and all(0 <= v <= 1 for v in values), "Unexpected curve values")
    low = min(0.45, np.floor(min(values) * 20) / 20)
    high = np.ceil(max(values) * 20) / 20
    ticks = round((high - low) * 20)
    fig = Figure(
        640,
        "SIMULATION",
        "Frozen axes after removing each profile's average",
        "Mean held-out concordance across 200 independent synthetic train and test pairs, "
        "random review order, for the reserved checkpoint and Hallmark pathway settings.",
    )
    fig.svg[4] = fig.svg[4].replace("STEP 20", "STEP 21")
    fig.label(
        38, 116, "Mean held-out concordance by share of 62 training records reviewed", 18, BODY
    )
    for x, (_, name, color, dash) in zip((90, 290, 545, 775, 975), SERIES, strict=True):
        fig.line([(x, 152), (x + 30, 152)], color, 3, dash)
        fig.label(x + 38, 157, name, 14, color, 700)
    for p, (world, title) in enumerate(PANELS):
        left, top, width, height = 90 + p * 570, 205, 480, 340
        fig.label(left, top - 14, title, 18, INK, 700)

        def px(b, left=left, width=width):
            return left + width * (BUDGETS[b] - 5) / 95

        def py(v, top=top, height=height):
            return top + height * (high - v) / (high - low)

        for k in range(ticks + 1):
            v = low + 0.05 * k
            fig.line([(left, py(v)), (left + width, py(v))], LINE)
            fig.label(left - 10, py(v) + 5, f"{v:.2f}", 13, BODY, anchor="end")
        if low < 0.5 < high:
            fig.line([(left, py(0.5)), (left + width, py(0.5))], BODY, 1, "2 4")
        for b, budget in enumerate(BUDGETS):
            fig.label(px(b), top + height + 24, f"{budget}%", 13, BODY, anchor="middle")
        for model, _, color, dash in SERIES:
            series = lookup[world, "random", model]
            points = [(px(b), py(v)) for b, v in enumerate(series)]
            fig.line(points, color, 2.5, dash)
            for point in points:
                fig.dot(*point, color, 3.5)
    fig.label(
        38,
        610,
        "Fictional profiles only. The dotted line marks chance. No patient data were scored.",
        14,
        BODY,
    )
    return fig.finish()
