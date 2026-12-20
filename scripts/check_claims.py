"""Check headline numbers in the README, summary, status page and manuscript against sources.

Standard library only. Each claim renders a sentence fragment from machine-readable results
and requires it verbatim in the document. Claims that need local real-data ledgers under
runs/ are skipped, and counted, when those ledgers are absent (for example in a fresh clone
before make reproduce).
"""

import csv
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MINUS = "−"
LOCAL = ("runs/uncertainty.json", "runs/budget/study.json")


def s(x, d):
    """Signed, with a typographic minus, as the documents print it."""
    text = f"{abs(x):.{d}f}"
    return ("+" if x >= 0 else MINUS) + text


def u(x, d):
    return f"{abs(x):.{d}f}"


def load(name):
    path = ROOT / name
    if name.endswith(".json"):
        return json.loads(path.read_text())
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def row(name, **match):
    rows = [r for r in load(name) if all(r[k] == v for k, v in match.items())]
    if len(rows) != 1:
        raise ValueError(f"{name}: expected one row for {match}, found {len(rows)}")
    return {k: (float(v) if _number(v) else v) for k, v in rows[0].items()}


def _number(v):
    try:
        float(v)
        return True
    except (TypeError, ValueError):
        return False


def precision_minimum(true_c, width):
    hits = [
        int(r["nominal_events"])
        for r in load("reports/frozen_precision.csv")
        if float(r["true_c"]) == true_c and float(r["half_width"]) <= width
    ]
    return min(hits)


def claims():
    """(documents, rendered fragment, local ledgers needed)."""
    unc = lambda: load("runs/uncertainty.json")
    bud = lambda: load("runs/budget/study.json")["results"]["original"]["policies"]["coverage"]
    s8 = load("runs/ordering/summary.json")["synthetic"]["heavy"]["methods"]["coverage"]["paired"]
    s15p = row("reports/blend_contrasts.csv", contrast="pooled")
    s15f = row("reports/blend_contrasts.csv", contrast="full")
    s15r = row("reports/blend_contrasts.csv", contrast="random")
    s17 = row("reports/decomposition_decomposition.csv", condition="all", budget="38")
    c18 = {
        m: row("reports/ranking_curves.csv", condition="all", budget="38", policy="static", model=m)
        for m in ("cox", "balanced")
    }
    s18 = row("reports/ranking_contrasts.csv", contrast="primary")
    s19 = row("reports/hybrid_contrasts.csv", contrast="primary")
    s19r = row("reports/hybrid_contrasts.csv", contrast="recovery")
    chk20 = load("reports/foundation_checks.json")["source"]
    k21 = {
        (w, c): row("reports/centered_contrasts.csv", world=w, control=c)
        for w in ("reserved", "pathway")
        for c in ("pca", "hallmark", "full")
    }
    full = k21["reserved", "full"]
    low23 = min(precision_minimum(0.7, 0.1), precision_minimum(0.65, 0.1))
    high23 = max(precision_minimum(0.7, 0.1), precision_minimum(0.65, 0.1))
    summary, readme, status = "reports/SUMMARY.md", "README.md", "docs/status.md"
    paper = "manuscript/manuscript.md"

    yield (
        [summary],
        lambda: (
            f"| {s(unc()['estimate'], 4)} | {s(unc()['interval'][0], 4)} to "
            f"{s(unc()['interval'][1], 4)} |"
        ),
        LOCAL[:1],
    )
    yield (
        [summary],
        lambda: (
            f"| {s(bud()['estimates']['vs_full'], 4)} | "
            f"{s(bud()['intervals']['vs_full'][0], 4)} to {s(bud()['intervals']['vs_full'][1], 4)} |"
        ),
        LOCAL[1:],
    )
    yield (
        [summary],
        f"{s(s8['mean'], 5)} ({s(s8['interval'][0], 5)} to {s(s8['interval'][1], 5)})",
        (),
    )
    yield (
        [status],
        (
            f"Its primary difference against coverage was {s(s8['mean'], 5)} with a 95% Monte Carlo "
            f"interval of {s(s8['interval'][0], 5)} to {s(s8['interval'][1], 5)}"
        ),
        (),
    )
    yield (
        [summary],
        f"gain over pooling was {s(s15p['mean'], 5)} ({s(s15p['low'], 5)} to {s(s15p['high'], 5)})",
        (),
    )
    yield ([summary], f"It lost {u(s15f['mean'], 5)} compared with full review", ())
    yield (
        [status],
        (
            f"gained {u(s15r['mean'], 5)} over random selection and lost {u(s15f['mean'], 5)} "
            "against all 62 reviews"
        ),
        (),
    )
    identical = int(s17["comparisons"] - s17["different_sets"])
    yield ([summary], f"{identical:,} of {int(s17['comparisons']):,} matched comparisons", ())
    yield ([status], f"At 38 reviews, {identical:,} comparisons had identical review sets", ())
    yield (
        [status],
        f"scored {c18['balanced']['truth']:.5f} against {c18['cox']['truth']:.5f} for linear Cox",
        (),
    )
    yield (
        [status],
        (
            f"The paired difference was {s(s18['mean'], 5)} (simultaneous 95% Monte Carlo interval "
            f"{s(s18['low'], 5)} to {s(s18['high'], 5)})"
        ),
        (),
    )
    yield (
        [summary],
        f"trailed linear Cox by {u(s19['mean'], 5)} ({s(s19['low'], 5)} to {s(s19['high'], 5)})",
        (),
    )
    yield (
        [status],
        (
            f"gained {u(s19r['mean'], 5)} over the original network and lost {u(s19['mean'], 5)} "
            f"against linear Cox (simultaneous 95% Monte Carlo interval {s(s19['low'], 5)} to "
            f"{s(s19['high'], 5)})"
        ),
        (),
    )
    yield ([summary, status], f"{chk20['axes_pass']} of 4,764", ())
    yield (
        [status],
        (
            f"They lost {u(full['delta'], 4)} compared with full review (simultaneous 95% interval "
            f"{s(full['low'], 4)} to {s(full['high'], 4)})"
        ),
        (),
    )
    yield (
        [status],
        f"Hallmarks scored {u(k21['pathway', 'hallmark']['delta'], 4)} higher",
        (),
    )
    yield ([readme, paper], f"about {low23}–{high23} observed cancers", ())
    yield ([status], f"about {low23}–{high23} events", ())

    # README results table.
    yield (
        [readme],
        lambda: (
            f"| {s(unc()['estimate'], 4)} ({s(unc()['interval'][0], 4)} to "
            f"{s(unc()['interval'][1], 4)}). Positive on average"
        ),
        LOCAL[:1],
    )
    yield (
        [readme],
        lambda: (
            f"| {s(bud()['estimates']['vs_full'], 4)} ({s(bud()['intervals']['vs_full'][0], 4)} to "
            f"{s(bud()['intervals']['vs_full'][1], 4)}). A loss"
        ),
        LOCAL[1:],
    )
    yield (
        [readme],
        f"| {s(s8['mean'], 5)} ({s(s8['interval'][0], 5)} to {s(s8['interval'][1], 5)}) in simulation",
        (),
    )
    yield (
        [readme],
        (
            f"Gain over a simpler pooled rule {s(s15p['mean'], 5)} "
            f"({s(s15p['low'], 5)} to {s(s15p['high'], 5)})"
        ),
        (),
    )
    yield (
        [readme],
        f"A ranking loss scored {s(s18['mean'], 5)} ({s(s18['low'], 5)} to {s(s18['high'], 5)})",
        (),
    )
    yield (
        [readme],
        f"the best neural hybrid {s(s19['mean'], 5)} ({s(s19['low'], 5)} to {s(s19['high'], 5)})",
        (),
    )

    # Draft manuscript.
    yield (
        [paper],
        lambda: (
            f"a paired difference of {s(unc()['estimate'], 4)} (exploratory 95% interval "
            f"{s(unc()['interval'][0], 4)} to {s(unc()['interval'][1], 4)})"
        ),
        LOCAL[:1],
    )
    yield (
        [paper],
        lambda: (
            f"coverage differed from full review by {s(bud()['estimates']['vs_full'], 4)} "
            f"({s(bud()['intervals']['vs_full'][0], 4)} to {s(bud()['intervals']['vs_full'][1], 4)})"
        ),
        LOCAL[1:],
    )
    yield (
        [readme, paper],
        f"{identical:,} of {int(s17['comparisons']):,} matched simulated comparisons",
        (),
    )
    yield (
        [paper],
        f"{s(s8['mean'], 5)} ({s(s8['interval'][0], 5)} to {s(s8['interval'][1], 5)}); not established",
        (),
    )
    yield (
        [paper],
        f"Gain over pooling {s(s15p['mean'], 5)} ({s(s15p['low'], 5)} to {s(s15p['high'], 5)})",
        (),
    )
    yield (
        [paper],
        f"{s(s18['mean'], 5)} ({s(s18['low'], 5)} to {s(s18['high'], 5)}); Cox retained",
        (),
    )
    yield (
        [paper],
        f"{s(s19['mean'], 5)} ({s(s19['low'], 5)} to {s(s19['high'], 5)}); Cox retained",
        (),
    )
    yield ([readme, paper], f"{chk20['axes_pass']} of 4,764 axes passed", ())
    frozen = load("reports/frozen_model.json")
    beta, weights = frozen["beta_standardized"], frozen["weights"]
    yield (
        [paper],
        f"standardized coefficients were {s(beta[0], 4)} for E2F targets and {s(beta[1], 4)}",
        (),
    )
    yield ([paper], f"raw rank means were {s(weights[0], 4)} and {s(weights[1], 4)}", ())
    width = {
        (r["nominal_events"], float(r["true_c"])): r for r in load("reports/frozen_precision.csv")
    }
    for events in sorted({e for e, _ in width}, key=int):
        cells = [width[events, c] for c in (0.6, 0.65, 0.7)]
        yield (
            [paper],
            f"| {events} | {cells[0]['participants']} | "
            + " | ".join(f"{float(c['half_width']):.3f}" for c in cells)
            + " |",
            (),
        )


def main():
    checked = skipped = 0
    failures = []
    texts = {}
    for docs, fragment, needs in claims():
        if any(not (ROOT / n).exists() for n in needs):
            skipped += len(docs)
            continue
        text = fragment() if callable(fragment) else fragment
        for doc in docs:
            body = texts.setdefault(doc, (ROOT / doc).read_text())
            checked += 1
            if text not in body:
                failures.append(f"{doc}: expected {text!r}")
    for failure in failures:
        print(failure, file=sys.stderr)
    print(
        f"Checked {checked} claims, {len(failures)} mismatches, {skipped} skipped (local ledgers)"
    )
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
