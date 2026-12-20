"""Summaries of the frozen choice, event support and paired test scores."""

from pathlib import Path

import numpy as np

from . import hybrid_reversals, hybrid_verify
from .active import csv_bytes
from .hybrid import LOCK, OUT, selection_record
from .hybrid_stats import (
    BUDGETS,
    CELLS,
    DEV,
    EVAL,
    MODELS,
    B,
    N,
    comparisons,
    decisions,
    read_arrays,
)
from .pretraining import require, sha

EVENT_BANDS = (("0-2", 0, 2), ("3-5", 3, 5), ("6-9", 6, 9), ("10-14", 10, 14), ("15+", 15, 38))


def curves(scores, counts):
    """Calculate errors from independent draw means even for the all-condition rows."""
    rows = []
    for j in (None, *range(len(CELLS))):
        condition, noise, rare = ("all", "", "") if j is None else CELLS[j]
        ix = slice(None) if j is None else slice(j, j + 1)
        for k, b in enumerate(BUDGETS):
            support = counts[:, ix, k]
            draw = scores[:, ix, k].mean(axis=1)
            means = draw.mean(axis=0)
            se = draw.std(axis=0, ddof=1) / N**0.5
            for m, name in enumerate(MODELS):
                diff = draw[:, m] - draw[:, 0]
                rows.append(
                    {
                        "condition": condition,
                        "noise": noise,
                        "rare": rare,
                        "budget": b,
                        "model": name,
                        "truth": float(means[m]),
                        "mcse": float(se[m]),
                        "observed": float(means[m + len(MODELS)]),
                        "observed_mcse": float(se[m + len(MODELS)]),
                        "minus_cox": float(diff.mean()),
                        "difference_mcse": float(diff.std(ddof=1) / N**0.5),
                        "events": float(support[..., 0].mean()),
                        "anchors": float(support[..., 2].mean()),
                        "constant": int(support[..., 3].sum()),
                        "subsets": int(support[..., 0].size),
                    }
                )
    return rows


def event_table(scores, counts):
    """Condition on recorded events for description only, without treating cells as independent."""
    events = counts[:, :, B, 0]
    rows = []
    total = 0
    for label, lo, hi in EVENT_BANDS:
        mask = (events >= lo) & (events <= hi)
        n = int(mask.sum())
        total += n
        block = scores[:, :, B][mask]
        for m, name in enumerate(MODELS):
            rows.append(
                {
                    "events": label,
                    "model": name,
                    "subsets": n,
                    "draws": int(mask.any(axis=1).sum()),
                    "eligible": int(counts[:, :, B, 4][mask].sum()),
                    "truth": float(block[:, m].mean()) if n else "",
                    "minus_cox": float((block[:, m] - block[:, 0]).mean()) if n else "",
                    "observed": float(block[:, m + len(MODELS)].mean()) if n else "",
                }
            )
    require(total == events.size, "Event ranges missed a record")
    return rows


def stopping(counts):
    rows = []
    for k, b in enumerate(BUDGETS):
        failed, ok, epochs = np.moveaxis(counts[:, :, k, 3:], -1, 0)
        usable = ok.astype(bool)
        hist = {f"step_{s}": int((usable & (epochs == s)).sum()) for s in range(8, 49, 8)}
        require(sum(hist.values()) == int(ok.sum()), "Epoch histogram mismatch")
        rows.append(
            {
                "budget": b,
                "subsets": int(failed.size),
                "constant": int(failed.sum()),
                "fallback": int(((failed == 0) & ~usable).sum()),
                "eligible": int(usable.sum()),
                "shorter": int((usable & (epochs < 48)).sum()),
                "mean_steps_if_eligible": float(epochs[usable].mean()) if usable.any() else "",
                **hist,
            }
        )
    return rows


def analyze(verify=False, workers=5):
    retries = hybrid_verify.verify_archives(verify, workers)
    choice = selection_record()
    stage = OUT / EVAL
    scores, counts = read_arrays(stage / "results.csv", EVAL)
    preferred = choice["selected"]
    primary = comparisons(scores, preferred)
    require(
        csv_bytes(primary) == (stage / "contrasts.csv").read_bytes(), "Different paired comparisons"
    )
    diff = scores[:, :, B, MODELS.index(preferred)] - scores[:, :, B, 0]
    flips, totals = hybrid_reversals.reversals(scores, workers)
    return {
        "reversals": flips,
        "totals": totals,
        "choice": choice,
        "retries": retries,
        "contrasts": primary,
        "decisions": decisions(primary),
        "curves": curves(scores, counts),
        "events": event_table(scores, counts),
        "stopping": stopping(counts),
        "wins": int((diff > 0).sum()),
        "ties": int((diff == 0).sum()),
        "losses": int((diff < 0).sum()),
        "hashes": {
            "analysis": sha(Path(__file__)),
            "reversals": sha(Path(hybrid_reversals.__file__)),
            "verification": sha(Path(hybrid_verify.__file__)),
            "selection": sha(LOCK),
            "development": sha(OUT / DEV / "manifest.json"),
            "evaluation": sha(stage / "manifest.json"),
        },
    }
