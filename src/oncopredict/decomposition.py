"""Descriptive decomposition of frozen synthetic rankings from Step 15."""

import argparse
import csv
import hashlib
import io
from itertools import product
from pathlib import Path

import numpy as np
from scipy.stats import t as student

REPORTS = Path(__file__).resolve().parents[2] / "reports"
LEDGER = REPORTS / "blend_results.csv"
OUTPUT = REPORTS / "decomposition_decomposition.csv"
SHA256 = "ac3817feb77784f09ffab137cd37933ae44df35a82c0f3e95ca3e22de3929ccf"
N = 800
CELLS = tuple(product(("base", "independent", "selective"), (0, 1), (0, 1)))
BUDGETS = (25, 38, 50)
POLICIES = ("random", "static", "pooled", "individual", "blend")
ORDER = ((4, "prefix"), (7, "prefix"), (13, "prefix"), *product(BUDGETS, POLICIES), (62, "full"))
HEADER = [
    "rep",
    "seed",
    "condition",
    "noise",
    "rare",
    "budget",
    "policy",
    "truth",
    "observed",
    "events",
    "failed",
    "rare_pool",
    "rare_paid",
    "rare_test",
    "rare_within",
    "common_within",
    "cross",
    "overlap_pooled",
    "mean_alpha",
    "fallback",
]


def read_pairs(stream, *, n=N):
    """Check every row in order. Keep signed C differences and one-sided set counts."""
    reader = csv.reader(stream, strict=True)
    if next(reader, None) != HEADER:
        raise ValueError("Unexpected Step 15 columns")
    change = np.empty((n, len(CELLS), len(BUDGETS)))
    replaced = np.empty_like(change, dtype=int)
    for i in range(n):
        for j, (setting, noise, rare) in enumerate(CELLS):
            prefix = [str(i + 1), str(1011701 + i), setting, str(noise), str(rare)]
            prior = {p: 0 for p in POLICIES}
            for budget, policy in ORDER:
                row = next(reader, [])
                if len(row) != len(HEADER) or row[:7] != prefix + [str(budget), policy]:
                    raise ValueError(
                        f"Missing, malformed or reordered row at line {reader.line_num}"
                    )
                score = float(row[7])
                if not 0 <= score <= 1:
                    raise ValueError("Invalid complete-time concordance")
                if budget not in BUDGETS:
                    if row[17] != "":
                        raise ValueError("Unexpected overlap at a shared checkpoint")
                    continue
                # After the shared 13, both methods choose k of 49 remaining records.
                k = budget - 13
                overlap = int(row[17])
                if not max(0, 2 * k - 49, prior[policy]) <= overlap <= k:
                    raise ValueError("Impossible overlap with pooling")
                prior[policy] = overlap
                if policy == "pooled":
                    if overlap != k:
                        raise ValueError("Invalid pooled self-overlap")
                    pooled = score
                if policy == "blend":
                    col = BUDGETS.index(budget)
                    change[i, j, col] = score - pooled
                    replaced[i, j, col] = k - overlap
    if next(reader, None) is not None:
        raise ValueError("Extra Step 15 records")
    return change, replaced


def pointwise(values):
    """Average matched conditions within each independent draw before computing the SE."""
    totals = values.mean(axis=1)
    mean = float(totals.mean())
    width = float(student.ppf(0.975, len(totals) - 1) * totals.std(ddof=1) / len(totals) ** 0.5)
    return mean, mean - width, mean + width


def describe(delta, replaced):
    """Rows are draws, columns are paired conditions. Different sets can still tie."""
    if (
        delta.ndim != 2
        or delta.shape != replaced.shape
        or len(delta) < 2
        or delta.shape[1] == 0
        or not np.all(np.abs(delta) <= 1)
        or not np.issubdtype(replaced.dtype, np.integer)
        or np.any(replaced < 0)
    ):
        raise ValueError("Expected paired changes and nonnegative integer replacement counts")
    changed = replaced > 0
    if np.any(delta[~changed] != 0):
        raise ValueError("Identical sets yield different scores")
    mean, low, high = pointwise(delta)
    # Take magnitudes first. The absolute value of a draw mean would mask cancellation.
    magnitude = np.abs(delta)
    mean_abs, abs_low, abs_high = pointwise(magnitude)
    gain = float(np.maximum(delta, 0).mean())
    loss = float(np.maximum(-delta, 0).mean())
    share = float(changed.mean())
    signed = float(delta[changed].mean()) if share else None
    absolute = float(magnitude[changed].mean()) if share else None
    identities = (gain - loss, gain + loss, share * (signed or 0), share * (absolute or 0))
    if not np.allclose(identities, (mean, mean_abs, mean, mean_abs), atol=1e-14, rtol=0):
        raise ValueError("Decomposition failed")
    return {
        "draws": len(delta),
        "comparisons": delta.size,
        "different_sets": int(changed.sum()),
        "disagreement_share": share,
        "mean_replaced": float(replaced.mean()),
        "mean": mean,
        "low": low,
        "high": high,
        "positive_part": gain,
        "negative_part": loss,
        "mean_abs": mean_abs,
        "abs_low": abs_low,
        "abs_high": abs_high,
        "wins": int((delta > 0).sum()),
        "ties": int((delta == 0).sum()),
        "losses": int((delta < 0).sum()),
        "conditional_mean": signed,
        "conditional_abs": absolute,
        "large_gain_rate": float((delta > 0.020).mean()),
        "large_loss_rate": float((delta < -0.020).mean()),
    }


def summaries(change, replaced):
    rows = []
    for j, (condition, noise, rare) in enumerate((("all", "", ""), *CELLS)):
        ix = slice(None) if j == 0 else slice(j - 1, j)
        for col, budget in enumerate(BUDGETS):
            rows.append(
                {
                    "condition": condition,
                    "noise": noise,
                    "rare": rare,
                    "budget": budget,
                    **describe(change[:, ix, col], replaced[:, ix, col]),
                }
            )
    return rows


def run(verify=False):
    with LEDGER.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != SHA256:
            raise ValueError("Frozen Step 15 ledger changed")
        f.seek(0)
        rows = summaries(*read_pairs(io.TextIOWrapper(f, encoding="ascii", newline="")))
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    result = buf.getvalue().encode("ascii")
    if verify:
        if result != OUTPUT.read_bytes():
            raise ValueError("Step 17 differences no longer reproduce")
    else:
        OUTPUT.write_bytes(result)
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    run(parser.parse_args().verify)
