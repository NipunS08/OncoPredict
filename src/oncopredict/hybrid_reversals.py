"""Exploratory follow-up. Count changed test-pair decisions at a fixed 38 reviews."""

from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.stats import kendalltau

from .active import features
from .blend import pool_for
from .hybrid import load_weights
from .hybrid_net import predict
from .hybrid_stats import CELLS, EVAL, MODELS, B, N, seed_for
from .pretraining import require


def inversions(a, b, total):
    """For untied orderings, Kendall tau equals one minus twice the disagreement share."""
    count = (1 - float(kendalltau(a, b).statistic)) * total / 2
    require(np.isfinite(count) and abs(count - round(count)) < 1e-5, "Nonintegral discordance")
    return round(count)


def recount(truth, base, hybrid, c_base, c_hybrid):
    n = len(truth)
    total = n * (n - 1) // 2
    require(len(base) == len(hybrid) == n >= 2 and len(np.unique(truth)) == n, "Invalid tests")
    if np.ptp(base) == np.ptp(hybrid) == 0:
        require(c_base == c_hybrid == 0.5, "Invalid fallback concordance")
        return total, 0, 0
    require(len(np.unique(base)) == len(np.unique(hybrid)) == n, "Need strict risk orderings")
    changes = inversions(base, hybrid, total)
    errors_before = inversions(truth, -base, total)
    errors_after = inversions(truth, -hybrid, total)
    require(
        max(abs((1 - c_base) * total - errors_before), abs((1 - c_hybrid) * total - errors_after))
        < 1e-5,
        "Kendall counts disagree with complete-time scores",
    )
    net = errors_before - errors_after
    require(abs(net) <= changes and (changes + net) % 2 == 0, "Invalid reversal decomposition")
    return total, (changes + net) // 2, (changes - net) // 2


def draw(args):
    rep, complete = args
    seed = seed_for(EVAL, rep)
    params = load_weights(EVAL, rep)
    rows = []
    for j, cell in enumerate(CELLS):
        test = pool_for("target_test", seed, *cell)
        x = features(params, test.x, "pca")
        base = x @ params["beta"][j, B, 0]
        hybrid = predict(params["residual"][j, B], x, base)
        total, fixed, broken = recount(test.truth, base, hybrid, *complete[j])
        rows.append(
            {
                "rep": rep,
                "seed": seed,
                "condition": cell[0],
                "noise": cell[1],
                "rare": cell[2],
                "events": int(params["counts"][j, B, 0]),
                "pairs": total,
                "corrected": fixed,
                "new_errors": broken,
                "unchanged": total - fixed - broken,
            }
        )
    return rows


def reversals(scores, workers):
    complete = scores[:, :, B][:, :, [MODELS.index("cox"), MODELS.index("residual")]]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows = [r for group in pool.map(draw, enumerate(complete, 1)) for r in group]
    require(len(rows) == N * len(CELLS), "Missing reversal results")
    total = sum(r["pairs"] for r in rows)
    fixed = sum(r["corrected"] for r in rows)
    broken = sum(r["new_errors"] for r in rows)
    require(
        abs((fixed - broken) / total - (complete[..., 1] - complete[..., 0]).mean()) < 1e-12,
        "Reversal totals disagree",
    )
    return rows, {
        "pairs": total,
        "corrected": fixed,
        "new_errors": broken,
        "unchanged": total - fixed - broken,
    }
