"""Paired patient bootstrap for strict concordance of frozen test scores."""

from numbers import Integral

import numpy as np

# Limit each dense resampling work array to about 8 MiB at the intended cohort sizes.
_MAX_CELLS = 1 << 20


def _credits(time, event, scores):
    """Sum doubled pair credits across starts before applying patient weights."""
    earlier, later = np.nonzero(event[:, None] & (time[:, None] < time[None, :]))
    if not len(earlier):
        raise ValueError("No comparable test pairs")
    credit = np.zeros((len(scores), len(earlier)), dtype=np.float64)
    for start in range(scores.shape[1]):
        risk = scores[:, start]
        a, b = risk[:, earlier], risk[:, later]
        credit += a > b
        credit += a >= b
    return earlier, later, credit


def evaluate(time, event, scores, draws, seed):
    """Return mean strict C per strategy and paired test-patient bootstrap draws.

    Scores have shape (strategies, starts, test patients). Higher scores indicate
    earlier events. Every start contributes equally, with half credit for tied
    scores. Observed times must differ and the earlier observation must be an
    event. The denominator is shared across starts, so averaging pair credits
    gives the mean concordance without averaging predictions.

    This procedure conditions on the supplied scores. It never resamples training
    patients or refits a policy. One NumPy default_rng(seed) stream generates
    draws by n_test indices, row-major, using integers(n_test, dtype=int64).
    Unsupported draws are counted and omitted without retry. At least one
    comparable pair and at least one supported draw are required.
    """
    time, event, scores = map(np.asarray, (time, event, scores))
    if time.ndim != 1 or time.size < 2 or event.shape != time.shape:
        raise ValueError("Expected aligned time and event vectors with at least two patients")
    n = time.size
    if scores.ndim != 3 or scores.shape[2] != n or not scores.size:
        raise ValueError("Expected nonempty scores shaped (strategies, starts, test patients)")
    if time.dtype.kind not in "iuf" or not np.isfinite(time).all() or np.any(time < 0):
        raise ValueError("Test times must be finite and nonnegative")
    if event.dtype.kind not in "biuf" or not np.isin(event, (0, 1)).all():
        raise ValueError("Test event indicators must be binary")
    if scores.dtype.kind not in "iuf" or not np.isfinite(scores).all():
        raise ValueError("Test scores must be finite real numbers")
    if not isinstance(draws, Integral) or isinstance(draws, bool) or draws < 1:
        raise ValueError("Expected a positive integer number of draws")

    i, j, credit = _credits(time, event.astype(bool), scores)
    scale = 2 * scores.shape[1]
    point = credit.sum(axis=1) / (scale * len(i))
    rng = np.random.default_rng(seed)
    draws = int(draws)
    results = np.empty((draws, scores.shape[0]), dtype=np.float64)
    chunk = max(1, _MAX_CELLS // max(len(i), n))
    valid = 0
    for begin in range(0, draws, chunk):
        rows = min(chunk, draws - begin)
        ids = rng.integers(n, size=(rows, n), dtype=np.int64)
        ids += n * np.arange(rows)[:, None]
        counts = np.bincount(ids.ravel(), minlength=rows * n).reshape(rows, n)
        # A strict pair occurs m_i * m_j times in the expanded draw. There
        # are no self-pairs, even for repeatedly sampled patients.
        multiplicity = counts.astype(np.float64).T
        weights = multiplicity[i]
        weights *= multiplicity[j]
        denominator = scale * weights.sum(axis=0)
        keep = denominator > 0
        total = int(keep.sum())
        if total:
            numerator = credit @ weights
            results[valid : valid + total] = (numerator[:, keep] / denominator[keep]).T
            valid += total
    if not valid:
        raise ValueError("No comparable pairs in any bootstrap draw")
    return {
        "c": point.tolist(),
        "pairs": len(i),
        "draws": results[:valid],
        "invalid": draws - valid,
    }
