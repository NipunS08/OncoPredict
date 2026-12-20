"""Independent small-sample checks for the frozen test-patient evaluator."""

from itertools import combinations

import numpy as np
import pytest

from oncopredict import paired_validation as pv


def direct(time, event, scores):
    pairs = []
    for a, b in combinations(range(len(time)), 2):
        i, j = sorted((a, b), key=lambda k: time[k])
        if event[i] and time[i] < time[j]:
            pairs.append((i, j))
    if not pairs:
        return None
    estimates = []
    for strategy in scores:
        values = []
        for start in strategy:
            credit = sum(
                1.0 if start[i] > start[j] else 0.5 if start[i] == start[j] else 0.0
                for i, j in pairs
            )
            values.append(credit / len(pairs))
        estimates.append(np.mean(values))
    return len(pairs), estimates


def test_comparability_ties_and_score_direction():
    # The censored time 1 compares with nothing. Ties at time 2 do not count.
    time = [1, 2, 2, 4, 5]
    event = [0, 1, 0, 1, 0]
    score = np.array([0, 3, 0, 3, 1])
    scores = np.stack((score, -score, np.ones_like(score)))[:, None, :]
    r = pv.evaluate(time, event, scores, 128, 7)
    assert r["pairs"] == 3
    np.testing.assert_allclose(r["c"], [2.5 / 3, 0.5 / 3, 0.5])
    np.testing.assert_allclose(r["draws"][:, 0] + r["draws"][:, 1], 1)
    assert np.all(r["draws"][:, 2] == 0.5)


def test_mean_across_starts_not_scores_and_invalid_draws():
    # Averaging the two scores first would incorrectly return a perfect C.
    scores = np.array([[[20, 0], [0, 1]]])
    r = pv.evaluate([1, 2], [True, False], scores, 100, 137)
    assert r["pairs"] == 1 and r["c"] == [0.5]
    assert 0 < r["invalid"] < 100
    assert r["draws"].shape == (100 - r["invalid"], 1)
    assert np.all(r["draws"] == 0.5)


def test_duplicate_expansion_reproducibility_and_chunk_invariance(monkeypatch):
    time = np.array([5, 2, 3, 2, 0, 9, 7])
    event = np.array([1, 0, 1, 1, 0, 0, 0])
    scores = np.random.default_rng(34).integers(-1, 3, size=(5, 3, len(time)))
    count, seed = 87, 1291
    result = pv.evaluate(time, event, scores, count, seed)
    n_pairs, c = direct(time, event, scores)
    assert n_pairs == result["pairs"]
    np.testing.assert_allclose(c, result["c"])
    expected = []
    n = len(time)
    indices = np.random.default_rng(seed).integers(n, size=(count, n), dtype=np.int64)
    for ids in indices:
        expanded = direct(time[ids], event[ids], scores[:, :, ids])
        if expanded is not None:
            expected.append(expanded[1])
    assert count - len(expected) == result["invalid"]
    np.testing.assert_allclose(result["draws"], expected, rtol=0, atol=1e-14)
    monkeypatch.setattr(pv, "_MAX_CELLS", 21)
    repeat = pv.evaluate(time, event, scores, count, seed)
    np.testing.assert_array_equal(repeat["draws"], result["draws"])
    swapped = pv.evaluate(time, event, scores[::-1, ::-1], count, seed)
    np.testing.assert_array_equal(swapped["draws"], result["draws"][:, ::-1])


@pytest.mark.parametrize(
    "time,event,scores",
    [
        ([1], [1], [[[1]]]),
        ([1, 2], [1], [[[1, 2]]]),
        ([1, 1], [1, 1], [[[1, 2]]]),
        ([1, 2], [0, 1], [[[1, 2]]]),
        ([1, 2], [0, 0], [[[1, 2]]]),
        ([1, np.nan], [1, 0], [[[1, 2]]]),
        ([1, -1], [1, 1], [[[1, 2]]]),
        ([1, 2], [1, 2], [[[1, 2]]]),
        ([1, 2], [1, np.nan], [[[1, 2]]]),
        ([1, 2], [1, 0], [[[1, np.inf]]]),
        ([1, 2], [1, 0], [[1, 2]]),
        ([1, 2], [1, 0], [[[1]]]),
        ([1, 2], [1, 0], np.empty((0, 1, 2))),
        ([1, 2], [1, 0], np.empty((1, 0, 2))),
    ],
)
def test_unusable_data(time, event, scores):
    with pytest.raises(ValueError):
        pv.evaluate(time, event, scores, 10, 42)


@pytest.mark.parametrize("draws", [False, True, 0, -2, 3.5])
def test_invalid_counts(draws):
    with pytest.raises(ValueError, match="positive integer"):
        pv.evaluate([0, 1], [1, 1], [[[2, 1]]], draws, 3)


def test_all_draws_unsupported():
    # The first draw at seed 0 selects the same person twice.
    with pytest.raises(ValueError, match="bootstrap draw"):
        pv.evaluate([1, 2], [1, 0], [[[2, 1]]], 1, 0)
