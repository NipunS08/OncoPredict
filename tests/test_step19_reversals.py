"""Prove the exploratory decomposition by enumerating all pairs of tiny permutations."""

from itertools import combinations, permutations

import numpy as np
import pytest

from oncopredict.step19_reversals import recount


def test_recount_matches_all_four_profile_permutations():
    t = np.arange(1.0, 5.0)
    base = np.array([2.0, 3.0, 0.0, 1.0])
    i, j = np.array(list(combinations(range(len(t)), 2))).T
    before = base[i] > base[j]
    for p in permutations(range(4)):
        hybrid = np.array(p)
        after = hybrid[i] > hybrid[j]
        result = recount(t, base, hybrid, before.mean(), after.mean())
        assert result == (6, (after & ~before).sum(), (before & ~after).sum())


def test_ties_and_corrupt_metrics():
    t = np.arange(1.0, 5.0)
    assert recount(t, t * 0, t * 0, 0.5, 0.5) == (6, 0, 0)
    with pytest.raises(ValueError, match="disagree"):
        recount(t, t, -t, 1, 1)
    with pytest.raises(ValueError, match="strict"):
        recount(t, t, np.array([0, 0, 0, 1]), 0, 0)
