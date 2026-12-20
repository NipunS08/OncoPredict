"""Independent checks of proportional allocation and grouped reassignment."""

import numpy as np
import pytest

from oncopredict.strata import blocks, grade_order, within


def test_grade_deficit_uses_untouched_prefix_and_remaining_permutation():
    grades = np.array([0, 0, 0, 0, 1, 1, 1, 1])
    perm = np.array([2, 1, 0, 3, 7, 5, 6, 4])
    selected = grade_order(grades, perm, 2)
    assert selected.tolist() == [2, 1, 7, 5, 0, 6, 3, 4]
    assert perm.tolist() == [2, 1, 0, 3, 7, 5, 6, 4]
    assert np.array_equal(grade_order(np.ones(len(perm)), perm, 2), perm)


def test_unequal_grade_sizes_and_exact_charges():
    grades = np.repeat([0, 1], [28, 13])
    perm = np.random.default_rng(24).permutation(len(grades))
    selected = grade_order(grades, perm, 9)
    assert np.array_equal(selected[:9], perm[:9])
    assert np.array_equal(np.sort(selected), np.arange(41))
    remaining = list(perm[9:])
    for i in range(9, len(grades)):

        def deficit(j, i=i):
            g = grades[j]
            return (i + 1) * (grades == g).sum() - len(grades) * (grades[selected[:i]] == g).sum()

        assert selected[i] == max(remaining, key=deficit)
        remaining.remove(selected[i])
    with pytest.raises(ValueError):
        grade_order(grades, np.zeros(len(grades), int), 9)


def test_joint_reassignment_keeps_paired_records_within_groups():
    grade = np.repeat([0, 1], 9)
    arm = np.tile(["A", "B", "C"], 6)
    groups = blocks(grade, arm)
    assert len(groups) == 6
    t = np.arange(18) + 1
    d = t % 2 == 1
    order = within(groups, 7)
    assert np.array_equal(order, within(groups, 7))
    assert not np.array_equal(order, within(groups, 8))
    assert np.array_equal(grade[order], grade)
    assert np.array_equal(arm[order], arm)
    for g in groups:
        assert sorted(zip(t[g], d[g])) == sorted(zip(t[order[g]], d[order[g]]))
