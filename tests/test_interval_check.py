import numpy as np

from oncopredict.interval_check import N, cohort, draw, replicate, summary


def test_null_cohorts_use_reproducible_continuous_independent_streams():
    x, t, d = cohort(7)
    assert x.shape == (N, 2)
    assert d.dtype == bool
    assert (t > 0).all() and len(np.unique(t)) == N
    for a, b in zip((x, t, d), cohort(7)):
        np.testing.assert_array_equal(a, b)
    assert not np.array_equal(cohort(8)[0], x)
    idx, w = draw(7, 3)
    assert (w >= 1).all() and len(set(idx)) == len(idx) < N
    assert w.sum() == N
    np.testing.assert_array_equal(draw(7, 3)[0], idx)
    assert not np.array_equal(draw(7, 4)[0], idx)


def test_zero_inclusion_and_monte_carlo_interval():
    rows = [
        {
            "bounds": b,
            "covered": b[0] <= 0 <= b[1],
            "point": 0.05,
            "distinct_n": 39,
            "sd": 0.04,
            "events": 21,
            "attempts": 100,
            "valid": 99,
        }
        for b in ([0, 0.2], [-0.1, 0], [-0.1, 0.2], [-0.2, -0.1], [0.1, 0.2])
    ]
    result = summary([*rows, {"bounds": None, "attempts": 0, "valid": 0}])
    assert result["complete"] == 5 and result["covered"] == 3
    assert result["below"] == result["above"] == 1
    assert result["unsupported"] == 5
    np.testing.assert_allclose(result["mc_interval"], [0.1466328, 0.9472550], atol=1e-6)


def test_small_paired_null_bootstrap_is_repeatable():
    result = replicate(3, draws=4)
    assert result == replicate(3, draws=4)
    assert result["valid"] == 4
    assert result["covered"] == (result["bounds"][0] <= 0 <= result["bounds"][1])
    assert 1 < result["distinct_n"] < N
