import numpy as np
import pytest

from oncopredict.acquisition import Vault, cover_sequence, kernel
from oncopredict.benchmark import SPEC, run, sizes
from oncopredict.budget import PLAN, POLICIES, REFS
from oncopredict.budget_resampling import adaptive, draw, farthest, replay, sample_ids
from oncopredict.budget_summary import (
    crossing,
    loss_checks,
    study_effects,
    validate_rows,
    within_draw,
)


def synthetic():
    rng = np.random.default_rng(9043)
    x = rng.normal(size=(36, 2))
    t = rng.integers(1, 20, size=len(x)).astype(float)
    d = rng.random(len(x)) < 0.62
    return x, t, d


def test_unweighted_agrees_with_all_separate_benchmark_curves():
    x, t, d = synthetic()
    seeds = SPEC["partitions"][:1]
    starts = SPEC["starts"][:2]
    want = run(x, t, d, np.zeros(len(x)), POLICIES, seeds, starts)["policies"]
    got = replay(x, t, d, np.ones(len(t), int), partitions=seeds, starts=starts)
    for p in POLICIES:
        c = want[p]["curve"]
        np.testing.assert_allclose(got[p], c[4] if p == "order" else c[3:6], rtol=0, atol=1e-12)
        assert got["full"] == pytest.approx(c[-1])
    assert 0 <= got["order_reverted"] <= got["order_eligible"]
    assert len(got["fit_fallbacks"]) == 11


def test_order_cannot_read_hidden_outcomes_even_with_duplicate_weights():
    x, t, d = synthetic()
    perm = np.random.default_rng(5).permutation(len(x))
    w = np.arange(len(x)) % 3 + 1

    def acquire():
        return adaptive(x, kernel(x), perm, w, Vault(t, d), np.random.default_rng(33))

    chosen, falls = acquire()
    assert len(set(chosen)) == sizes(len(x))[4]
    assert falls < sizes(len(x))[4] - sizes(len(x))[2]
    hidden = np.setdiff1d(np.arange(len(x)), chosen)
    t[hidden] += 10000
    d[hidden] = ~d[hidden]
    new, repeat = acquire()
    np.testing.assert_array_equal(chosen, new)
    assert falls == repeat


def test_multiplicity_does_not_unlock_support(monkeypatch):
    x, t, d = synthetic()
    perm = np.arange(len(x))
    w = np.full(len(x), 10, dtype=int)
    d[:] = False
    d[:5] = True
    t[:5] = np.arange(5) + 1

    def never(*args):
        raise AssertionError("Only five distinct reviewed event patients exist")

    monkeypatch.setattr("oncopredict.budget_resampling.committee_value", never)
    ids, fallback = adaptive(x, kernel(x), perm, w, Vault(t, d), np.random.default_rng(48))
    prefix, _, limit = sizes(len(x))[2:5]
    np.testing.assert_array_equal(ids, cover_sequence(kernel(x), perm, prefix, w / w.sum(), limit))
    assert fallback == limit - prefix


def test_farthest_order_uses_seeded_ties():
    perm = np.array([3, 0, 1, 4, 2])
    np.testing.assert_array_equal(farthest(np.ones((5, 5)), perm, 1, 4), perm[:4])
    x = np.array([[0], [1], [2], [3], [4]])
    np.testing.assert_array_equal(farthest(kernel(x), np.arange(5), 1, 3), [0, 4, 2])


def test_bootstrap_rejects_bad_weights_and_unscorable_sample():
    x, t, d = synthetic()
    assert replay(x, t, np.zeros_like(d), np.ones_like(t, dtype=int)) is None
    for w in (np.zeros_like(t, dtype=int), np.ones(len(t))):
        with pytest.raises(ValueError, match="frequencies"):
            replay(x, t, d, w)


def test_crossing_requires_all_higher_budgets_and_useful_full_score():
    assert crossing([0.70, 0.65, 0.69], 0.70) == "80"
    assert crossing([0.72, 0.69, 0.71], 0.70) == "40"
    assert crossing([0.69, 0.69, 0.73], 0.70) == "100"
    assert crossing([0.55] * 3, 0.55) == "weak"
    with pytest.raises(ValueError, match="curve"):
        crossing([0.6, np.nan, 0.6], 0.6)


def test_loss_checks_are_one_sided_and_paired():
    assert loss_checks([-0.02] * 10) == {"0.010": False, "0.020": False, "0.030": True}
    assert all(loss_checks([0.04] * 3).values())
    s = {"full": 0.72, "random": [0.60, 0.63, 0.65], "coverage": [0.62, 0.7, 0.71], "order": 0.71}
    assert within_draw(s, "order") == pytest.approx(
        {"vs_full": -0.01, "vs_random": 0.08, "vs_coverage": 0.01}
    )


def test_small_matched_drawing_and_incomplete_replicates(monkeypatch):
    x, t, d = synthetic()
    monkeypatch.setitem(SPEC, "partitions", [3001])
    monkeypatch.setitem(SPEC, "starts", [4001])
    monkeypatch.setitem(PLAN, "bootstraps", 3)
    monkeypatch.setitem(PLAN, "adaptive_bootstraps", 2)
    features = {ref: x for ref in REFS}
    rows = [draw((i, features, t, d)) for i in range(3)]
    assert validate_rows(rows, d) == rows
    for row in rows:
        assert row["original"] == row["common"]
        ids, w = sample_ids(len(t), row["draw"])
        assert len(ids) == row["distinct"] and w.sum() == len(t)
    info = {
        "curves": {
            k: {p: [0.5, 0.5, 0.55, 0.61, 0.64, 0.65, 0.65] for p in POLICIES} for k in REFS
        },
        "trajectories": 3,
    }
    effects, shifts = study_effects(info, rows)
    assert effects["original"]["policies"]["order"]["draws"] == 2
    assert all(v["interval"] == [0, 0] for v in shifts.values())
    assert sum(effects["common"]["policies"]["coverage"]["crossing_counts"].values()) == 3
    with pytest.raises(ValueError, match="Incomplete"):
        validate_rows(rows[:-1], d)
    with pytest.raises(ValueError, match="identities"):
        validate_rows(list(reversed(rows)), d)
    rows[1]["original"]["coverage"][1] = 1.5
    with pytest.raises(ValueError, match="curve"):
        validate_rows(rows, d)
