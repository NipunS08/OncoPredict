"""Synthetic checks for the order-committee support sensitivity."""

import numpy as np
import pytest

from oncopredict.acquisition import Vault, committee_value, kernel
from oncopredict.benchmark import SPEC, replay, sizes
from oncopredict.budget_committee import TARGET, Counts, accept_draw, trajectory, utility


def test_event_multiplicity_changes_only_inner_support():
    events = np.array([True, True, True, False, False])
    draws = [
        np.array([0, 0, 3, 3, 4]),
        np.array([0, 1, 1, 3, 4]),
        np.array([0, 0, 1, 2, 4]),
    ]
    original, strict = Counts(), Counts()
    assert [accept_draw(ix, events, False, original) for ix in draws] == [False, True, True]
    assert [accept_draw(ix, events, True, strict) for ix in draws] == [False, False, True]
    for c in (original, strict):
        assert c.under_three_rows == c.under_three_people_only == 1
        assert c.attempts == 3
    assert (original.rejected_for_threshold, strict.rejected_for_threshold) == (1, 2)


def test_rejected_members_are_never_redrawn():
    class RepeatTwo:
        def integers(self, high, size):
            return np.arange(size) % 2

    rng = np.random.default_rng(41)
    x = rng.normal(size=(8, 2))
    t = np.arange(1.0, 9.0)
    d = np.ones(8, bool)
    stats = Counts()
    assert utility(x, t, d, x[:2], RepeatTwo(), True, stats) is None
    assert stats.committees == 1
    assert stats.rejected_for_threshold == stats.attempts == SPEC["committee"]
    assert stats.under_three_people_only == stats.attempts


@pytest.mark.parametrize("gate", ["under_six", "tied_times"])
def test_both_rules_keep_outer_gate(gate):
    x = np.ones((10, 2))
    d = np.arange(10) < (5 if gate == "under_six" else 10)
    t = np.arange(1.0, 11.0) if gate == "under_six" else np.ones(10)
    for strict in [True, False]:
        stats = Counts()
        assert utility(x, t, d, x[:2], np.random.default_rng(42), strict, stats) is None
        assert stats.committees == stats.attempts == 0


def test_original_utility_matches_frozen_implementation():
    rng = np.random.default_rng(345)
    x = rng.normal(size=(21, 2))
    t = rng.integers(1, 13, size=21).astype(float)
    d = np.arange(21) % 3 != 0
    candidate = rng.normal(size=(6, 2))
    value = utility(x, t, d, candidate, np.random.default_rng(123), False, Counts())
    reference = committee_value(x, t, d, candidate, np.random.default_rng(123), "order")
    assert reference is not None
    np.testing.assert_allclose(value, reference, atol=1e-14, rtol=0)


@pytest.mark.parametrize("n", [41, 42])
def test_checkpoint_batches_and_original_replay(n):
    rng = np.random.default_rng(110)
    x, xt = rng.normal(size=(n, 2)), rng.normal(size=(10, 2))
    perm = rng.permutation(n)
    d = np.arange(n) % 2 == 0
    t = rng.uniform(1.0, 12.0, size=n)
    k = kernel(x)
    ref, log, paid = replay(
        "order", x, xt, k, np.zeros(n), Vault(t, d), perm, np.random.default_rng(55)
    )
    m = sizes(n)[TARGET]
    c = Counts()
    order, pred, reason, fallback = trajectory(
        x, xt, k, Vault(t, d), perm, np.random.default_rng(55), False, c
    )
    assert len(set(order)) == m
    assert list(order) == paid[:m]
    np.testing.assert_allclose(pred, ref[TARGET], atol=1e-12, rtol=0)
    assert reason == log[TARGET]["fit_failure"]
    assert (
        c.fallback_reviews
        == sum(fallback)
        == sum(it["policy_fallback"] for it in log[: TARGET + 1])
    )
    assert c.committees > 0
    assert c.attempts == c.usable + c.rejected_other + c.rejected_for_threshold


def test_unreviewed_outcomes_do_not_affect_strict_selection():
    rng = np.random.default_rng(212)
    x, xt = rng.normal(size=(42, 2)), rng.normal(size=(6, 2))
    t, d = rng.uniform(1.0, 9.0, size=42), rng.random(42) < 0.5
    perm = rng.permutation(42)

    def run():
        return trajectory(
            x, xt, kernel(x), Vault(t, d), perm, np.random.default_rng(159), True, Counts()
        )

    paid, pred, reason, fallback = run()
    hidden = np.setdiff1d(np.arange(len(d)), paid)
    t[hidden] += 1000
    d[hidden] = ~d[hidden]
    new_order, new_pred, new_reason, new_fallback = run()
    assert np.array_equal(new_order, paid)
    assert np.array_equal(new_pred, pred)
    assert new_reason == reason and new_fallback == fallback
