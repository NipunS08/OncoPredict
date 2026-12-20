"""Check online blending against batch least squares on synthetic purchases only."""

import numpy as np
import pytest

from oncopredict import ablation_policy, active_policy
from oncopredict.acquisition import Vault, kernel
from oncopredict.forecast_policy import blend_weight, select

POLICIES = ("pooled", "individual", "blend")


@pytest.fixture
def pool():
    rng = np.random.default_rng(140814)
    x = rng.normal(size=(62, 8))
    event, censor = rng.exponential(size=(2, 62)) * np.exp([-x[:, 0], x[:, 0]])
    return x, np.minimum(event, censor), event < censor, rng.permutation(62)


@pytest.mark.parametrize(
    "numerator,energy,expected", [(0, 0, 0), (-1, 2, 0), (2, 4, 0.4), (5, 3, 1)]
)
def test_blend_bounds_and_unit_penalty(numerator, energy, expected):
    assert blend_weight(numerator, energy) == pytest.approx(expected)


@pytest.mark.parametrize(
    "numerator,energy",
    [(np.nan, 1), (np.inf, 1), (-np.inf, 1), (1, np.nan), (1, np.inf), (0, -0.01)],
)
def test_bad_evidence_rejected(numerator, energy):
    with pytest.raises(ValueError):
        blend_weight(numerator, energy)


def test_every_purchase_matches_batch_refit_and_direct_variance_reduction(pool):
    x, t, d, perm = pool
    vault = Vault(t, d)
    ids, log = select(x, vault, perm, 62, "blend")
    np.testing.assert_array_equal(ids, vault.paid)
    np.testing.assert_array_equal(ids[:13], perm[:13])
    assert len(log) == 49

    design = np.column_stack((np.ones(len(x)), x))
    k = kernel(x)
    paid, remaining = perm[:13].tolist(), perm[13:].tolist()
    # A single pseudo-observation adds the unit ridge penalty. Each subsequent
    # row contains the two forecasts frozen just before that purchase.
    gaps, errors = [1.0], [0.0]
    for row in log:
        coef = np.linalg.lstsq(np.array(gaps)[:, None], errors, rcond=None)[0].item()
        alpha = np.clip(coef, 0, 1)
        b, h = active_policy.fit_clock(design[paid], t[paid], d[paid])
        c, _ = active_policy.fit_clock(design[paid], t[paid], ~d[paid])
        rates, censor = np.exp(design @ b), np.exp(design @ c)
        pooled = (d[paid].sum() + 0.5) / (len(paid) + 1)
        individual = rates / (rates + censor)
        weight = (1 - alpha) * pooled + alpha * individual
        cov = np.linalg.inv(h)
        target = active_policy.pair_matrix(design, b, cov, rates, censor, k[:, paid].max(axis=1))
        gain = []
        for i in remaining:
            updated = np.linalg.inv(h + weight[i] * np.outer(design[i], design[i]))
            gain.append(np.trace(target @ (cov - updated)))
        pick = remaining.pop(np.argmax(gain))
        assert row["id"] == ids[len(paid)] == pick
        assert not row["fallback"]
        np.testing.assert_allclose(
            [row["alpha"], row["pooled"], row["individual"], row["weight"]],
            [alpha, pooled, individual[pick], weight[pick]],
            rtol=1e-11,
            atol=1e-12,
        )
        gaps.append(individual[pick] - pooled)
        errors.append(float(d[pick]) - pooled)
        paid.append(pick)
    assert log[0]["alpha"] == 0
    assert any(0 < row["alpha"] < 1 for row in log)


@pytest.mark.parametrize(
    "policy,previous,alpha", [("pooled", "pooled", 0), ("individual", "1111", 1)]
)
def test_fixed_endpoints_replay_ablation(pool, policy, previous, alpha):
    x, t, d, perm = pool
    expected, earlier = ablation_policy.select(x, Vault(t, d), perm, 62, previous)
    ids, log = select(x, Vault(t, d), perm, 62, policy)
    np.testing.assert_array_equal(ids, expected)
    assert [row["id"] for row in log] == expected[13:].tolist()
    assert [row["fallback"] for row in log] == [row["fallback"] for row in earlier]
    for row in log:
        assert row["alpha"] == alpha
        assert row["weight"] == pytest.approx(row[policy])


@pytest.mark.parametrize("policy", POLICIES)
def test_hidden_records_cannot_affect_their_own_selection_or_forecasts(pool, policy):
    x, t, d, perm = pool
    reference, log = select(x, Vault(t, d), perm, 38, policy)
    for count in (13, 21, 37):
        hidden = np.ones(len(t), bool)
        hidden[reference[:count]] = False
        altered = Vault(np.where(hidden, 3 * t + 1, t), d ^ hidden)
        ids, replayed = select(x, altered, perm, count + 1, policy)
        np.testing.assert_array_equal(ids, reference[: count + 1])
        np.testing.assert_array_equal(ids, altered.paid)
        assert replayed == log[: count + 1 - 13]


@pytest.mark.parametrize("policy", POLICIES)
def test_prefix_then_fallback_ties_use_original_order(pool, policy):
    x, t, d, perm = pool
    for stop in (13, 25):
        ids, log = select(np.zeros_like(x), Vault(t, d), perm, stop, policy)
        np.testing.assert_array_equal(ids, perm[:stop])
        assert len(log) == stop - 13
        assert all(row["fallback"] for row in log)
        if policy == "blend":
            for row in log:
                assert row["individual"] == pytest.approx(row["pooled"])
                assert row["alpha"] == pytest.approx(0, abs=1e-12)


def test_invalid_requests_fail_before_purchase(pool):
    x, t, d, perm = pool
    bad = x.copy()
    bad[0, 0] = np.nan
    for features, order, budget, policy in (
        (x, perm, 25, "oracle"),
        (x, perm, 25, "1111"),
        (x, perm, 12, "blend"),
        (x, perm, 63, "blend"),
        (x, perm, 25.5, "blend"),
        (x, perm.astype(float), 25, "blend"),
        (x, np.zeros_like(perm), 25, "blend"),
        (x[:, :-1], perm, 25, "blend"),
        (bad, perm, 25, "blend"),
    ):
        vault = Vault(t, d)
        with pytest.raises(ValueError):
            select(features, vault, order, budget, policy)
        assert vault.paid == []
