"""Independent checks of the four adaptive components on artificial records."""

import math
from itertools import combinations

import numpy as np
import pytest

from oncopredict import active_policy
from oncopredict.ablation_policy import scores, select
from oncopredict.acquisition import Vault

BITS = tuple(f"{i:04b}" for i in range(16))


@pytest.fixture
def pool():
    rng = np.random.default_rng(130811)
    x = rng.normal(size=(62, 8))
    t = rng.lognormal(size=62)
    d = rng.random(62) < 0.35
    return x, t, d, rng.permutation(62)


def direct_score(design, paid, t, d, remaining, seen, policy):
    """Evaluate each candidate by recomputing the inverse and summing scalar pair gains."""
    switches = {"pooled": "1111", "plain_static": "0000", "plain_adaptive": "1111"}
    candidate, curvature, margin, observability = switches.get(policy, policy)
    rows = design[paid]
    beta, h = active_policy.fit_clock(rows, t, d)
    c, _ = active_policy.fit_clock(rows, t, ~d)
    rates, censor = np.exp(design @ beta), np.exp(design @ c)
    if curvature == "0":
        h = np.diag([0.5] + [2.0] * (design.shape[1] - 1))
        for row in rows:
            h += np.outer(row, row) / 2
    cov = np.linalg.inv(h)
    terms = []
    for a, b in combinations(range(len(design)), 2):
        diff = design[a] - design[b]
        if not diff.any():
            continue
        v = diff @ cov @ diff
        k = diff @ beta / math.sqrt(v) if margin == "1" else 0.0
        tails = [math.erfc(z / math.sqrt(2)) / 2 for z in (k, -k)]
        g = math.exp(-k * k) / (4 * math.pi * math.log(2) * math.prod(tails))
        rate = rates[a] + rates[b]
        q = rate / (rate + censor[a] + censor[b]) if observability == "1" else 0.5
        residual = 1 if policy.startswith("plain_") else 1 - (seen[a] + seen[b]) / 2
        terms.append((diff, g * q * residual / v))

    out = []
    for i in remaining:
        q = rates[i] / (rates[i] + censor[i]) if candidate == "1" else 0.5
        if policy == "pooled":
            q = (d.sum() + 0.5) / (len(d) + 1)
        updated = np.linalg.inv(h + q * np.outer(design[i], design[i]))
        gain = math.fsum(w * (delta @ (cov - updated) @ delta) for delta, w in terms)
        out.append(gain / math.comb(len(design), 2))
    return np.asarray(out)


@pytest.mark.parametrize("policy", [*BITS, "pooled", "plain_static", "plain_adaptive"])
def test_toggles_match_scalar_variance_reduction(pool, policy):
    x, t, d, _ = pool
    order = np.random.default_rng(901).permutation(19)
    paid, remaining = order[:13], order[13:]
    design = np.column_stack((np.ones(19), x[:19]))
    design[remaining[1]] = design[remaining[0]]
    seen = np.linspace(0.2, 0.9, 19)
    seen[paid] = 1
    args = design, paid, t[paid], d[paid], remaining, seen, policy
    expected = direct_score(*args)
    np.testing.assert_allclose(scores(*args), expected, atol=1e-13, rtol=1e-10)
    pairs = active_policy._pairs(design)
    np.testing.assert_allclose(scores(*args, pairs=pairs), expected, atol=1e-13, rtol=1e-10)


@pytest.mark.parametrize(
    "policy,previous",
    [
        ("0000", "static"),
        ("1111", "proposed"),
        ("plain_adaptive", "sign_only"),
        ("random", "random"),
    ],
)
def test_active_replay(pool, policy, previous):
    x, t, d, perm = pool
    expected, earlier = active_policy.select(x, Vault(t, d), perm, 38, previous)
    vault = Vault(t, d)
    actual, log = select(x, vault, perm, 38, policy)
    np.testing.assert_array_equal(actual, expected)
    np.testing.assert_array_equal(actual, vault.paid)
    np.testing.assert_array_equal(actual[:13], perm[:13])
    assert [entry["id"] for entry in log] == actual[13:].tolist()
    assert [entry["fallback"] for entry in log] == [entry["fallback"] for entry in earlier]


@pytest.mark.parametrize("policy", ["1000", "0100", "0010", "0001", "1111", "pooled"])
def test_unopened_outcomes_cannot_affect_the_next_query(pool, policy):
    x, t, d, perm = pool
    reference, _ = select(x, Vault(t, d), perm, 25, policy)
    for k in (13, 21, 24):
        hidden = np.ones(62, dtype=bool)
        hidden[reference[:k]] = False
        altered = Vault(np.where(hidden, 3 * t + 1, t), d ^ hidden)
        replayed, _ = select(x, altered, perm, 25, policy)
        np.testing.assert_array_equal(replayed[: k + 1], reference[: k + 1])


@pytest.mark.parametrize("policy", ["0000", "1111", "pooled", "plain_static", "plain_adaptive"])
def test_identical_profiles_fall_back_in_permutation_order(pool, policy):
    x, t, d, perm = pool
    order, log = select(np.zeros_like(x), Vault(t, d), perm, 25, policy)
    np.testing.assert_array_equal(order, perm[:25])
    assert len(log) == 12 and all(row["fallback"] for row in log)
