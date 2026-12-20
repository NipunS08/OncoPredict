"""Independent checks of ranking uncertainty and sequential access to synthetic outcomes."""

import math
from itertools import combinations

import numpy as np
import pytest

from oncopredict import ordering_policy
from oncopredict.acquisition import Vault
from oncopredict.active_policy import fit_clock, pair_matrix, select


def scalar_matrix(design, beta, cov, rates, censor, seen, residual):
    """Sum individual pairs with scalar Gaussian tail probabilities."""
    total = np.zeros_like(cov)
    for a, b in combinations(range(len(design)), 2):
        diff = design[a] - design[b]
        if not diff.any():
            continue
        variance = diff @ cov @ diff
        k = (diff @ beta) / math.sqrt(variance)
        tails = [0.5 * math.erfc(z / math.sqrt(2)) for z in (k, -k)]
        density_sq = math.exp(-(k**2)) / (2 * math.pi)
        bits = density_sq / (2 * math.log(2) * math.prod(tails))
        event = rates[a] + rates[b]
        q = event / (event + censor[a] + censor[b])
        uncovered = ((1 - seen[a]) + (1 - seen[b])) / 2 if residual else 1
        total += q * bits * uncovered * np.outer(diff, diff) / variance
    return total / math.comb(len(design), 2)


@pytest.mark.parametrize("residual", [True, False])
def test_pair_matrix_matches_scalar_pairs_including_duplicates(residual):
    rng = np.random.default_rng(7501)
    x = np.column_stack([np.ones(19), rng.normal(size=(19, 8))])
    x[4] = x[0]
    beta = rng.normal(scale=0.2, size=9)
    f = rng.normal(size=(9, 9))
    cov = np.linalg.inv(f.T @ f + np.eye(9))
    rates, censor = np.exp(x @ beta), rng.lognormal(size=len(x))
    seen = np.linspace(0, 1, len(x))
    args = x, beta, cov, rates, censor, seen
    got = pair_matrix(*args, residual=residual)
    np.testing.assert_allclose(got, scalar_matrix(*args, residual), rtol=1e-11, atol=1e-13)
    np.testing.assert_allclose(got, got.T, atol=1e-14)
    np.testing.assert_array_equal(got[0], 0)
    assert np.linalg.eigvalsh(got).min() >= -1e-13


def test_residual_uses_both_endpoints_and_fixed_denominator():
    x = np.zeros((3, 9))
    x[:, 0] = 1
    x[2, 8] = 3
    args = x, np.zeros(9), np.eye(9), np.ones(3), np.ones(3)
    # Two identical rows, k = 0 and q = 1/2. Only pairs touching row 2 contribute.
    unweighted = np.zeros((9, 9))
    unweighted[8, 8] = 1 / (3 * math.pi * math.log(2))
    for seen, fraction in [([0, 0, 0], 1), ([1, 1, 0], 0.5), ([1, 1, 1], 0)]:
        got = pair_matrix(*args, np.array(seen, float))
        np.testing.assert_allclose(got, fraction * unweighted, atol=1e-13)
    full = pair_matrix(*args, np.ones(3), residual=False)
    np.testing.assert_allclose(full, unweighted, atol=1e-13)


def test_ordering_limit_on_two_active_features():
    rng = np.random.default_rng(7502)
    x = np.column_stack([np.ones(23), rng.normal(size=(23, 2))])
    time = rng.lognormal(size=len(x))
    flags = rng.random(len(x)) < 0.4
    padded = np.pad(x, [(0, 0), (0, 6)])
    beta, precision = fit_clock(padded, time, flags)
    b, h = ordering_policy.fit_clock(x, time, flags)
    np.testing.assert_allclose(beta[:3], b, rtol=0, atol=1e-8)
    np.testing.assert_allclose(beta[3:], 0, atol=1e-12)
    np.testing.assert_allclose(precision[:3, :3], h, atol=1e-8)
    rates, censor = np.exp(x @ b), rng.lognormal(size=len(x))
    expected = ordering_policy.pair_target(x, b, np.linalg.inv(h), rates, censor, sign=True)
    got = pair_matrix(
        padded, beta, np.linalg.inv(precision), rates, censor, rng.random(len(x)), residual=False
    )
    np.testing.assert_allclose(got[:3, :3], expected, atol=1e-9)
    np.testing.assert_array_equal(got[3:], 0)


@pytest.mark.parametrize("event_count", [0, 7, 21])
def test_paid_clock_stationarity_curvature_and_scale(event_count):
    rng = np.random.default_rng(7503)
    x = np.column_stack([np.ones(21), rng.normal(size=(21, 8))])
    time = rng.lognormal(size=len(x))
    d = np.arange(len(x)) < event_count
    beta, precision = fit_clock(x, time, d)
    # The intercept has half a pseudo-event and one pseudo-exposure.
    score = 2 * beta
    score[0] = math.exp(beta[0]) - 0.5
    expected = np.diag([math.exp(beta[0])] + [2.0] * 8)
    for row, t, event in zip(x, time, d, strict=True):
        mass = math.exp(row @ beta) * t / time.mean()
        score += (mass - int(event)) * row
        expected += mass * np.outer(row, row)
    np.testing.assert_allclose(score, 0, atol=1e-7)
    np.testing.assert_allclose(precision, expected, atol=1e-7, rtol=1e-9)
    assert np.linalg.eigvalsh(precision).min() > 0
    b, h = fit_clock(x, time * 365.25, d)
    np.testing.assert_allclose(b, beta, atol=1e-7)
    np.testing.assert_allclose(h, precision, atol=1e-7)


def test_revealing_an_outcome_cannot_change_its_own_purchase_or_earlier_choices():
    rng = np.random.default_rng(7504)
    x = rng.normal(size=(62, 8))
    t, d = rng.lognormal(size=62), rng.random(62) < 0.35
    perm = rng.permutation(62)

    def run(time, events):
        vault = Vault(time, events)
        ids, log = select(x, vault, perm, 38, policy="proposed")
        np.testing.assert_array_equal(ids, vault.paid)
        np.testing.assert_array_equal(ids[:13], perm[:13])
        assert len(ids) == len(set(ids)) == 38
        assert len(log) == 25
        return ids

    reference = run(t, d)
    for paid in (13, 24, 37, 38):
        unseen = np.ones(len(t), dtype=bool)
        unseen[reference[:paid]] = False
        altered = run(np.where(unseen, 5 * t + 4, t), d ^ unseen)
        np.testing.assert_array_equal(altered[: paid + 1], reference[: paid + 1])
