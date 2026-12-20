"""Independent checks for the Step 8 selection score on generated examples."""

import math
from itertools import combinations

import numpy as np
import pytest

from oncopredict.acquisition import Vault
from oncopredict.ordering_policy import fit_clock, pair_target, select, trace_drop, utilities


def direct_target(x, beta, covariance, rates, censor, entropy=True, observable=True, sign=False):
    """Enumerate unordered pairs, using scalar probabilities and entropy in bits."""
    total = np.zeros((x.shape[1], x.shape[1]))
    for i, j in combinations(range(len(x)), 2):
        delta = x[i] - x[j]
        if not delta.any():
            continue
        weight = 1.0
        if observable:
            observed = rates[i] + rates[j]
            weight *= observed / (observed + censor[i] + censor[j])
        if entropy:
            sd = math.sqrt(delta @ covariance @ delta)
            k = beta @ delta / sd
            both = [math.erfc(s * k / math.sqrt(2)) / 2 for s in (-1, 1)]
            if sign:
                phi = math.exp(-0.5 * k**2) / math.sqrt(2 * math.pi)
                weight *= phi**2 / (2 * math.log(2) * math.prod(both) * sd**2)
            else:
                weight *= -sum(a * math.log2(a) for a in both if a > 0)
        total += weight * np.outer(delta, delta)
    return total / math.comb(len(x), 2)


def direct_drop(precision, target, candidates, probabilities):
    """Refactor every updated matrix instead of reusing the rank-one shortcut."""
    base = np.trace(np.linalg.solve(precision, target))
    drops = []
    for z, q in zip(candidates, probabilities, strict=True):
        updated = precision + q * np.outer(z, z)
        drops.append(base - np.trace(np.linalg.solve(updated, target)))
    return np.array(drops)


@pytest.fixture
def pool():
    rng = np.random.default_rng(871103)
    z = rng.normal(size=(12, 2))
    z[-1] = z[0]
    x = np.column_stack([np.ones(len(z)), z])
    beta = np.array([0.43, -0.54, 1.21])
    r = np.array([[1.7, 1.1, -0.6], [0.1, -0.45, 0.7], [0.9, 2, 1]])
    p = r.T @ r + 0.4 * np.eye(3)
    return x, beta, p, np.exp(x @ beta), np.exp(x @ np.array([-0.9, 0.8, -0.2]))


@pytest.mark.parametrize("entropy", [True, False])
@pytest.mark.parametrize("observable", [True, False])
def test_target_matches_direct_unordered_pairs(pool, entropy, observable):
    x, beta, precision, rates, censor = pool
    args = (x, beta, np.linalg.inv(precision), rates, censor)
    got = pair_target(*args, entropy=entropy, observable=observable)
    expected = direct_target(*args, entropy=entropy, observable=observable)
    np.testing.assert_allclose(got, expected, atol=1e-13, rtol=1e-12)
    np.testing.assert_allclose(got[0], 0, atol=1e-14)
    assert np.linalg.eigvalsh(got).min() >= -1e-13


@pytest.mark.parametrize("observable", [False, True])
def test_gaussian_sign_information_matches_scalar_pair_sum(pool, observable):
    x, beta, precision, rates, censor = pool
    args = (x, beta, np.linalg.inv(precision), rates, censor)
    got = pair_target(*args, entropy=True, sign=True, observable=observable)
    expected = direct_target(*args, sign=True, observable=observable)
    np.testing.assert_allclose(got, expected, atol=1e-13, rtol=1e-12)
    q = rates / (rates + censor)
    values = trace_drop(precision, got, x, q)
    np.testing.assert_allclose(values, direct_drop(precision, expected, x, q), atol=1e-12)


def test_gaussian_sign_is_invariant_to_rescaling_the_pair_difference():
    x = np.array([[1.0, 0.0, 0.0], [1.0, 4.0, 0.0]])
    args = np.zeros(3), np.eye(3), np.ones(2), np.ones(2)
    # At k=0, qpair=1/2 gives a directional weight of 1/(2 pi ln(2)).
    expected = np.diag([0, 1 / (2 * math.pi * math.log(2)), 0])
    for distance in (0.125, 1.0, 4.0):
        x[1, 1] = distance
        np.testing.assert_allclose(pair_target(x, *args, sign=True), expected, atol=1e-13)


def test_pair_censoring_and_duplicate_denominator():
    # Two of three pairs contribute a squared difference of four in column one.
    x = np.array([[1.0, 0, 0], [1.0, 0, 0], [1.0, 2, 0]])
    rates = np.array([1.0, 1.0, 3.0])
    censor = np.array([3.0, 3.0, 9.0])
    # Slopes zero give exactly one bit, with pair observability 4 / 16.
    args = x, np.array([7.0, 0, 0]), np.eye(3), rates
    total = pair_target(*args, censor)
    np.testing.assert_allclose(total, np.diag([0.0, 2 / 3, 0.0]), atol=1e-14)
    np.testing.assert_allclose(pair_target(*args, censor, observable=False), 4 * total)
    np.testing.assert_allclose(pair_target(*args, 3 * censor), 0.4 * total)


@pytest.mark.parametrize("sign", [False, True])
def test_pair_zero_information_and_saturated_ordering(sign):
    x = np.array([[1.0, 1, 0], [1.0, 1, 0], [1.0, -1, 0]])
    # All non-duplicate pairs have essentially deterministic order.
    args = (x, np.array([0.0, 500.0, 0.0]), np.eye(3), np.ones(3), np.ones(3))
    target = pair_target(*args, sign=sign)
    assert np.isfinite(target).all()
    np.testing.assert_allclose(target, 0, atol=1e-12)
    np.testing.assert_allclose(trace_drop(np.eye(3), target, x, np.ones(3)), 0, atol=1e-12)


def test_trace_drop_matches_refactorization_with_censoring(pool):
    x, beta, precision, rates, censor = pool
    target = direct_target(x, beta, np.linalg.inv(precision), rates, censor)
    probabilities = rates / (rates + censor)
    probabilities[:3] = [0.0, 1.0, 1e-14]
    got = trace_drop(precision, target, x, probabilities)
    reference = direct_drop(precision, target, x, probabilities)
    np.testing.assert_allclose(got, reference, atol=1e-13, rtol=1e-12)
    assert np.isfinite(got).all() and (got >= 0).all() and got[0] == 0
    # With probability zero, the update cannot reduce any variance.
    np.testing.assert_array_equal(trace_drop(precision, target, x, np.zeros(len(x))), 0)


def test_higher_observability_increases_gain_with_diminishing_returns():
    x = np.tile([1.0, 2.0, -1.0], (5, 1))
    q = np.linspace(0, 1, len(x))
    got = trace_drop(np.eye(3), np.diag([0.0, 1.0, 1.0]), x, q)
    np.testing.assert_allclose(got, 5 * q / (1 + 6 * q), atol=1e-13)
    assert (np.diff(got) > 0).all() and (np.diff(got, n=2) < 0).all()


@pytest.mark.parametrize("sign", [False, True])
def test_no_information_from_identical_profiles(sign):
    x = np.tile([1.0, -0.5, 1.7], (4, 1))
    target = pair_target(x, np.ones(3), np.eye(3), np.ones(4), 2 * np.ones(4), sign=sign)
    np.testing.assert_array_equal(target, np.zeros((3, 3)))


def test_equivariance_to_rotation_permutation_and_common_clock_units(pool):
    x, beta, precision, rates, censor = pool
    cov = np.linalg.inv(precision)
    q = rates / (rates + censor)
    target = pair_target(x, beta, cov, rates, censor)
    baseline = trace_drop(precision, target, x, q)
    rotation = np.array([[1.0, 0, 0], [0, 0.6, -0.8], [0, 0.8, 0.6]])
    ids = np.random.default_rng(871104).permutation(len(x))
    y = x[ids] @ rotation
    new = pair_target(
        y, rotation.T @ beta, rotation.T @ cov @ rotation, 365 * rates[ids], 365 * censor[ids]
    )
    np.testing.assert_allclose(new, rotation.T @ target @ rotation, atol=1e-13, rtol=1e-12)
    values = trace_drop(rotation.T @ precision @ rotation, new, y, q[ids])
    np.testing.assert_allclose(values, baseline[ids], atol=1e-13, rtol=1e-12)


@pytest.mark.parametrize("count", [0, 3, 12])
def test_clock_homogeneous_exposures_have_closed_form_even_with_no_events(count):
    x = np.tile([1.0, 0.0, 0.0], (12, 1))
    t = np.linspace(0.25, 3.0, len(x))
    d = np.arange(len(x)) < count
    beta, precision = fit_clock(x, t, d)
    expected = np.array([math.log((count + 0.5) / (len(x) + 1)), 0.0, 0.0])
    np.testing.assert_allclose(beta, expected, atol=1e-7, rtol=0)
    np.testing.assert_allclose(precision, np.diag([count + 0.5, 2.0, 2.0]), atol=1e-7)


def test_clock_stationarity_curvature_and_time_units(pool):
    x = pool[0]
    t = np.array([1.5, 0.2, 0.2, 0.7, 1.6, 3.0, 0.8, 2.1, 2.4, 1.2, 1.8, 1.6])
    d = np.arange(len(x)) % 3 == 0
    for status in (d, ~d):
        beta, precision = fit_clock(x, t, status)
        rate0 = math.exp(beta[0])
        score = np.array([rate0 - 0.5, 2 * beta[1], 2 * beta[2]])
        expected = np.diag([rate0, 2.0, 2.0])
        for row, exposure, indicator in zip(x, t / t.mean(), status, strict=True):
            mu = exposure * math.exp(row @ beta)
            score += (mu - float(indicator)) * row
            expected += mu * np.outer(row, row)
        np.testing.assert_allclose(score, 0, atol=1e-7, rtol=0)
        np.testing.assert_allclose(precision, expected, atol=1e-7, rtol=1e-9)
        assert np.linalg.eigvalsh(precision).min() > 0
        shifted, info = fit_clock(x, t * 365.25, status)
        np.testing.assert_allclose(shifted, beta, atol=1e-7, rtol=0)
        np.testing.assert_allclose(info, precision, atol=1e-7, rtol=1e-9)


def test_ablation_wiring_and_first_purchase(pool):
    x = pool[0]
    order = np.random.default_rng(871108).permutation(len(x))
    initial = math.ceil(len(x) / 5)
    paid, candidates = order[:initial], order[initial:]
    t = np.linspace(0.2, 2.4, len(x))
    d = np.zeros(len(x), dtype=bool)
    d[paid[1]] = True
    beta, precision = fit_clock(x[paid], t[paid], d[paid])
    c, _ = fit_clock(x[paid], t[paid], ~d[paid])
    rates, censor = np.exp(x @ beta), np.exp(x @ c)
    p = (rates / (rates + censor))[candidates]
    cov = np.linalg.inv(precision)
    expected = {
        "proposed": direct_target(x, beta, cov, rates, censor, sign=True),
        "no_entropy": direct_target(x, np.zeros(3), cov, rates, censor, sign=True),
        "no_censor": direct_target(x, beta, cov, rates, censor, observable=False, sign=True),
        "entropy_mix": direct_target(x, beta, cov, rates, censor),
        "uniform": direct_target(x, beta, cov, rates, censor, entropy=False, observable=False),
    }
    expected["sign_only"] = expected["proposed"]
    dist = np.linalg.norm(x[:, None, :] - x[None, :, :], axis=-1)
    similarity = np.exp(-0.5 * (dist / np.median(dist[dist > 0])) ** 2)
    cover = (
        np.array([similarity[:, [*paid, i]].max(axis=1).mean() for i in candidates])
        - similarity[:, paid].max(axis=1).mean()
    )
    for policy in (*expected, "logdet", "logdet_mix"):
        q = p if policy != "no_censor" else np.full_like(p, (d[paid].sum() + 0.5) / (initial + 1))
        if policy in expected:
            drop = direct_drop(precision, expected[policy], x[candidates], q)
        else:
            drop = np.array(
                [
                    math.log(
                        np.linalg.det(precision + u * np.outer(z, z)) / np.linalg.det(precision)
                    )
                    for z, u in zip(x[candidates], q, strict=True)
                ]
            )
        actual, proxy = utilities(x, paid, t[paid], d[paid], candidates, policy)
        np.testing.assert_allclose(actual, drop, rtol=1e-12, atol=1e-13)
        np.testing.assert_allclose(proxy, q, rtol=1e-12, atol=1e-13)
        score = drop / drop.max()
        if policy not in ("sign_only", "logdet"):
            score = np.sqrt(score * cover / cover.max())
        best = np.flatnonzero(score.max() - score <= 1e-12)[0]
        picked, log = select(x[:, 1:], Vault(t, d), order, initial + 1, policy=policy)
        assert len(log) == 1 and picked[-1] == candidates[best] == log[0]["id"]
        assert log[0]["coverage_gain"] == pytest.approx(cover[best], abs=1e-12)
        assert log[0]["event_proxy"] == pytest.approx(q[best], abs=1e-12)
        assert log[0]["score"] == pytest.approx(score[best], abs=1e-12)


def test_selection_sees_purchased_labels_only_and_never_rebuys():
    rng = np.random.default_rng(871105)
    n = 35
    x = rng.normal(size=(n, 2))
    x = (x - x.mean(axis=0)) / x.std(axis=0)
    time = rng.exponential(size=n)
    event = rng.random(n) < 0.4
    perm = rng.permutation(n)
    prefix = math.ceil(n / 5)
    stop = 22
    paid_labels = Vault(time, event)
    reference, _ = select(x, paid_labels, perm, stop, policy="proposed")
    reference = np.asarray(reference, int)
    np.testing.assert_array_equal(reference, paid_labels.paid)
    np.testing.assert_array_equal(reference[:prefix], perm[:prefix])
    assert len(np.unique(reference)) == len(reference) == stop
    for k in [prefix, prefix + 1, 16, stop - 1]:
        # At step k change all unpaid times and statuses, including the next purchase.
        hidden = np.ones(n, dtype=bool)
        hidden[reference[:k]] = False
        changed_t = np.where(hidden, 1_000 + np.arange(n), time)
        changed_d = event ^ hidden
        altered = Vault(changed_t, changed_d)
        order, _ = select(x, altered, perm, k + 1, policy="proposed")
        np.testing.assert_array_equal(order, reference[: k + 1])
        np.testing.assert_array_equal(altered.paid, order)

    class QueryOnly:
        """A selector reaching for raw outcome vectors will fail immediately."""

        @property
        def paid(self):
            return guarded.paid

        def query(self, ids):
            return guarded.query(ids)

    guarded = Vault(time, event)
    replay, _ = select(x, QueryOnly(), perm, stop, policy="proposed")
    np.testing.assert_array_equal(replay, reference)
    np.testing.assert_array_equal(guarded.paid, reference)
