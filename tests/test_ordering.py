"""Exercise the paired experiment and its diagnostics using only generated inputs."""

from copy import deepcopy
from math import log, pi
from xml.etree import ElementTree

import numpy as np
import pytest

from oncopredict.acquisition import Vault
from oncopredict.ordering import POLICIES, SETTINGS, N, generate, stream, train_pool, trial
from oncopredict.ordering_analysis import (
    FIRST,
    LENGTH,
    MID,
    PREFIX,
    STOP,
    audit_row,
    exact_gain,
    paired,
    proxy_check,
)
from oncopredict.ordering_policy import TOL, choose_first, select, sign_weight
from oncopredict.ordering_report import forest
from oncopredict.survival import concordance, fit, standardize


@pytest.mark.parametrize("k", [0.0, 0.5, 1.0, 2.0, 4.0])
def test_first_order_information(k):
    assert exact_gain(k, 0) == pytest.approx(0, abs=1e-12)
    assert exact_gain(k, 0.25) == pytest.approx(exact_gain(-k, 0.25), abs=1e-11)
    assert exact_gain(k, 0.0001) == pytest.approx(0.0001 * sign_weight(k), abs=3e-9)
    assert sign_weight(k) == pytest.approx(sign_weight(-k))
    assert sign_weight(k) <= 1 / (pi * log(2)) + 1e-14


def test_large_updates_lose_accuracy():
    assert exact_gain(0, 0.9) > 0.9 * sign_weight(0) + 0.2
    for k, r in [(0, -1), (1, 1), (float("nan"), 0.1)]:
        with pytest.raises(ValueError, match="Invalid Gaussian"):
            exact_gain(k, r)


def test_ties_and_degenerate_profiles_follow_permutation():
    assert choose_first(np.array([1 - 0.5 * TOL, 1])) == 0
    assert choose_first(np.array([1 - 2 * TOL, 1])) == 1
    perm = stream(0, 1422, 3).permutation(N)
    x = np.zeros((N, 2))
    for flag in (False, True):
        vault = Vault(np.ones(N), np.full(N, flag))
        order, log = select(x, vault, perm, N)
        assert np.array_equal(order, perm)
        assert all(e["fallback"] and e["score"] == 0 and not e["changed"] for e in log)
    for bad in (np.arange(N - 1), np.zeros(N, int), np.arange(N)[::-1].astype(float)):
        with pytest.raises(ValueError, match="Invalid acquisition"):
            select(x, vault, bad, N)
    with pytest.raises(ValueError, match="Budget"):
        select(x, vault, perm, PREFIX - 1)


def test_single_feature_limits_pair_weighting():
    """In one effective direction the shared pair weight cannot change the ordering."""
    rng = np.random.default_rng(1701)
    x = np.column_stack((rng.normal(size=N), np.zeros(N)))
    t = rng.exponential(size=N)
    d = rng.random(N) < 0.5
    perm = rng.permutation(N)
    orders = [
        select(x, Vault(t, d), perm, STOP, p)[0]
        for p in ("proposed", "uniform", "no_entropy", "entropy_mix")
    ]
    assert all(np.array_equal(orders[0], order) for order in orders[1:])


def test_before_reveal_reference_uses_preceding_flags_only():
    flags = np.zeros((2, MID), int)
    flags[0, PREFIX:] = 1
    flags[1, -1] = 1
    q = np.full((2, LENGTH), 0.3)
    result = proxy_check(flags, q)
    errors = []
    for row in flags:
        for k in range(PREFIX, MID):
            errors.append(((sum(row[:k]) + 0.5) / (k + 1) - row[k]) ** 2)
    assert result["naive"] == pytest.approx(np.mean(errors))
    assert result["frequency"] == pytest.approx((LENGTH + 1) / (2 * LENGTH))
    assert result["difference"]["n"] == len(flags)
    with pytest.raises(ValueError, match="alignment"):
        proxy_check(flags, q[:, 1:])
    with pytest.raises(ValueError, match="alignment"):
        proxy_check(flags, q + 1)


def test_paired_interval_is_over_experiments():
    result = paired([-0.03, -0.02, 0.02, 0.03])
    assert result["mean"] == pytest.approx(0.0, abs=1e-16)
    assert result["losses"] == 1
    assert result["sd"] == pytest.approx((0.0026 / 3) ** 0.5)
    assert result["se"] == result["sd"] / 2
    assert result["interval"][1] == pytest.approx(3.182446305 * result["se"])
    assert paired([0.0, 0.0])["interval"] == [0, 0]
    for values in ([0], [1, np.nan], [[0, 1], [1, 2]]):
        with pytest.raises(ValueError, match="Invalid paired"):
            paired(values)


@pytest.fixture(scope="module")
def experiment():
    return trial(0, 1050)


@pytest.mark.parametrize(
    "field", ["setting", "paid", "prefix", "flag", "probability", "failed", "missing"]
)
def test_reject_mismatched_or_corrupt_ledger(experiment, field):
    audit_row(experiment, 0, 1050)
    record = deepcopy(experiment)
    arm = record["policies"]["proposed"]
    if field == "setting":
        record["rep"] += 1
    if field == "paid":
        arm["order"][-1] = arm["order"][0]
    if field == "prefix":
        arm["order"][:2] = arm["order"][:2][::-1]
    if field == "flag":
        arm["labels"][PREFIX] ^= 1
    if field == "probability":
        arm["proxy"][0] = float("nan")
    if field == "failed":
        arm["fail"][1] ^= 1
    if field == "missing":
        del record["policies"]["uniform"]
    with pytest.raises(ValueError):
        audit_row(record, 0, 1050)


def test_checkpoint_predictions_match_fresh_fits_and_direct_pair_scoring():
    s, i = SETTINGS.index("shift"), 948
    x, t, d = generate(s, i, True)
    xt, y, ev = generate(s, i, False, 180)
    a, b = standardize(x, xt)
    row = trial(s, i, 180)
    for p in POLICIES:
        for j, limit in enumerate((FIRST, MID, STOP)):
            ids = np.sort(row["policies"][p]["order"][:limit])
            pred = fit(a[ids], t[ids], d[ids]).predict(b)
            assert row["policies"][p]["c"][j] == pytest.approx(concordance(y, ev, pred), abs=1e-13)
    assert row["full"] == pytest.approx(concordance(y, ev, fit(a, t, d).predict(b)), abs=1e-13)
    # Test size and outcomes cannot change any record purchase or proxy.
    alt = trial(s, i, 93)
    for p in POLICIES:
        a, b = (r["policies"][p].copy() for r in (row, alt))
        del a["c"], b["c"]
        assert a == b


def test_all_censored_runs_keep_constant_rankings():
    x, t, _ = generate(0, 930, True)
    beta, policies, failed = train_pool(x, t, np.zeros(N, bool), np.arange(N), stream(0, 930, 4))
    assert failed == 1
    assert not beta.any()
    assert all(p["fail"] == [1, 1, 1] for p in policies.values())


def test_plot_has_point_for_every_generated_setting():
    data = {
        s: {"methods": {"coverage": {"paired": paired([-0.001, 0.001] * 40)}}} for s in SETTINGS
    }
    svg = ElementTree.fromstring(forest(data))
    dots = svg.findall(".//{http://www.w3.org/2000/svg}circle")
    assert len(dots) == len(SETTINGS)
    assert len({point.get("cy") for point in dots}) == len(SETTINGS)
    assert "GSE" not in forest(data)
