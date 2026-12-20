"""Small, fully synthetic checks for the review audit."""

import json
from types import SimpleNamespace

import numpy as np
import pytest

from oncopredict.benchmark import SPEC, run
from oncopredict.costs import CHECKS, POLICIES, affordable, audit, composition, refit


def test_prefix_stops_at_unaffordable_review_even_if_later_costs_fit():
    assert affordable([1, 2, 1], 2) == (1, 1)
    assert affordable([1, 2, 1], 3) == (2, 0)
    assert affordable([2, 1], 1) == (0, 1)
    assert affordable([2, 1], 4) == (2, 1)
    for costs, cap in [([0, 1], 2), ([1, -1], 2), ([1], -1), ([1.2], 2)]:
        with pytest.raises(ValueError):
            affordable(costs, cap)


def test_paid_pair_ties_censoring_and_set_overlap():
    # The event at 2 cannot be ordered against the other observation at 2.
    t = np.array([1, 2, 2, 4, 7])
    d = np.array([True, True, False, False, True])
    grade = np.array([0, 0, 1, 0, 1])
    orders = {
        "random": np.arange(5),
        "coverage": np.array([4, 1, 2, 3, 0]),
        "order": np.array([3, 2, 1, 4, 0]),
    }
    result = composition(orders, 4, grade, t, d)
    r = result["random"]
    assert r["pairs"] == 4 and r["pair_fraction"] == pytest.approx(4 / 6)
    assert r["dysplasia"] == 0.25 and r["censored"] == 0.5
    assert r["overlap_coverage"] == 0.75 and not r["match_coverage"]
    assert result["order"]["match_coverage"]
    assert result["order"]["pairs"] == 2


def test_refit_ignores_unpaid_labels_and_charges_censoring():
    x = np.arange(12.0).reshape(6, 2) / 8
    t = np.arange(1.0, 7)
    d = np.array([True, True, True, False, True, False])
    order = np.array([1, 2, 0, 3, 5, 4])
    costs = np.array([1, 1, 1, 2, 1, 2])
    initial, row = refit(order, costs, 6, x, x[:2], t, d)
    assert row["reviews"] == 4 and row["spent"] == 5 and row["unspent"] == 1
    assert not row["failed"]
    t[4:] = 0.1
    d[4:] = ~d[4:]
    updated, row2 = refit(order, costs, 6, x, x[:2], t, d)
    np.testing.assert_array_equal(initial, updated)
    assert row == row2


def test_audit_reproduces_unit_costs_and_rejects_unpaid_pool_mismatch(monkeypatch, tmp_path):
    monkeypatch.setitem(SPEC, "partitions", [31])
    monkeypatch.setitem(SPEC, "starts", [11])
    rng = np.random.default_rng(105)
    x = rng.normal(size=(30, 2))
    grade = rng.integers(0, 2, size=30)
    t = rng.permutation(30) + 1.0
    d = rng.random(30) > 0.4
    data = SimpleNamespace(features=np.column_stack([x, grade]), time=t, event=d)
    path = tmp_path / "synthetic.jsonl"
    baseline = run(x, t, d, grade, POLICIES, SPEC["partitions"], SPEC["starts"], save=path)
    orders = {
        (r["partition"], r["start"], r["fold"], r["policy"]): np.array(r["order"])
        for r in map(json.loads, path.read_text().splitlines())
    }
    unit = audit(data, orders, surcharge=0)
    variable = audit(data, orders)
    for p, metrics in unit["variable"].items():
        np.testing.assert_allclose(
            metrics["curve"], np.array(baseline["policies"][p]["curve"])[CHECKS]
        )
        for row in variable["variable"][p]["budgets"]:
            assert row["cap"] == pytest.approx(row["spent"] + row["unspent"])
            assert 0 <= row["unspent"] <= 1
    bad_order = orders[31, 11, 0, "coverage"]
    bad_order[[9, 10]] = bad_order[[10, 9]]
    with pytest.raises(ValueError, match="Coverage sequence mismatch"):
        audit(data, orders)
    bad_order[0] = bad_order[1]
    with pytest.raises(ValueError, match="training pool"):
        audit(data, orders)
