"""Checks for the offline Step 6 export using invented aggregates only."""

import json

import pytest

from oncopredict import review


@pytest.fixture
def inputs():
    curve = [0.5, 0.51, 0.55, 0.59, 0.63, 0.64, 0.65]
    original = {
        "n": 62,
        "events": 21,
        "budgets": [5, 10, 20, 40, 60, 80, 100],
        "curves": {p: curve.copy() for p in ("random", "coverage", "order")},
        "record": "private",
    }
    study = {"supported": 1000, "support": {}, "results": {}, "audit": {"curves": {}}}
    for ref in review.REFS:
        study["support"][ref] = {"feasibility_only": False}
        study["audit"]["curves"][ref] = {p: curve.copy() for p in review.POLICIES}
        policies = {}
        for p in review.POLICIES:
            policies[p] = {
                "c60": 0.63,
                "intervals": {"vs_full": [-0.05, 0.01]},
                "estimates": {"vs_full": -0.02},
                "draws": 250 if p == "order" else 1000,
                "predictions": ["private"],
            }
        study["results"][ref] = {"full": 0.65, "policies": policies}
    return study, original


def test_offline_export_has_only_whitelisted_numbers(inputs):
    out = review.release(*inputs)
    assert set(out) == {"version", "original", "common"}
    assert out["version"] == 1
    assert "private" not in json.dumps(out, allow_nan=False)
    for ref in ("original", "common"):
        assert set(out[ref]) == {"full", "methods"}
        assert out[ref]["full"] == 0.65
        methods = out[ref]["methods"]
        assert set(methods) == {"random", "coverage", "diversity", "order"}
        for p, row in methods.items():
            assert row == {
                "c": 0.63,
                "low": -0.05,
                "high": 0.01,
                "draws": 250 if p == "order" else 1000,
            }


@pytest.mark.parametrize(
    ("key", "value", "message"),
    [
        ("c60", float("nan"), "Invalid endpoint"),
        ("intervals", {"vs_full": [0.01, -0.05]}, "Invalid endpoint"),
        ("intervals", {"vs_full": [-0.09, 0.02]}, "Expand chart domain"),
        ("intervals", {"vs_full": [-0.03, 0.07]}, "Expand chart domain"),
        ("intervals", {"vs_full": [-0.03, float("inf")]}, "Invalid endpoint"),
        ("draws", 1000, "Wrong resampling"),
        ("estimates", {"vs_full": 0.02}, "Invalid difference"),
    ],
)
def test_invalid_comparisons_never_export(inputs, key, value, message):
    inputs[0]["results"]["common"]["policies"]["order"][key] = value
    with pytest.raises(ValueError, match=message):
        review.release(*inputs)


def test_cross_checks_earlier_and_current_curves(inputs):
    study, original = inputs
    original["curves"]["coverage"][3] += 0.01
    with pytest.raises(ValueError, match="Inconsistent earlier"):
        review.release(*inputs)
    original["curves"]["coverage"][3] = 0.59
    study["audit"]["curves"]["common"]["diversity"][4] = 0.62
    with pytest.raises(ValueError, match="Recount disagrees"):
        review.release(*inputs)


def test_require_full_study_support(inputs):
    study, _ = inputs
    study["support"]["common"]["feasibility_only"] = True
    with pytest.raises(ValueError, match="Insufficient study support"):
        review.release(*inputs)


@pytest.mark.parametrize("groups, eligible", [(14, 0), (13, 1)])
def test_changed_readiness_stops_before_reading_any_study(monkeypatch, groups, eligible):
    monkeypatch.setattr(review, "check", lambda: {"external_groups": groups, "eligible": eligible})
    monkeypatch.setattr(review, "assemble", lambda: pytest.fail("unexpected study access"))
    with pytest.raises(ValueError, match="Review scope changed"):
        review.build()
