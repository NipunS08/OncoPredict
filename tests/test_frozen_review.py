"""Rehearse freezing and transport using generated arrays only."""

import json

import numpy as np
import pytest

from oncopredict import frozen_review as fr
from oncopredict.acquisition import Vault, kernel
from oncopredict.benchmark import SPEC, permutation, replay, sizes
from oncopredict.survival import standardize


@pytest.fixture(scope="module")
def case():
    rng = np.random.default_rng(101)
    x = rng.normal(size=(62, 2))
    t = rng.integers(1, 15, size=62).astype(float)
    d = rng.random(62) < 0.5
    target = rng.normal(1, 2, size=(43, 2))
    frozen = fr.freeze(x, t, d, 1017)
    return x, t, d, target, json.loads(json.dumps(frozen, allow_nan=False))


def test_all_frozen_scores_and_review_counts_match_replays(case):
    x, t, d, target, frozen = case
    train, test = standardize(x, target)
    k = kernel(train)
    scores = fr.predict(frozen, target)
    assert scores.shape == (13, 5, 43)
    assert frozen["names"] == [
        f"{p}_{b}" for p in ("random", "coverage", "diversity", "order") for b in (40, 60, 80)
    ] + ["full"]
    for p in fr.POLICIES:
        logs = []
        for j, start in enumerate(SPEC["starts"]):
            pred, ledger, ids = replay(
                p,
                train,
                test,
                k,
                None,
                Vault(t, d),
                permutation(62, 1017, start, 0),
                np.random.default_rng([1017, start, 0, 738]),
                SPEC["ridge"],
            )
            assert sorted(ids) == list(range(62))
            logs.append(ledger)
            for i, b in enumerate((40, 60, 80), start=3):
                idx = frozen["names"].index(f"{p}_{b}")
                np.testing.assert_allclose(scores[idx, j], pred[i], atol=1e-14, rtol=0)
            np.testing.assert_allclose(scores[-1, j], pred[-1], atol=1e-14, rtol=0)
        for i, b in enumerate((40, 60, 80), start=3):
            log = frozen["logs"][f"{p}_{b}"]
            assert log["fits"] == 5 and log["paid"] == 5 * sizes(62)[i]
            assert log["events"] == sum(v[i]["events"] for v in logs)
            assert log["fallback_reviews"] == sum(
                item["policy_fallback"] for v in logs for item in v[: i + 1]
            )
            assert log["failures"] == sum(bool(v[i]["fit_failure"]) for v in logs)
    assert frozen["logs"]["full"]["paid"] == 310
    assert frozen["logs"]["full"]["events"] == 5 * d.sum()


def test_prediction_is_row_local_and_frozen(case):
    *_, target, frozen = case
    before = json.dumps(frozen, sort_keys=True)
    scores = fr.predict(frozen, target)
    np.testing.assert_array_equal(scores[:, :, ::-1], fr.predict(frozen, target[::-1]))
    np.testing.assert_array_equal(scores[:, :, :1], fr.predict(frozen, target[:1]))
    altered = target.copy()
    altered[1:] = 1e6
    np.testing.assert_array_equal(scores[:, :, 0], fr.predict(frozen, altered)[:, :, 0])
    assert before == json.dumps(frozen, sort_keys=True)


@pytest.mark.parametrize(
    "field", ["coefficients", "center", "scale", "names", "schema", "logs", "sha256"]
)
def test_digest_catches_corruption(case, field):
    *_, target, frozen = case
    altered = json.loads(json.dumps(frozen))
    if field == "logs":
        altered["logs"]["full"]["paid"] -= 1
    elif field == "coefficients":
        altered["coefficients"][0][0][0] += 1
    elif field in ("center", "scale"):
        altered[field][0] += 1
    elif field == "names":
        altered[field].reverse()
    else:
        altered[field] = "changed"
    with pytest.raises(ValueError, match="checksum"):
        fr.predict(altered, target)


def test_no_events_and_constant_source_feature():
    frozen = fr.freeze(np.ones((62, 2)), np.ones(62), np.zeros(62, bool), 23)
    assert frozen["scale"] == [1.0, 1.0]
    assert all(log["failures"] == 5 for log in frozen["logs"].values())
    assert frozen["logs"]["order_80"]["fallback_reviews"] == 5 * (50 - 13)
    assert not fr.predict(frozen, np.arange(16).reshape(8, 2)).any()


def test_unpaid_outcomes_cannot_affect_first_frozen_order_fit(case):
    x, t, d, target, frozen = case
    start = SPEC["starts"][0]
    train, test = standardize(x, target)
    _, _, order = replay(
        "order",
        train,
        test,
        kernel(train),
        None,
        Vault(t, d),
        permutation(62, 1017, start, 0),
        np.random.default_rng([1017, start, 0, 738]),
    )
    hidden = order[sizes(62)[3] :]
    t2, d2 = t.copy(), d.copy()
    t2[hidden] += 1234
    d2[hidden] = ~d2[hidden]
    altered = fr.freeze(x, t2, d2, 1017)
    first = frozen["names"].index("order_40")
    assert frozen["coefficients"][first][0] == altered["coefficients"][first][0]


def test_invalid_or_duplicate_source_records_rejected(case, monkeypatch):
    x, t, d, target, frozen = case
    with pytest.raises(ValueError):
        fr.freeze(x[:-1], t, d, 3)
    with pytest.raises(ValueError):
        fr.freeze(x, t, np.full(62, 3), 3)
    with pytest.raises(ValueError):
        fr.predict(frozen, target[:, 0])

    def bad_policy(*args):
        return np.zeros((7, 2)), [], [0] * 62

    monkeypatch.setattr(fr, "replay", bad_policy)
    with pytest.raises(ValueError, match="repeated"):
        fr.freeze(x, t, d, 1017)
