"""The selectors, budget, contrasts and independent censoring control on synthetic inputs."""

import numpy as np
import pytest
from scipy.stats import t as student

from oncopredict import adaptivity as study
from oncopredict.adaptivity_analysis import family, read_scores, summarize, verdict
from oncopredict.adaptivity_followup import clocks
from oncopredict.survival import concordance


def test_all_censored_retains_every_fit_and_charges_every_review():
    rng = np.random.default_rng(4453)
    x = rng.normal(size=(62, 8))
    perm = rng.permutation(62)
    fit = study.fit_condition(x, rng.exponential(size=62), np.zeros(62, bool), perm, [])
    np.testing.assert_array_equal(fit["failed"], np.ones(4))
    assert not fit["coef"].any()
    for paid in fit["ids"]:
        np.testing.assert_array_equal(paid[:13], perm[:13])
        assert len(set(paid)) == len(paid) == 38


def test_unpurchased_outcomes_cannot_change_the_adaptive_order_or_fit():
    rng = np.random.default_rng(405)
    x = rng.normal(size=(62, 8))
    perm = rng.permutation(62)
    pool = study.make_pool("target_train", 12456, "111")
    first = study.fit_condition(x, pool.time, pool.event, perm, [])
    unseen = np.ones(62, dtype=bool)
    unseen[first["ids"][2]] = False
    other = study.fit_condition(
        x, np.where(unseen, 0.25 + 9 * pool.time, pool.time), pool.event ^ unseen, perm, []
    )
    np.testing.assert_array_equal(first["ids"], other["ids"])
    np.testing.assert_array_equal(first["coef"][2], other["coef"][2])
    assert not np.array_equal(first["coef"][3], other["coef"][3])


def test_history_integrity_and_isolation_of_test_data(monkeypatch, tmp_path):
    calls = []
    make_pool = study.make_pool

    def only_train(split, *args):
        calls.append(split)
        assert split == "target_train"
        return make_pool(split, *args)

    monkeypatch.setattr(study, "make_pool", only_train)
    weights, _ = study.fit_rep(1)
    assert len(calls) == 8
    monkeypatch.setattr(study, "make_pool", make_pool)
    rows = study.evaluate(1, weights, verify=True)
    assert len(rows) == 32
    path = tmp_path / "ledger.csv"
    path.write_bytes(study.csv_bytes(rows))
    data = read_scores(path, n=1)
    assert data["truth"].shape == (1, 8, 4)
    assert np.isnan(data["rare_within"][0, ::2]).all()
    with pytest.raises(ValueError, match="pairing"):
        path.write_bytes(study.csv_bytes(rows[::-1]))
        read_scores(path, n=1)
    with pytest.raises(ValueError, match="Incomplete"):
        path.write_bytes(study.csv_bytes(rows[:-1]))
        read_scores(path, n=1)
    epoch = study.seed_for(1)
    order = study.training_order(epoch)
    changed = weights["010_ids"].copy()
    changed[1, [24, 25]] = changed[1, [25, 24]]
    with pytest.raises(ValueError, match="Static"):
        study.histories({**weights, "010_ids": changed}, "010", order)
    changed[1, 24] = changed[1, 25]
    with pytest.raises(ValueError, match="saved orders"):
        study.histories({**weights, "010_ids": changed}, "010", order)

    # Recount a complete-time and an observed score explicitly, without the block algorithm.
    test = make_pool("target_test", epoch, "111")
    pred = study.features(weights, test.x, "pca") @ weights["111_coef"][2]
    assert rows[-2]["truth"] == concordance(test.truth, np.ones(2000, bool), pred)
    assert rows[-2]["observed"] == concordance(test.time, test.event, pred)


def test_paired_effects_cancel_shared_variation_and_adjust_across_all_eleven():
    base = np.array([0.075, 0.001, -0.1, 0.005, 0.006])
    ns = np.arange(5) * 0.002
    delta = np.stack([base + int(k[0]) * ns - int(k[1]) * 0.003 for k in study.SCENARIOS], axis=1)
    results = family(delta)
    assert len(results) == 11
    assert results["noise"]["mean"] == pytest.approx(ns.mean())
    assert results["noise"]["sd"] == pytest.approx(ns.std(ddof=1))
    assert results["rare"]["mean"] == pytest.approx(0)
    assert results["selective"]["mean"] == pytest.approx(-0.003)
    assert results["selective"]["sd"] < 1e-15
    assert results["selective"]["verdict"] == "below"
    lower = base.mean() - student.ppf(1 - 0.025 / 11, 4) * base.std(ddof=1) / np.sqrt(5)
    assert results["000"]["low"] == pytest.approx(lower)
    assert verdict(0.005, 0.006, 0.005) == verdict(0.002, 0.005, 0.005) == "unclear"
    assert verdict(0.0051, 0.006, 0.005) == "above"
    assert verdict(0.002, 0.0049, 0.005) == "below"
    with pytest.raises(ValueError):
        family(delta[:, :-1])
    delta[0, 0] = np.nan
    with pytest.raises(ValueError):
        family(delta)


def test_summary_uses_adaptive_minus_static_and_counts_informative_misses():
    arrays = {
        k: np.zeros((3, 8, 4))
        for k in (
            "truth",
            "observed",
            "events",
            "failed",
            "rare_pool",
            "rare_test",
            "rare_paid",
            "rare_within",
            "common_within",
            "cross",
            "observed_pairs",
            "overlap_static",
            "fallback",
        )
    }
    arrays["truth"][:, :, :] = [0.5, 0.6, 0.57, 0.65]
    arrays["rare_pool"][:, 1, :] = np.array([0, 3, 1])[:, None]
    arrays["rare_paid"][1, 1, 2] = 1
    arrays["rare_test"][:, 1, :] = 100
    summary = summarize(arrays)
    assert summary["family"]["001"]["mean"] == pytest.approx(-0.03)
    case = summary["conditions"]["001"]
    assert case["rare_absent"] == 1
    assert case["means"]["proposed"]["rare_missed"] == 1
    assert case["difference"]["truth"]["losses"] == 3
    assert case["rare_pairs"] == 4950
    assert case["cross_pairs"] == 190000


def test_supplementary_control_uses_a_separate_censoring_stream():
    seed = 245
    pool = study.make_pool("target_train", seed, "000")
    times = clocks(seed, pool)
    z = np.random.default_rng([seed, 2, 20]).normal(size=62)
    np.testing.assert_array_equal(times["base"], pool.censor)
    np.testing.assert_allclose(times["independent"], pool.censor / (1 + np.exp(1.6 * z)))
    np.testing.assert_array_equal(
        times["selective"], study.make_pool("target_train", seed, "010").censor
    )
    assert not np.array_equal(times["independent"], times["selective"])
    for name in ("independent", "selective"):
        assert np.all(times[name] < times["base"])
    assert study.seed_for(800) < 971701
    assert study.inputs()
    with pytest.raises(ValueError):
        study.seed_for(801)
