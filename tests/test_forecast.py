"""Independent checks of simulator probabilities and separation of the two stages."""

import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import expit

from oncopredict import forecast as study
from oncopredict.acquisition import Vault
from oncopredict.forecast_analysis import sequence_check
from oncopredict.forecast_oracle import (
    conditional_rates,
    feature_probabilities,
    latent_probabilities,
    normal_rule,
    posterior,
)
from oncopredict.forecast_policy import diagnostic_select
from oncopredict.survival import concordance


def test_competing_clocks_and_marginal_independent_shortening():
    f = np.array([[0, 0, 0, 0], [1.2, -0.35, 0.4, 1.5], [-1.8, 1.1, 0.05, 1.7]])
    p = conditional_rates(f)
    for i, (a, b, c, d) in enumerate(f):
        rate = math.exp(0.7 * a - 0.4 * b + 0.8 * math.tanh(c) * math.tanh(d))
        assert p["base"][i] == pytest.approx(rate / (rate + 1 / 0.45))
        assert p["selective"][i] == pytest.approx(rate / (rate + (1 + math.exp(1.6 * a)) / 0.45))

        def integrand(z, rate=rate):
            return (
                math.exp(-z * z / 2)
                / math.sqrt(2 * math.pi)
                * rate
                / (rate + (1 + math.exp(1.6 * z)) / 0.45)
            )

        expected, _ = quad(integrand, -10, 10, epsabs=1e-13)
        assert p["independent"][i] == pytest.approx(expected, abs=2e-8)
    assert np.all(p["independent"] < p["base"])
    with pytest.raises(ValueError):
        conditional_rates(np.zeros((3, 8)))


def test_gaussian_conditioning_recovers_analytic_block_posterior():
    p = np.repeat(np.eye(8), 8, axis=0) / np.sqrt(8)
    rng = np.random.default_rng(15)
    params = {
        "components": p,
        "pca_sd": rng.uniform(0.8, 3, 8),
        "pca_mean": rng.normal(size=8),
        "center": rng.normal(size=64),
    }
    x = rng.normal(size=(9, 64))
    z = study.features(params, x, "pca")
    m, cov = posterior(z, params)
    np.testing.assert_allclose(m, 0.7 * x.reshape(9, 8, 8).sum(axis=2)[:, :4] / (0.51 + 8 * 0.49))
    np.testing.assert_allclose(cov, np.eye(4) * 0.51 / (0.51 + 8 * 0.49))
    nodes, w = normal_rule(7)
    assert np.isclose(w.sum(), 1) and np.isclose(w @ (nodes**2), 1)
    with pytest.raises(ValueError):
        posterior(z, dict(params, components=2 * p))


def test_feature_control_against_independent_normal_sampling():
    seed = 38198
    params, _ = study.representation(seed, False)
    x, _ = study.observations("target_train", seed)
    z = study.features(params, x[:3], "pca")
    probs = feature_probabilities(z, params)
    direct = feature_probabilities(z, params, 11, 128)
    m, cov = posterior(z, params)
    rng = np.random.default_rng(14)
    for j in range(len(z)):
        a, b, c, d = rng.multivariate_normal(m[j], cov, size=85000).T
        logit = 0.7 * a - 0.4 * b + 0.8 * np.tanh(c) * np.tanh(d) + np.log(0.45)
        for key, v in (
            ("base", 0),
            ("independent", np.logaddexp(0, 1.6 * rng.standard_normal(len(a)))),
            ("selective", np.logaddexp(0, 1.6 * a)),
        ):
            sample = expit(logit - v)
            assert abs(probs[key][j] - sample.mean()) < 5 * sample.std() / np.sqrt(len(sample))
            assert abs(probs[key][j] - direct[key][j]) < 2e-5


def test_latent_control_uses_only_training_factors(monkeypatch):
    calls = []
    original = np.random.default_rng

    def watch(seed):
        calls.append(seed)
        return original(seed)

    monkeypatch.setattr(np.random, "default_rng", watch)
    values = latent_probabilities(457)
    assert calls == [[457, 2, 0]]
    assert all(len(p) == 62 for p in values.values())


def test_oracle_interface_does_not_reveal_unpaid_flags_and_rejects_actual_flags():
    seed = 3141
    x, labels = study.observations("target_train", seed)
    t, d = labels["selective"]
    perm = study.training_order(seed)
    q = latent_probabilities(seed)["selective"]
    ids, logs = diagnostic_select(x[:, :8], Vault(t, d), perm, 30, q)
    hidden = np.ones(62, bool)
    hidden[ids[:-1]] = False
    other = Vault(np.where(hidden, 5 + t, t), hidden ^ d)
    result, log = diagnostic_select(x[:, :8], other, perm, 30, q)
    np.testing.assert_array_equal(ids, result)
    assert logs == log
    for bad in (d.astype(float), q[:-1], np.full(62, np.nan)):
        v = Vault(t, d)
        with pytest.raises(ValueError):
            diagnostic_select(x[:, :8], v, perm, 30, bad)
        assert not v.paid


def test_pilot_never_reads_oracle_or_test_inputs_while_selecting(monkeypatch):
    def forbidden(*args, **kwargs):
        pytest.fail("Unexpected simulator or test feed")

    original = study.observations

    def training_only(split, seed):
        assert split == "target_train"
        return original(split, seed)

    with monkeypatch.context() as patch:
        for k in (
            "feature_probabilities",
            "latent_probabilities",
            "diagnostic_select",
            "complete_test",
        ):
            patch.setattr(study, k, forbidden)
        patch.setattr(study, "observations", training_only)
        params, _ = study.fit_rep("pilot", 1)
    assert all("latent" not in k and "oracle" not in k for k in params)
    rows, trace = study.evaluate("pilot", 1, params, verify=True)
    assert len(rows) == 12 and len(trace) == 75
    seed = study.seed_for("pilot", 1)
    assert all(rows[i]["initial_brier"] == rows[i + 2]["initial_brier"] for i in (1, 5, 9))
    assert all(trace[i]["alpha"] == 0 for i in (0, 25, 50))
    x, labels = original("target_test", seed)
    truth, _ = study.complete_test(seed)
    preds = study.features(params, x, "pca") @ params["selective_coef"][3]
    assert rows[-1]["truth"] == concordance(truth, np.ones(2000, bool), preds)
    assert rows[-1]["observed"] == concordance(*labels["selective"], preds)
    params["base_ids"][3, 19] = params["base_ids"][3, 18]
    with pytest.raises(ValueError, match="orders"):
        study.histories("pilot", params, "base", study.training_order(seed))


def test_seed_separation_and_adjusted_decisions():
    assert study.inputs()
    assert study.seed_for("oracle", 800) < study.seed_for("pilot", 1)
    with pytest.raises(ValueError):
        study.seed_for("pilot", 201)
    with pytest.raises(ValueError):
        study.seed_for("validation", 1)
    for stage, critical in (("oracle", 2.7804792601100368), ("pilot", 1.9719565442517535)):
        plan = study.PLAN[stage]
        rows = [
            {
                "rep": i,
                "seed": study.seed_for(stage, i),
                "condition": key,
                "policy": p,
                "truth": 0.5 + (i % 2) * 0.02 * (p in ("oracle", "blend")),
                "observed": 0.5,
            }
            for i in range(1, plan["draws"] + 1)
            for key in study.CASES
            for p in plan["policies"]
        ]
        result = study.paired_contrasts(stage, rows)
        assert len(result) == 9
        assert result[0]["mean"] == pytest.approx(0.01)
        assert result[0]["verdict"] == "positive"
        assert (result[0]["high"] - 0.01) / result[0]["se"] == pytest.approx(critical)
        with pytest.raises(ValueError):
            study.paired_contrasts(stage, rows[::-1])


def test_logged_trajectory_bound_and_future_data_guard():
    rng = np.random.default_rng(4814)
    p, r = rng.uniform(size=(2, 40, 25))
    y = rng.integers(0, 2, size=p.shape)
    # Include a path with no disagreement and two with optimum at the boundaries.
    r[0] = p[0]
    p[1:3] = 0.2
    r[1:3] = 0.8
    y[1] = 0
    y[2] = 1
    d = r - p
    a = np.zeros_like(p)
    for j in range(1, 25):
        slope = (d[:, :j] * (y[:, :j] - p[:, :j])).sum(axis=1)
        a[:, j] = np.clip(slope / (1 + (d[:, :j] ** 2).sum(axis=1)), 0, 1)
    q = (1 - a) * p + a * r
    checks = sequence_check(p, r, a, q, y)
    assert 0 <= checks["mean_excess"] <= checks["mean_bound"] <= math.log(26)
    assert a[1, -1] == 0 and a[2, -1] == 1
    a[:, 0] = a[:, 1]
    with pytest.raises(ValueError, match="future evidence"):
        sequence_check(p, r, a, (1 - a) * p + a * r, y)
