"""Step 13 study design, accounting, forecast targets and exact interaction allocation."""

from itertools import permutations

import numpy as np
import pytest
from scipy.special import ndtr

from oncopredict import ablation as study
from oncopredict.ablation_analysis import attribution, family, load_table, summarize
from oncopredict.active_policy import fit_clock
from oncopredict.adaptivity_followup import clocks
from oncopredict.survival import concordance


def test_exact_decomposition_shares_interactions():
    bits = np.array([[int(b) for b in f"{j:04b}"] for j in range(16)])
    a, b, c, d = bits.T
    x = 0.5 + 0.05 * a - 0.03 * b + 0.04 * a * b + 0.08 * a * b * c * d
    result = attribution(np.stack((x, np.full(16, 0.5))))
    for key, value in zip(study.FACTORS, (0.09, 0.01, 0.02, 0.02), strict=True):
        np.testing.assert_allclose(result[key], [value, 0])
    np.testing.assert_allclose(result["total"], [0.14, 0])
    rng = np.random.default_rng(3297)
    x = rng.random((7, 16))
    path_gains = np.zeros((7, 4))
    for path in permutations(range(4)):
        mask = 0
        for j in path:
            next_mask = mask + (8 >> j)
            path_gains[:, j] += (x[:, next_mask] - x[:, mask]) / 24
            mask = next_mask
    result = attribution(x)
    np.testing.assert_allclose(path_gains, np.column_stack([result[k] for k in study.FACTORS]))
    with pytest.raises(ValueError):
        attribution(x[:, :-1])
    x[2, 3] = np.nan
    with pytest.raises(ValueError):
        attribution(x)


def test_family_uses_draw_level_contrasts_and_fifteen_adjusted_limits():
    x = np.zeros((800, 3, 16))
    x[:, 0, 8:] = np.linspace(0, 0.1, len(x))[:, None]
    x[:, 1] = 0.7 - x[:, 0]
    result = family(x)
    assert len(result) == 15
    assert result[0]["mean"] == pytest.approx(0.05)
    assert (result[0]["high"] - 0.05) / result[0]["se"] == pytest.approx(2.94405479946)
    assert result[1]["verdict"] == "positive"
    assert result[6]["verdict"] == "negative"
    assert result[10]["verdict"] == "unclear"
    with pytest.raises(ValueError):
        family(x[:, :-1])


def test_matched_clocks_and_test_log_rates():
    seed = 76187
    train = study.make_pool("target_train", seed, "000")
    x, labels = study.observations("target_train", seed)
    np.testing.assert_array_equal(x, train.x)
    for key, censor in clocks(seed, train).items():
        y, event = labels[key]
        np.testing.assert_array_equal(y, np.minimum(train.truth, censor))
        np.testing.assert_array_equal(event, train.truth <= censor)
    t, eta = study.complete_test(seed)
    np.testing.assert_array_equal(t, study.make_pool("target_test", seed, "000").truth)
    rng = np.random.default_rng([seed, 3, 4])
    np.testing.assert_allclose(t * np.exp(eta), rng.exponential(size=2000))


def test_diagnostic_brier_formulas_and_separation_of_targets():
    rng = np.random.default_rng(6029)
    x, z = rng.normal(size=(13, 8)), rng.normal(size=(12, 8))
    t, d = rng.exponential(size=13), rng.random(13) < 0.35
    eta, events = rng.normal(size=12), rng.random(12) < 0.4
    data = study.diagnostics(x, t, d, z, events, eta)
    b, h = fit_clock(np.column_stack([np.ones(13), x]), t, d)
    g, _ = fit_clock(np.column_stack([np.ones(13), x]), t, ~d)
    probabilities = [1 / (1 + np.exp(np.dot(np.r_[1, r], g - b))) for r in z]
    assert data["event_brier"] == pytest.approx(np.mean((events - np.array(probabilities)) ** 2))
    errors = []
    for i in range(0, len(z), 2):
        diff = np.r_[0, z[i] - z[i + 1]]
        p = ndtr((diff @ b) / np.sqrt(diff @ np.linalg.solve(h, diff)))
        errors.append((p - float(eta[i] > eta[i + 1])) ** 2)
    assert data["pair_brier"] == pytest.approx(np.mean(errors))
    changed = study.diagnostics(x, t, d, z, ~events, -eta)
    assert changed["forecast_mean"] == data["forecast_mean"]
    assert changed["pair_brier"] != data["pair_brier"]
    assert study.brier([0.5, 0.5], [0, 1]) == 0.25
    with pytest.raises(ValueError):
        study.brier([0.1, 1.1], [0, 1])


def test_freeze_before_test_and_verify_ledger(monkeypatch, tmp_path):
    reads = []
    original = study.observations

    def only_training(split, seed):
        assert split == "target_train"
        reads.append(split)
        return original(split, seed)

    monkeypatch.setattr(study, "observations", only_training)
    params, _ = study.fit_rep(1)
    assert reads == ["target_train"]
    monkeypatch.setattr(study, "observations", original)
    results, diagnostics = study.evaluate(1, params, verify=True)
    assert len(results) == 63 and len(diagnostics) == 9
    seed = study.seed_for(1)
    z, test = original("target_test", seed)
    score = study.features(params, z, "pca") @ params["selective_coef"][15]
    time, _ = study.complete_test(seed)
    adaptive = results[42 + 15]
    assert adaptive["truth"] == concordance(time, np.ones(2000, bool), score)
    assert adaptive["observed"] == concordance(*test["selective"], score)
    path = tmp_path / "ledger.csv"
    path.write_bytes(study.csv_bytes(results))
    table = load_table(path, n=1)
    assert table["truth"].shape == (1, 3, 21)
    assert table["overlap_static"][0, 0, 0] == 25
    path.write_bytes(study.csv_bytes(results[:-1]))
    with pytest.raises(ValueError, match="pairing"):
        load_table(path, n=1)
    path.write_bytes(study.csv_bytes(diagnostics))
    checks = load_table(path, n=1, diagnostic=True)
    data = summarize(
        *[{k: np.repeat(v, 2, axis=0) for k, v in part.items()} for part in (table, checks)]
    )
    changes = data["conditions"]["selective"]["changes"]
    assert changes["candidate"]["mean"] == pytest.approx(
        results[42 + 7]["truth"] - adaptive["truth"]
    )
    diagnostics[0]["pooled_brier"] += 0.01
    path.write_bytes(study.csv_bytes(diagnostics))
    with pytest.raises(ValueError, match="auxiliary"):
        load_table(path, n=1, diagnostic=True)
    params["base_ids"][0, 18] = params["base_ids"][0, 17]
    with pytest.raises(ValueError, match="histories"):
        study.histories(params, "base", study.training_order(seed))


def test_all_censored_retained_and_configuration():
    rng = np.random.default_rng(1840)
    fit = study.acquire(
        rng.normal(size=(62, 8)),
        rng.exponential(size=62),
        np.zeros(62, bool),
        rng.permutation(62),
        [],
    )
    assert fit["failed"].all() and not fit["coef"].any()
    assert fit["ids"].shape == (20, 38)
    assert study.inputs()
    assert study.seed_for(1) == 981701 and study.seed_for(800) == 982500
    with pytest.raises(ValueError):
        study.seed_for(801)
