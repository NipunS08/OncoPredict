"""Synthetic-only isolation, optimization, checkpoint and paired-design checks."""

from types import SimpleNamespace

import numpy as np
import pytest

from oncopredict import pretraining as study
from oncopredict.acquisition import Vault
from oncopredict.pretraining_analysis import summarize
from oncopredict.pretraining_net import draw_mask, encode, initialize_auto, pretrain, reconstruct
from oncopredict.survival import concordance, fit
from oncopredict.synthetic import generate
from oncopredict.transfer_net import initialize


def test_feature_generation_has_no_label_dependency(monkeypatch):
    def forbidden(*a, **kw):
        raise AssertionError("outcome generator called for source features")

    monkeypatch.setattr(study, "generate", forbidden)
    for split in ("source_train", "source_valid"):
        seed = 833135
        observed = study.source_features(split, seed)
        reference, _ = generate(split, seed)
        np.testing.assert_array_equal(observed, reference.round(7))
    with pytest.raises(ValueError):
        study.source_features("target_test", seed)


def test_mask_and_reconstruction_replay():
    rng = np.random.default_rng(4001)
    mask = draw_mask(rng, 72)
    assert (mask.sum(axis=1) == 16).all() and len(np.unique(mask, axis=0)) == 72
    x = rng.normal(size=(192, 64))
    val = rng.normal(size=(45, 64))
    args = {"epochs": 4, "batch": 32, "lr": 0.002, "l2": 0.0001}
    a, h = pretrain(x, val, 11, **args)
    b, k = pretrain(x, val, 11, **args)
    assert k == h and 1 <= k["best_epoch"] <= args["epochs"]
    for u, v in zip(a, b, strict=True):
        np.testing.assert_array_equal(u, v)
    fixed = draw_mask(np.random.default_rng([11, 173]), len(val))
    err = reconstruct(a, val, fixed) - val
    assert min(h["epochs"]) == pytest.approx((err[fixed] ** 2).mean())


def test_preprocessing_and_fixed_random_encoder():
    rng = np.random.default_rng(1400)
    x = rng.normal(size=(500, 64))
    valid = rng.normal(size=(150, 64))
    weights, _ = study.learn_features(x, valid, 221)
    z = study.representations(weights, x)
    for v in z.values():
        assert v.shape == (500, 8)
        np.testing.assert_allclose(v.mean(axis=0), 0, atol=1e-12)
        np.testing.assert_allclose(v.std(axis=0), 1, atol=1e-12)
    np.testing.assert_allclose(z["pca"].T @ z["pca"] / len(x), np.eye(8), atol=1e-12)
    random = encode(initialize_auto(221), x)
    np.testing.assert_allclose(
        z["random_encoder"], (random - random.mean(0)) / random.std(0), atol=1e-12
    )
    # A held-out profile must have the same representation alone or inside another batch.
    held = study.representations(weights, valid[:1])
    for key, batch in study.representations(weights, valid).items():
        np.testing.assert_allclose(held[key], batch[:1], atol=1e-12)


def test_only_paid_records_affect_target_fit():
    x, labels = generate("target_train", 82210)
    z = {p: x[:, j : j + 8] for j, p in enumerate(study.REPS)}
    order = study.training_order(241)
    t, d = labels["linear"]
    changed_t, changed_d = t.copy(), d.copy()
    hidden = order[38:]
    changed_t[hidden] *= 2
    changed_d[hidden] = ~changed_d[hidden]

    def replay(time, event):
        vault = Vault(time, event)
        result = study.target_fits(x, z, vault, order, initialize(531))
        assert vault.paid == order.tolist()
        return result

    a, log = replay(t, d)
    b, other = replay(changed_t, changed_d)
    assert log[:5] == other[:5]
    assert [q["paid"] for q in log] == [4, 7, 13, 25, 38, 50, 62]
    assert not np.array_equal(a["100_ridge"], b["100_ridge"])
    assert "60_ridge" in a
    for key in a:
        if int(key.split("_")[0]) <= 60:
            np.testing.assert_array_equal(a[key], b[key])


def test_no_support_keeps_ties_and_pretrained_model():
    x, _ = generate("target_train", 2530)
    t = np.arange(1, 63, dtype=float)
    d = np.zeros(62, bool)
    params = initialize(20)
    w, log = study.target_fits(x, {}, Vault(t, d), np.arange(62), params)
    assert not w and not any(r["supported"] for r in log)
    model = {"linear_ridge_source": np.ones(64)}
    model.update({f"linear_source_only_{j}": p for j, p in enumerate(params)})
    a = study.scores(model, x, "linear", 10)
    assert all(not a[k].any() for k in study.ARMS[:5])
    np.testing.assert_array_equal(a["supervised"], a["source_only"])
    assert not study.supported(t, t <= 2)
    assert study.supported(t, t <= 3)
    assert not study.supported(np.ones(62), t <= 4)


def test_identical_ridge_objective_after_optimizer_retry(monkeypatch):
    x, labels = generate("target_train", 63631)
    x = x[:, :8]
    t, d = labels["linear"]
    expected = fit(x, t, d)
    original = study.minimize
    history = []

    def retry(loss, x0, **kwargs):
        if kwargs["method"] == "L-BFGS-B":
            return SimpleNamespace(success=False, jac=np.ones(8))
        return original(loss, x0, **kwargs)

    monkeypatch.setattr(study, "minimize", retry)
    beta = study.head(x, t, d, history)
    assert history == [{"rows": 62, "columns": 8, "max_gradient": 1.0}]
    np.testing.assert_allclose(beta, expected.beta, atol=5e-7)
    assert concordance(t, d, x @ beta) == concordance(t, d, expected.predict(x))


def test_primary_excludes_prior_draw_and_curve_is_normalized():
    rows = []
    for i in range(101):
        for b in study.BUDGETS:
            a = {p: 0.5 for p in study.ARMS}
            a["masked"] = 0.5 + b / 250 if i else 0
            rows.append({"budget": b, "rep": i, "events": 5, "supported": 1, **a})
    result = summarize(rows)
    assert result["primary"]["mean"] == pytest.approx(0.4)
    assert result["area"]["mean"] == pytest.approx(0.24)
    with pytest.raises(ValueError, match="budget"):
        summarize(rows[:-1])
