"""Synthetic-only checks of optimization, source isolation and paired summaries."""

from xml.etree import ElementTree

import numpy as np
import pytest

from oncopredict import transfer
from oncopredict.survival import concordance, fit
from oncopredict.transfer_analysis import paired, summarize
from oncopredict.transfer_net import cox_loss, initialize, objective, predict, ridge, train
from oncopredict.transfer_report import plot


def make_split(seed, n):
    rng = np.random.default_rng(seed)
    x = rng.normal(size=(n, 64))
    time = rng.exponential(size=n) * np.exp(-0.6 * x[:, 0])
    followup = rng.exponential(size=n)
    return x, np.minimum(time, followup), time <= followup


def test_train_has_correct_first_step_and_does_not_change_initialization():
    data = make_split(901, 62)
    weights = initialize(501)
    copy = tuple(p.copy() for p in weights)
    _, grad = objective(weights, *data, 0.01)
    trained, step, history = train(weights, data, steps=1, lr=0.002, l2=0.01)
    assert history == [] and step == 1
    for p, starting, g, updated in zip(weights, copy, grad, trained, strict=True):
        np.testing.assert_array_equal(p, starting)
        expected = p - 0.002 * g / (abs(g) + 1e-8)
        np.testing.assert_allclose(updated, expected, rtol=0, atol=1e-15)


def test_validation_reloads_the_best_step():
    source = make_split(513, 100)
    x, t, d = source
    valid = (-x, t, d)
    init = initialize(741)
    best, k, history = train(init, source, steps=28, lr=0.01, l2=0.001, valid=valid)
    assert k == 1 + np.argmin(history) and k < 28
    direct, _, _ = train(init, source, steps=k, lr=0.01, l2=0.001)
    for a, b in zip(direct, best, strict=True):
        np.testing.assert_array_equal(a, b)
    assert cox_loss(predict(best, -x), t, d)[0] == pytest.approx(min(history))


def test_no_source_or_target_contamination():
    source = make_split(503, 120)
    valid = make_split(504, 100)
    target = make_split(505, 62)
    baseline, step, trace = transfer.train_models(source, valid, target, 636)
    new_source, _, _ = transfer.train_models(make_split(506, 120), valid, target, 636)
    new_target, k, validation = transfer.train_models(source, valid, make_split(507, 62), 636)
    assert step == k and trace == validation
    for key, weights in baseline.items():
        if key.startswith("scratch_") or key == "ridge_target":
            np.testing.assert_array_equal(weights, new_source[key])
        if key.startswith("source_only_") or key == "ridge_source":
            np.testing.assert_array_equal(weights, new_target[key])
    assert not np.array_equal(new_target["pretrained_0"], baseline["pretrained_0"])
    assert not np.array_equal(new_source["pretrained_0"], baseline["pretrained_0"])


def test_saved_weights_precede_holdout_and_recreate_scores(tmp_path, monkeypatch):
    monkeypatch.setattr(transfer, "OUT", tmp_path)
    (tmp_path / "checkpoints").mkdir()
    path = transfer.checkpoint(1, "linear")
    data = {
        key: make_split(i + 50, n)
        for i, (key, n) in enumerate(
            {
                "source_train": 110,
                "source_valid": 97,
                "target_train": 62,
                "target_test": 120,
            }.items()
        )
    }
    reads = []

    def load(rep, world, split):
        assert rep == 1 and world == "linear"
        if split == "target_test":
            assert path.is_file()
        reads.append(split)
        return data[split]

    monkeypatch.setattr(transfer, "split_data", load)
    row, meta = transfer.run_one((1, "linear"))
    assert reads == list(data)
    assert transfer.digest(path) == meta["sha256"]
    x, t, d = data["target_test"]
    frozen = transfer.read_weights(path)
    for name, s in zip(transfer.ARMS, transfer.scores(frozen, x), strict=True):
        assert row[name] == pytest.approx(concordance(t, d, s), abs=1e-14)
    np.savez(path, ridge_target=frozen["ridge_target"])
    with pytest.raises(ValueError, match="trained weights"):
        transfer.read_weights(path)


def test_efficient_linear_fit_matches_earlier_risk_set_implementation():
    data = make_split(8333, 86)
    reference = fit(*data, ridge=1.0)
    assert not reference.reason
    np.testing.assert_allclose(ridge(data, 1.0), reference.beta, rtol=0, atol=2e-7)


def test_whole_experiments_are_paired_and_default_is_excluded():
    a = paired([-1.0, 0.0, 1.0])
    assert a["mean"] == 0 and a["sd"] == 1 and a["se"] == pytest.approx(1 / np.sqrt(3))
    assert a["wins"] == a["losses"] == a["ties"] == 1
    with pytest.raises(ValueError, match="paired"):
        paired([1.0])
    rows = []
    for i in range(101):
        values = {p: 0.5 for p in transfer.ARMS}
        values["pretrained"] = 0 if not i else 0.625
        rows.append(
            {
                "rep": i,
                "world": "nonlinear",
                "target_events": 21,
                "source_step": 3,
                **values,
                "training": values.copy(),
            }
        )
    assert summarize(rows)["primary"]["interval"] == [0.125, 0.125]
    svg = ElementTree.fromstring(plot(rows))
    assert len(svg.findall(".//{*}circle")) == 100 * len(transfer.ARMS)
    with pytest.raises(ValueError, match="pairing"):
        summarize(rows[1:])
