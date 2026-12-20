"""Study and numerical checks using a rehearsal seed or constructed scores only."""

import numpy as np
import pytest

from oncopredict import hybrid as study
from oncopredict import hybrid_net as net
from oncopredict import hybrid_stats as stats
from oncopredict import hybrid_verify as verify
from oncopredict import ranking, ranking_rank
from oncopredict.survival import concordance

SEED = 618
PLAN = stats.PLAN["network"]


@pytest.fixture(scope="module")
def fit():
    with pytest.MonkeyPatch.context() as patch:
        original = study.pool_for
        calls = []

        def train_only(split, seed, *cell):
            assert split == "target_train" and seed == SEED
            calls.append(cell)
            return original(split, seed, *cell)

        patch.setattr(study, "pool_for", train_only)
        patch.setattr(study, "seed_for", lambda *args: SEED)
        weights, _ = study.fit_rep(stats.EVAL, 1)
        assert calls == list(stats.CELLS)
        verify.check_training(weights, SEED, stats.EVAL)
        patch.setattr(study, "pool_for", original)
        return weights, study.evaluate(stats.EVAL, 1, weights)


def test_previous_model_parity(fit, monkeypatch):
    weights, _ = fit
    monkeypatch.setattr(ranking, "seed_for", lambda rep: SEED)
    old, _ = ranking.fit_rep(1)
    indices = [0, 1, 2, 4, 7, 10, 12]
    np.testing.assert_array_equal(weights["paths"], old["paths"][:, 1])
    np.testing.assert_array_equal(weights["beta"], old["beta"][:, indices][:, :, [0, 2]])
    np.testing.assert_allclose(weights["original"], old["nets"][1][:, indices], atol=1e-12, rtol=0)


@pytest.mark.parametrize("k", range(7))
def test_ignore_every_later_outcome_and_other_fits(fit, k):
    weights, _ = fit
    train = study.pool_for("target_train", SEED, *study.CELLS[0])
    x = study.features(weights, train.x, "pca")
    ids = list(study.paid_sets(weights["paths"][0], stats.BUDGETS))[k]
    hidden = np.ones(62, bool)
    hidden[ids] = False
    support, beta, data = study.fit_linear_heads(
        x, np.where(hidden, 111.0, train.time), train.event ^ hidden, ids, []
    )
    assert tuple(weights["counts"][0, k, :4]) == support
    np.testing.assert_array_equal(beta, weights["beta"][0, k])
    if data is None:
        assert all(not weights[name][0, k].any() for name in net.SIZES)
        return
    alone, eligible, epochs = net.fit_networks([data], beta[:1], SEED, PLAN)
    assert (eligible[0], epochs[0]) == tuple(weights["counts"][0, k, 4:])
    for key in alone:
        np.testing.assert_allclose(alone[key][0], weights[key][0, k], rtol=0, atol=1e-11)


def test_learning_always_uses_paid_subsets(fit):
    weights, rows = fit
    train = study.pool_for("target_train", SEED, *study.CELLS[0])
    ids = np.sort(weights["paths"][0, :38])
    x = study.features(weights, train.x, "pca")[ids]
    t, d = train.time[ids], train.event[ids]
    (xt, tt, dt), (xv, pair) = net.split((x, t, d), SEED, PLAN)
    assert len(xt) == 28 and len(xv) == 10 and len(pair[0])
    assert len(set(map(tuple, xt)) | set(map(tuple, xv))) == 38
    losses = []
    for steps in range(8, 49, 8):
        theta = ranking_rank.train_networks(
            [(xt, tt, dt)], ranking_rank.init(SEED), steps=steps, lr=0.02, penalty=0.02
        )[1, 0]
        losses.append(ranking_rank.pair_loss(ranking_rank.predict(theta, xv), pair)[0])
    best = 0
    for i in range(1, 6):
        if losses[i] < losses[best]:
            best = i
        if i - best >= 2:
            break
    chosen = (best + 1) * 8
    assert rows[stats.B]["eligible"] == 1 and rows[stats.B]["epochs"] == chosen
    expected = ranking_rank.train_networks(
        [(x, t, d)], ranking_rank.init(SEED), steps=chosen, lr=0.02, penalty=0.02
    )[1, 0]
    np.testing.assert_allclose(weights["early"][0, stats.B], expected, rtol=0, atol=1e-11)


def test_patience_ignores_ties_and_late_improvement():
    assert net.checkpoint([4, 2, 2, 3, 1, 0], 2) == 1
    assert net.checkpoint([4, 2, 3, 1, 1, 1], 2) == 3
    assert net.checkpoint([4, 4, 4, 0, 0, 0], 2) == 0


def test_validation_needs_a_comparable_pair():
    x = np.eye(8)
    t = np.arange(1.0, 9.0)
    d = np.ones(8, bool)
    holdout = np.random.default_rng([SEED, 193, 8]).permutation(8)[:2]
    d[holdout] = False
    assert net.split((x, t, d), SEED, PLAN) is None
    ok, epochs = net.early_choices([(x, t, d)], SEED, PLAN)
    assert not ok[0] and epochs[0] == 48
    weights, ok, epochs = net.fit_networks([], np.empty((0, 8)), SEED, PLAN)
    assert not len(ok) and not len(epochs) and all(not v.size for v in weights.values())


def test_ensemble_and_residual_are_scored_on_test_profiles(fit):
    weights, rows = fit
    test = study.pool_for("target_test", SEED, *study.CELLS[0])
    x = study.features(weights, test.x, "pca")
    k = stats.B
    pred = study.risk_scores(weights, 0, x).reshape(7, 11, len(x))[k]
    votes = [ranking_rank.predict(weights[m][0, k], x) for m in ("strong", "member1", "member2")]
    assert not np.allclose(votes[0], votes[1])
    assert not np.allclose(votes[2], votes[1])
    offset = x @ weights["beta"][0, k, 0]
    v = weights["residual"][0, k]
    h = np.tanh(x @ v[:32].reshape(8, 4) + v[32:36])
    skip = offset + np.tanh(h @ v[36:52].reshape(4, 4) + v[52:56]) @ v[-4:]
    for name, score in (
        ("residual", skip),
        ("ensemble", np.mean(votes, axis=0)),
        ("dropout", ranking_rank.predict(weights["dropout"][0, k], x)),
    ):
        np.testing.assert_allclose(pred[stats.MODELS.index(name)], score, atol=1e-12, rtol=0)
        assert rows[k][name] == concordance(test.truth, np.ones(len(x), bool), score)
        assert rows[k]["observed_" + name] == concordance(test.time, test.event, score)


def test_reject_corrupted_training_records(fit):
    params, _ = fit
    corrupt = params | {"counts": params["counts"].copy()}
    corrupt["counts"][0, 4, 5] = 7
    with pytest.raises(ValueError, match="stopping point"):
        verify.check_training(corrupt, SEED, stats.EVAL)
    corrupt = params | {"beta": params["beta"].copy()}
    corrupt["beta"][0, 4, 1, 2] += 0.1
    with pytest.raises(ValueError, match="ranking coefficients"):
        verify.check_training(corrupt, SEED, stats.EVAL)
