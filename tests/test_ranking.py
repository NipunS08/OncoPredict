"""Hold evaluation seeds out of tests for the matched-objective study."""

import numpy as np
import pytest

from oncopredict import ranking as study
from oncopredict import ranking_analysis as analysis
from oncopredict import ranking_stats as stats
from oncopredict.survival import concordance

SEED = 618


def test_known_design():
    assert "docs/ranking_protocol.md" in study.inputs()
    assert (stats.seed_for(1), stats.seed_for(400)) == (1021701, 1022100)
    assert not stats.PLAN["external_scoring"]
    assert stats.CRIT == pytest.approx(2.8537757793824468, abs=1e-12)
    for bad in (False, 0, 401):
        with pytest.raises(ValueError):
            stats.seed_for(bad)


@pytest.fixture(scope="module")
def example():
    with pytest.MonkeyPatch.context() as patch:
        original = study.pool_for
        calls = []

        def train_only(split, seed, *cell):
            assert split == "target_train"
            calls.append(cell)
            return original(split, seed, *cell)

        patch.setattr(study, "seed_for", lambda rep: SEED)
        patch.setattr(study, "pool_for", train_only)
        weights, _ = study.fit_rep(1)
        assert calls == list(study.CELLS)
        patch.setattr(study, "pool_for", original)
        rows = study.evaluate(1, weights)
    return weights, rows


@pytest.mark.parametrize("budget", [25, 38, 50])
def test_every_model_ignores_later_purchases(example, budget):
    weights, _ = example
    train = study.pool_for("target_train", SEED, *study.CELLS[-1])
    z = study.features(weights, train.x, "pca")
    order = study.training_order(SEED)
    for p, policy in enumerate(study.POLICIES):
        selected = weights["paths"][-1, p, :budget]
        hidden = np.ones(62, bool)
        hidden[selected] = False
        t = np.where(hidden, 400 + np.arange(62), train.time)
        d = train.event ^ hidden
        vault = study.Vault(t, d)
        select = study.pooled_select if policy == "pooled" else study.static_select
        ids, _ = select(z, vault, order, budget, policy)
        np.testing.assert_array_equal(ids, selected)
        assert vault.paid == selected.tolist()
        k = stats.column(budget, policy)
        counts, beta, data = study.fit_subset(z, t, d, np.sort(ids), [])
        assert counts == weights["counts"][-1, k].tolist()
        np.testing.assert_array_equal(beta, weights["beta"][-1, k])
        nets = weights["nets"][:, -1, k]
        analysis.check_subset(z, t, d, ids, counts, beta, nets)
        if data is None:
            assert not nets.any()
        else:
            alone = study.train_networks([data], study.init(SEED), **study.PLAN["network"])
            np.testing.assert_allclose(nets, alone[:, 0], atol=1e-10, rtol=0)


def test_direct_counts_check_column_order_and_scoring(example):
    weights, rows = example
    assert len(rows) == 156
    test = study.pool_for("target_test", SEED, *study.CELLS[0])
    x = study.features(weights, test.x, "pca")
    k = stats.column(38)
    risk = [x @ coef for coef in weights["beta"][0, k]]
    for v in weights["nets"][:, 0, k]:
        risk.append(np.tanh(x @ v[:64].reshape(8, 8) + v[64:72]) @ v[72:])
    for model, s in zip(stats.MODELS, risk, strict=True):
        assert rows[k][model] == concordance(test.truth, np.ones(len(x), bool), s)
        assert rows[k]["observed_" + model] == concordance(test.time, test.event, s)


def test_bad_optimum_and_wrong_support_detected(example):
    weights, _ = example
    train = study.pool_for("target_train", SEED, *study.CELLS[0])
    z = study.features(weights, train.x, "pca")
    ids = np.arange(62)
    counts, beta, _ = study.fit_subset(z, train.time, train.event, ids, [])
    assert not counts[-1]

    def verify():
        analysis.check_subset(
            z, train.time, train.event, ids, counts, beta, weights["nets"][:, 0, -1]
        )

    verify()
    beta[2, 0] += 0.001
    with pytest.raises(ValueError, match="pairwise optimum"):
        verify()
    counts[1] += 1
    with pytest.raises(ValueError, match="paid support"):
        verify()


def test_bad_ledgers_rejected(example, tmp_path, monkeypatch):
    _, rows = example
    monkeypatch.setattr(stats, "seed_for", lambda rep: SEED)
    path = tmp_path / "results.csv"
    path.write_bytes(study.csv_bytes(rows))
    m, c = stats.read_arrays(path, n=1)
    assert m.shape == (1, 12, 13, 10) and c.shape == (1, 12, 13, 4)
    assert rows[0]["failed"]
    for bad in (
        rows[:-1],
        rows + rows[:1],
        [rows[1], *rows[1:]],
        [dict(rows[0], cox=0.502), *rows[1:]],
        [dict(rows[0], pairs=11), *rows[1:]],
    ):
        path.write_bytes(study.csv_bytes(bad))
        with pytest.raises(ValueError):
            stats.read_arrays(path, n=1)


def test_shared_budgets_keep_nonzero_model_differences():
    m = np.full((2, 12, 13, 10), 0.5)
    m[0, :, 0, 2] += 0.01
    m[0, :, -1, 2] += 0.02
    m[1, 0, stats.column(38), 2] += 0.12
    m[1, :, stats.column(38, "random"), 0] += 0.02
    m[..., 5:] = 0.99
    d = stats.differences(m)
    np.testing.assert_allclose(d["primary"], [0, 0.01])
    np.testing.assert_allclose(d["interaction"], [0, 0.03])
    np.testing.assert_allclose(d["area"], [(3 * 0.01 + 12 * 0.02) / 116, 25 * 0.01 / 116])
    np.testing.assert_allclose(d["full"], [-0.02, 0.01])
    np.testing.assert_allclose(d["full_cox"], [0, 0.01])


@pytest.mark.parametrize(
    ("key", "required"),
    [
        ("advance_linear", {"primary", "area"}),
        ("advance_neural", {"neural", "capacity", "neural_vs_cox"}),
        ("review_savings", {"random", "full", "full_cox"}),
        ("selection_interaction", {"interaction"}),
    ],
)
def test_joint_thresholds(key, required):
    def decision(passes):
        return stats.decisions(
            [
                {"contrast": name, "verdict": "above" if name in passes else "unclear"}
                for name in stats.TARGETS
            ]
        )[key]

    assert decision(required)
    for name in required:
        assert not decision(set(stats.TARGETS) - {name})
    assert stats.interval("area", np.zeros(400))["verdict"] == "unclear"
    with pytest.raises(ValueError):
        stats.interval("area", np.zeros(4800))
