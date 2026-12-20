"""End-to-end checks on a development seed, independent of the validation outcomes."""

import numpy as np
import pytest

from oncopredict import blend as study
from oncopredict import blend_analysis as analysis
from oncopredict import blend_stats as stats
from oncopredict import forecast_policy as frozen
from oncopredict.survival import concordance

SEED = 618


def test_fixed_policy_and_oracle_exclusion():
    assert study.select is frozen.select
    assert study.inputs()["src/oncopredict/forecast_policy.py"] == study.PLAN["blend_sha256"]
    assert not study.PLAN["oracle"] and not study.PLAN["external_scoring"]
    assert (stats.seed_for(1), stats.seed_for(800)) == (1011701, 1012500)


@pytest.fixture(scope="module")
def example():
    # A complete draw can be fitted without access to any evaluation profiles.
    with pytest.MonkeyPatch.context() as patch:
        original = study.pool_for
        calls = []

        def train_only(split, seed, *args):
            assert split == "target_train"
            calls.append(args)
            return original(split, seed, *args)

        patch.setattr(study, "pool_for", train_only)
        patch.setattr(study, "seed_for", lambda rep: SEED)
        patch.setattr(frozen, "diagnostic_select", lambda *a: pytest.fail("oracle called"))
        weights, _ = study.fit_rep(1)
        assert calls == list(study.CELLS)
        patch.setattr(study, "pool_for", original)
        rows = study.evaluate(1, weights, verify=True)
    return weights, rows


@pytest.mark.parametrize("budget", [25, 38, 50])
def test_nested_purchases_are_independent_of_unseen_outcomes(example, budget):
    weights, _ = example
    cell = ("selective", 1, 1)
    pool = study.pool_for("target_train", SEED, *cell)
    order = study.training_order(SEED)
    j = study.CELLS.index(cell)
    z = study.features(weights, pool.x, "pca")
    for i, policy in enumerate(study.POLICIES):
        bought = weights["paths"][j, i, :budget]
        assert np.array_equal(bought[:13], order[:13])
        hidden = np.ones(62, bool)
        hidden[bought] = False
        vault = study.Vault(np.where(hidden, 123.0, pool.time), pool.event ^ hidden)
        select = study.select_reference if policy in ("static", "random") else study.select
        ids, log = select(z, vault, order, budget, policy)
        np.testing.assert_array_equal(bought, ids)
        assert vault.paid == list(bought)
        if policy == "blend":
            trace = [[r[name] for name in study.TRACE] for r in log]
            np.testing.assert_array_equal(trace, weights["trace"][j, : budget - 13])


def test_endpoint_accounting_and_direct_concordance(example):
    weights, rows = example
    assert len(rows) == len(study.CELLS) * 19 == 228
    for j, cell in enumerate(study.CELLS):
        fits = rows[j * 19 : (j + 1) * 19]
        assert [(r["budget"], r["policy"]) for r in fits] == list(study.CHECKPOINTS)
        assert [r["budget"] for r in fits if r["policy"] in {"prefix", "full"}] == [4, 7, 13, 62]
    test = study.pool_for("target_test", SEED, *study.CELLS[-1])
    k = stats.column(38, "blend")
    score = study.features(weights, test.x, "pca") @ weights["coef"][-1, k]
    r = rows[-19 + k]
    assert r["truth"] == pytest.approx(concordance(test.truth, np.ones(2000, bool), score))
    assert r["observed"] == pytest.approx(concordance(test.time, test.event, score))


def test_reject_broken_histories(example):
    weights, _ = example
    order = study.training_order(SEED)
    events = np.stack([study.pool_for("target_train", SEED, *c).event for c in study.CELLS])
    broken = weights["paths"].copy()
    broken[0, study.BLEND, -1] = broken[0, study.BLEND, 0]
    with pytest.raises(ValueError, match="Corrupt"):
        study.check_paths(dict(weights, paths=broken), order, events)
    trace = weights["trace"].copy()
    trace[-1, -1, 0] += 0.01
    with pytest.raises(ValueError, match="event count"):
        study.check_paths(dict(weights, trace=trace), order, events)


def test_unpaired_or_inconsistent_results_rejected(example, monkeypatch, tmp_path):
    _, rows = example
    monkeypatch.setattr(stats, "seed_for", lambda rep: SEED)
    path = tmp_path / "fixture.csv"
    for bad in [rows[:-1], [rows[1], *rows[1:]], rows + rows[:1]]:
        path.write_bytes(study.csv_bytes(bad))
        with pytest.raises(ValueError, match="score row"):
            stats.read_arrays(path, n=1)
    path.write_bytes(study.csv_bytes(rows))
    arrays = stats.read_arrays(path, n=1)
    analysis.check_consistency(arrays)
    arrays["cross"][0, -1, -1] += 0.01
    with pytest.raises(ValueError, match="Subgroup"):
        analysis.check_consistency(arrays)


def test_paired_means_use_draws_and_designated_subsets():
    truth = np.zeros((800, 12, 19))
    rare = np.full_like(truth, np.nan)
    rare[:, 1::2, :] = 0.4
    rare[:, 1::2, stats.column(38, "blend")] = 0.43
    series = np.linspace(0.01, 0.1, 800)
    truth[:, 8, stats.column(38, "blend")] = series
    truth[:, 11, stats.column(38, "blend")] = 2 * series
    truth[:, :, -1] = 0.6
    rows = {r["contrast"]: r for r in stats.contrasts({"truth": truth, "rare_within": rare})}
    assert rows["pooled"]["mean"] == pytest.approx(series.mean() / 4)
    assert rows["pooled"]["se"] == pytest.approx(series.std(ddof=1) / 4 / np.sqrt(800))
    assert rows["selective"]["mean"] == pytest.approx(series.mean())
    assert rows["joint"]["mean"] == pytest.approx(2 * series.mean())
    assert rows["area"]["mean"] == pytest.approx(series.mean() / 4 * 25 / 98)
    assert rows["full"]["mean"] == pytest.approx(series.mean() / 4 - 0.6)
    assert rows["subgroup"]["mean"] == pytest.approx(0.03)


@pytest.mark.parametrize(
    "key,needed",
    [
        ("preferred", {"pooled", "static", "area", "subgroup"}),
        ("replication", {"selective"}),
        ("combined", {"selective", "joint"}),
        ("budget", {"random", "full"}),
    ],
)
def test_each_decision_requires_its_own_set_of_comparisons(key, needed):
    def result(passes):
        return stats.decisions(
            [
                {"contrast": name, "verdict": "above" if name in passes else "unclear"}
                for name in stats.THRESHOLDS
            ]
        )[key]

    assert result(needed)
    for missing in needed:
        assert not result(set(stats.THRESHOLDS) - {missing})


def test_pointwise_intervals_and_loss_counts_use_different_units():
    # All draw averages agree despite variation among the twelve matched scenarios.
    values = np.tile([0.03, -0.03, 0.0, -0.020] * 3, (800, 1))
    result = analysis.descriptive(values)
    assert result["mean"] == pytest.approx(-0.005)
    assert result["se"] == pytest.approx(0.0)
    assert result["large_losses"] == 2400
    assert result["comparisons"] == 9600
    assert result["wins"] == result["ties"] == 2400
    with pytest.raises(ValueError, match="pairing"):
        analysis.descriptive(values.reshape(-1, 1))


def test_absent_group_pools_only_excluded_from_miss_denominator(example, monkeypatch, tmp_path):
    _, rows = example
    monkeypatch.setattr(stats, "seed_for", lambda rep: SEED)
    path = tmp_path / "fixture.csv"
    path.write_bytes(study.csv_bytes(rows))
    arrays = stats.read_arrays(path, n=1)
    arrays = {k: np.repeat(v, 2, axis=0) for k, v in arrays.items()}
    k = stats.column(38, "blend")
    arrays["rare_pool"][:, 1::2, k] = [[0], [2]]
    arrays["rare_paid"][:, 1::2, k] = 0
    arrays["rare_paid"][1, 1, k] = 1
    arrays["rare_within"][:, 1::2, k] = [[0.5], [0.7]]
    row = analysis.group_tables(arrays)[k]
    assert row["condition"] == "all" and row["policy"] == "blend"
    assert row["comparisons"] == 12 and row["available"] == 6
    assert row["missed"] == 5 and row["miss_rate"] == pytest.approx(5 / 6)
    assert row["rare_within"] == pytest.approx(0.6)
