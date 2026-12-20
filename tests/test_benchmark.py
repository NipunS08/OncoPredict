import json

import numpy as np
import pytest

from oncopredict.benchmark import AREA, BUDGET, POLICIES, SPEC, run, sizes
from oncopredict.report import export
from oncopredict.reproduction import km_at, panel_counts, reverse_median
from oncopredict.resampling import paired, replicate
from oncopredict.survival import concordance_counts, strict_pairs


def toy():
    rng = np.random.default_rng(4711)
    x = rng.normal(size=(42, 2))
    t = rng.integers(1, 20, size=len(x)).astype(float)
    d = np.arange(len(t)) % 2 == 0
    g = np.arange(len(t)) % 3 == 0
    return x, t, d, g


def test_spec_and_review_counts():
    assert np.array_equal(BUDGET, [5, 10, 20, 40, 60, 80, 100])
    assert np.array_equal(AREA, [0, 0, 0, 0.25, 0.5, 0.25, 0])
    assert sizes(41).tolist() == [3, 5, 9, 17, 25, 33, 41]
    assert sizes(42).tolist() == [3, 5, 9, 17, 26, 34, 42]


def test_fast_replay_and_exact_budgets(tmp_path):
    x, t, d, g = toy()
    partitions, starts = SPEC["partitions"][:2], SPEC["starts"][:2]
    path = tmp_path / "ledger.jsonl"
    main = run(x, t, d, g, POLICIES[:2], partitions, starts, save=path)
    assert main["policies"]["coverage"]["gain"] == pytest.approx(
        paired(x, t, d, np.ones(len(t), int), partitions, starts), abs=1e-12
    )
    rows = [json.loads(line) for line in path.read_text().splitlines()]
    assert len(rows) == 2 * 2 * 2 * 3
    for a, b in zip(rows[::2], rows[1::2]):
        ns = sizes(len(a["order"]))
        assert a["test"] == b["test"]
        assert a["order"][: ns[2]] == b["order"][: ns[2]]
        assert a["scores"][:3] == b["scores"][:3]
        assert a["scores"][-1] == b["scores"][-1]
        for r in a, b:
            assert set(r["order"]).isdisjoint(r["test"])
            assert sorted(r["order"] + r["test"]) == list(range(len(t)))
            assert [u["paid"] for u in r["ledger"]] == ns.tolist()
            assert [u["events"] for u in r["ledger"]] == [d[r["order"][:n]].sum() for n in ns]


def test_replicate_determinism_and_unsupported():
    x, t, d, _ = toy()
    task = ("boot", 71, x, t, d)
    assert replicate(task) == replicate(task)
    assert paired(x, t, d & False, np.ones(len(t), int)) is None


def test_held_out_weights_count_people_not_self_pairs():
    w = np.array([3, 2, 4, 1])
    t = np.array([1.0, 3.0, 3.0, 4.0])
    d = np.array([True, True, False, False])
    y = np.array([1.0, 2.0, 1.0, 1.0])
    index = np.repeat(np.arange(4), w)
    weighted = concordance_counts(y, strict_pairs(t, d, w))
    repeated = concordance_counts(y[index], strict_pairs(t[index], d[index]))
    assert np.array_equal(weighted, repeated)
    assert weighted[1] == 3 * 7 + 2 * 1


def test_panel_gate_and_control_filter():
    panel = [{"DisplayName": str(i), "CodeClass": "Endogenous01"} for i in range(21)]
    panel.append({"DisplayName": "21", "CodeClass": "Control01"})
    n, hits, passed = panel_counts(panel, {"large": set(map(str, range(30)))})
    assert passed and n == 21 and hits == {"large": 21}
    assert not panel_counts(panel, {"small": {"1", "2", "21"}})[2]
    assert not panel_counts(panel, {"sparse": set(map(str, range(31)))})[2]


def test_followup_estimators_with_ties():
    t = np.array([1.0, 1.0, 2.0, 4.0])
    d = np.array([True, False, False, True])
    assert km_at(t, d, 3) == 0.75
    assert reverse_median(t, d) == 2
    assert reverse_median(t, np.ones_like(d)) is None
    assert km_at(t, d, 4) == 0


def test_public_export_is_numeric_and_allowlisted():
    curve = [0.5] * 7
    row = {
        "curve": curve,
        "fit_failure_rate": curve,
        "events": curve,
        "test": [51, 52],
        "scores": "secret",
    }
    primary = {
        "review_counts": [sizes(41), sizes(42)],
        "audit": {"baseline": 62, "baseline_events": 21, "individual": "secret"},
    }
    adaptive = {"policies": {k: row for k in ["random", "coverage", "order", "extra"]}}
    u = {"estimate": 0.0, "interval": [-0.1, 0.1], "bootstrap_valid": 1000}
    out = export(primary, adaptive, u)
    assert set(out) == {
        "budgets",
        "reviews",
        "n",
        "events",
        "delta",
        "interval",
        "bootstrapCount",
        "curves",
        "eventsByPolicy",
        "failuresByPolicy",
    }
    assert set(out["curves"]) == {"random", "coverage", "order"}
    assert "secret" not in json.dumps(out)
    assert out["reviews"] == ["3", "5", "9", "17", "25–26", "33–34", "41–42"]
    row["curve"] = [float("nan")] * 7
    with pytest.raises(ValueError):
        export(primary, adaptive, u)
