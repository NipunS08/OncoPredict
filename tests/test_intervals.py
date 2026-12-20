"""Synthetic-only checks for the repeated development simulation and its accounting."""

import numpy as np
import pytest

from oncopredict import intervals as study
from oncopredict import intervals_analysis as audit
from oncopredict.benchmark import SPEC, split_indices
from oncopredict.intervals_engine import _folds, estimate, library_path


def test_all_jobs_form_complete_disjoint_grids():
    jobs = list(study.jobs())
    assert len(jobs) == len(set(map(study.name, jobs)))
    for setting in range(4):
        for source, n, count in [(1, 62, 4096), (2, 62, 160), (3, 124, 400), (3, 248, 400)]:
            ids = [
                i
                for stream, s, size, start, stop in jobs
                if (stream, s, size) == (source, setting, n)
                for i in range(start, stop)
            ]
            assert ids == list(range(count))


def test_reject_external_scoring(monkeypatch):
    monkeypatch.setattr(study, "check", lambda: {"eligible": 1, "status": "unlocked"})
    with pytest.raises(ValueError, match="generated inputs"):
        study.design()


@pytest.mark.parametrize("n", [14, 37, 62, 124, 248])
def test_cached_fold_assignments_preserve_first_label_and_order(n):
    y = np.random.default_rng(42).permutation(n) < n // 3
    for d in (y, ~y):
        codes = _folds(d)
        for p, seed in enumerate(SPEC["partitions"]):
            for f, (train, test) in enumerate(split_indices(d, seed)):
                np.testing.assert_array_equal(np.flatnonzero(codes[p] != f), train)
                np.testing.assert_array_equal(np.flatnonzero(codes[p] == f), test)


def test_data_streams_and_tied_times():
    for s in range(4):
        x, t, d = study.cohort(s, 62, 0, 1)
        assert x.shape == (62, 2) and d.dtype == bool and (t > 0).all()
        assert np.array_equal(x, study.cohort(s, 62, 0, 1)[0])
        assert not np.array_equal(x, study.cohort(s, 62, 0, 2)[0])
        assert not np.array_equal(x, study.cohort(s, 62, 1, 1)[0])
        assert bool(np.all(t == np.ceil(t))) == (s == 3)


def test_distinct_bootstrap_cost_and_seed_replay(monkeypatch):
    seen = []

    def capture(x, t, d, w):
        seen.append((x[:, 0].copy(), w.copy()))
        return [len(d), d.sum(), 0.5, 0.5, 0, 0, 0, 0]

    monkeypatch.setattr(study, "evaluate", capture)
    x, t, d = study.cohort(0, 62, 0, 2)
    a = study.inner(x, t, d, 0, 2, 3)
    b = study.inner(x, t, d, 0, 2, 8)
    np.testing.assert_array_equal(a, b[:3])
    for ids, weights in seen:
        assert len(np.unique(ids)) == len(weights) < 62
        assert weights.sum() == 62 and min(weights) >= 1
    assert not np.array_equal(a, study.inner(x, t, d, 0, 3, 3))


def test_contrast_formulas_and_fallback_accounting(monkeypatch):
    def stub(*args, **kwargs):
        return {
            "full": 0.7,
            "random": [0.5, 0.6, 0.7],
            "coverage": [0.6, 0.7, 0.7],
            "fit_fallbacks": [5, 1, 2, 3, 4, 5, 6],
        }

    monkeypatch.setattr(study, "estimate", stub)
    x, t, d = study.cohort(1, 62, 1, 2)
    row = study.evaluate(x, t, d, np.ones(62, int))
    assert row[2:] == pytest.approx([0.7, 0.7, 0.075, 0.0, 21, 5])


def test_interval_inclusion_counts_equality_and_both_tails():
    a = audit.include([-1, 0, 0.1, -1], [0, 1, 0.2, -0.1], 0)
    assert (a["hits"], a["above"], a["below"]) == (2, 1, 1)
    assert a["rate"] == 0.5 and a["se"] == 0.25
    all_hits = audit.include(np.zeros(60), np.ones(60), 0)
    assert all_hits["ci"][0] == pytest.approx(0.94037, abs=1e-5)
    assert all_hits["ci"][1] == 1.0
    with pytest.raises(ValueError, match="endpoints"):
        audit.include([1.0], [-1.0], 0)


def test_interval_support_reflection_and_reference_check():
    obs = np.array([0.5, 0.5, 0.25, np.nan])
    draws = np.tile(np.array([0.25, 0.5, 1.0, 1.0]), (4, 1))
    draws[2, :2] = np.nan
    a = audit.intervals(obs, draws, 0.9, 0.1, 3)
    assert a["experiments"] == a["excluded"] == 2
    assert a["percentile"]["hits"] == 2 and a["basic"]["hits"] == 0
    assert a["sensitivity_hits"] == [2, 0]
    assert a["width"]["mean"] == pytest.approx(1.0 - 0.26875)
    assert a["shift"]["mean"] == pytest.approx(0.1875)


@pytest.mark.parametrize(
    "col,value", [(0, 63), (1, 1), (3, 0.2), (4, 4), (5, 0.09), (6, 901), (7, 1), (7, np.nan)]
)
def test_malformed_ledger_fields_rejected(col, value):
    row = np.array([[62, 21, 0.70, 0.69, 0.02, -0.01, 10, 0]])
    audit.check_array(row, (1,), 62)
    row[0, col] = value
    with pytest.raises(ValueError):
        audit.check_array(row, (1,), 62)


def test_unsupported_rows_and_incomplete_pairs():
    a = np.array([[40, 2, *([np.nan] * 6)]])
    audit.check_array(a, (1,), 62, True)
    a[0, -1] = 0
    with pytest.raises(ValueError, match="exclusion"):
        audit.check_array(a, (1,), 62, True)


def test_native_boundary_rejects_bad_shapes_and_bad_frequencies():
    x, t, d = study.cohort(1, 62, 0, 2)
    for w in [np.ones(62), np.zeros(62, int), np.ones(61, int), np.full(62, 2**35)]:
        with pytest.raises(ValueError, match="Invalid simulation inputs"):
            estimate(x, t, d, w)
    with pytest.raises(ValueError, match="Invalid simulation inputs"):
        estimate(x[:, :1], t, d, np.ones(62, int))


@pytest.mark.skipif(not library_path().is_file(), reason="Compile the Step 7 engine first")
def test_native_block_replays_deterministically(monkeypatch):
    monkeypatch.setitem(study.PLAN, "boot", 3)
    a = study.block((2, 2, 62, 0, 2))
    b = study.block((2, 2, 62, 0, 2))
    assert set(a) == {"points", "strict", "draws"}
    for k in a:
        np.testing.assert_array_equal(a[k], b[k])
    np.testing.assert_array_equal(a["strict"][:, :3], a["points"][:, :3])
    assert a["draws"].shape == (2, 3, 8)
