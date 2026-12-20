"""Checks for Step 7 conditional test-planning calculations, with generated data only."""

from copy import deepcopy

import numpy as np
import pytest

from oncopredict import validation_size as study
from oncopredict.validation_size_report import report


def test_paired_strict_scoring_and_missing_order():
    # A at 1, B censored at 2, C at 4. Only A–B and A–C are observable.
    t = np.array([1, 2, 4], float)
    d = np.array([1, 0, 1], bool)
    scores = np.array([[3, 2, 1], [1, 1, 2], [1, 2, 0]], float)
    result = study.estimates(t, d, scores, audit=True)
    assert result == {"partial": (1.0 + 0.25) / 2.0, "full": 0.5}
    assert study.estimates(t, ~np.ones_like(d), scores) is None
    assert study.estimates(t * 0 + 1, d, scores) is None


def test_boundary_uses_both_targets_and_clusters_by_source():
    full = np.array([[0.65, 0.65], [0.8, 0.65]])
    partial = np.array([[0.60, 0.59], [0.75, 0.60]])
    valid = np.array([[True, True], [True, False]])
    truths = np.array([[0.65, -0.05], [0.65, -0.05]])
    summary = study.precision(full, partial, truths, valid)
    main = summary["success"]["0.020"]
    # Second source has one precise difference with poor full C and one excluded score.
    assert main["pool_fractions"] == [1, 0]
    assert main["fraction"] == 0.5
    assert main["mcse"] == pytest.approx(0.5)
    assert summary["unscorable"] == 1


def test_sustained_pass_requires_every_larger_size():
    rates = [1.0] * len(study.SIZES)
    rates[3] = 0.949
    rates[4] = 0.95
    assert study.first_sustained(rates) == study.SIZES[4]
    rates[-1] = 0.943
    assert study.first_sustained(rates) is None
    with pytest.raises(ValueError, match="Incomplete"):
        study.first_sustained(rates[:-1])


@pytest.fixture
def grid(monkeypatch):
    monkeypatch.setattr(study, "POOLS", 2)
    monkeypatch.setattr(study, "REPS", 2)
    monkeypatch.setattr(study, "SIZES", (60, 120))
    rows = []
    sources = []
    for p in range(2):
        frozen = {
            "sha256": str(p),
            "logs": {k: {"failures": 0} for k in ("coverage_60", "full")},
        }
        ref = {k: {"full": 0.65, "delta": -0.04} for k in study.ARMS}
        sources.append({"pool": p, "bundle": frozen, "reference": ref})
        for r in range(2):
            for arm in study.ARMS:
                for n in study.SIZES:
                    rows.append(
                        {
                            "pool": p,
                            "rep": r,
                            "n": n,
                            "arm": arm,
                            "events": n // (3 if arm == "matched" else 6),
                            "estimates": {"full": 0.65, "partial": 0.61},
                        }
                    )
    return sources, rows


def test_weak_loss_is_separate_from_accuracy(grid):
    sources, rows = grid
    s = study.summarize(sources, rows)
    assert s["matched"]["large_loss"] == 2
    assert s["matched"]["thresholds"]["0.020"]["n"] == 60
    rows[1]["estimates"] = {"full": 0.55, "partial": 0.51}
    checks = study.summarize(sources, rows)["matched"]["thresholds"]["0.020"]
    assert checks["n"] is None
    assert checks["leave_one_out"] == {"60": 1, "none": 1}


@pytest.mark.parametrize(
    ("index", "field", "value", "error"),
    [
        (1, "n", 60, "Unexpected cohort"),
        (0, "events", 0, "Invalid concordance"),
        (2, "events", 21, "Inconsistent paired"),
        (1, "events", 5, "Inconsistent paired"),
        (0, "estimates", None, "Unscorable"),
        (0, "estimates", {"full": 0.62, "partial": np.nan}, "Invalid concordance"),
    ],
)
def test_bad_numeric_records_fail(grid, index, field, value, error):
    sources, rows = grid
    rows[index][field] = value
    with pytest.raises(ValueError, match=error):
        study.summarize(sources, rows)


def test_generator_separation_and_determinism(monkeypatch):
    monkeypatch.setattr(study, "SIZES", (60, 120))
    c = study.rates()
    assert c["shorter"] > c["matched"] > 0
    source = study.training(12, c)
    copy = deepcopy(source)
    rows = study.test_rows(source, 5, c, audit=True)
    assert rows == study.test_rows(source, 5, c)
    assert rows != study.test_rows(source, 6, c)
    assert source == copy
    assert rows[0]["events"] >= rows[2]["events"]
    assert rows[1]["events"] >= rows[3]["events"]


def test_report_can_describe_an_unattained_grid(grid, monkeypatch):
    from oncopredict import validation_size_report as render

    monkeypatch.setattr(render, "POOLS", 2)
    monkeypatch.setattr(render, "REPS", 2)
    monkeypatch.setattr(render, "SIZES", (60, 120))
    sources, rows = grid
    rows[-1]["estimates"]["full"] = 0.5
    data = {"summary": study.summarize(sources, rows), "censor_rates": study.rates()}
    page = report(data)
    assert "no tested size" in page
    assert "60 test participants" in page
