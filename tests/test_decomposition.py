"""Check the descriptive ledger decomposition without running any simulation."""

import csv
import hashlib
import io
from math import sqrt
from statistics import stdev

import numpy as np
import pytest

from oncopredict import decomposition as study


def test_changed_sets_can_tie_and_opposing_gains_can_cancel():
    delta = np.array([[0.03, -0.03], [0.02, -0.02], [0.0, 0.0]])
    result = study.describe(delta, np.array([[2, 1], [1, 3], [0, 2]]))
    assert result["draws"] == 3 and result["comparisons"] == 6
    assert result["different_sets"] == 5
    assert result["disagreement_share"] == 5 / 6
    assert result["mean_replaced"] == 9 / 6
    assert result["mean"] == result["low"] == result["high"] == 0
    assert result["mean_abs"] == pytest.approx(0.10 / 6)
    assert result["negative_part"] == result["positive_part"] == pytest.approx(0.05 / 6)
    assert result["conditional_mean"] == 0
    assert result["conditional_abs"] == pytest.approx(0.10 / 5)
    assert result["wins"] == result["losses"] == result["ties"] == 2
    assert result["large_gain_rate"] == result["large_loss_rate"] == 1 / 6
    # Known two-sided t critical value for three draws. Conditions cancel only in signed means.
    half = 4.30265273 * stdev([0.03, 0.02, 0.0]) / sqrt(3)
    assert result["abs_low"] == pytest.approx(0.10 / 6 - half)
    assert result["abs_high"] == pytest.approx(0.10 / 6 + half)


def test_no_changed_sets_means_conditional_estimates_are_undefined():
    result = study.describe(np.zeros((2, 1)), np.zeros((2, 1), int))
    assert result["disagreement_share"] == result["mean_abs"] == 0
    assert result["conditional_mean"] is None and result["conditional_abs"] is None


def test_identical_records_must_yield_identical_ranking_scores():
    with pytest.raises(ValueError, match="Identical"):
        study.describe(np.array([[0.01], [0.0]]), np.zeros((2, 1), int))


def fixture_rows():
    rows = [study.HEADER.copy()]
    for rep in (1, 2):
        for condition, noise, rare in study.CELLS:
            for b, p in study.ORDER:
                blend = p == "blend"
                score = 0.625 if blend and rep == 1 else 0.5
                overlap = b - 13 - int(blend) if b in study.BUDGETS else ""
                fields = [rep, 1011700 + rep, condition, noise, rare, b, p, score]
                rows.append(fields + [""] * 9 + [overlap, "", ""])
    return rows


def serialize(rows):
    f = io.StringIO()
    csv.writer(f).writerows(rows)
    f.seek(0)
    return f


def test_balanced_summary_averages_within_draw_for_signed_interval():
    result = study.summaries(*study.read_pairs(serialize(fixture_rows()), n=2))
    assert len(result) == 39
    assert [(r["condition"], r["budget"]) for r in result[:3]] == [
        ("all", 25),
        ("all", 38),
        ("all", 50),
    ]
    for i, r in enumerate(result):
        assert r["draws"] == 2
        assert r["comparisons"] == (24 if i < 3 else 2)
        assert r["mean"] == 0.0625
        # Repeating a draw's values in 12 cells cannot shrink the t interval.
        assert r["high"] == pytest.approx(0.0625 * (1 + 12.70620474))


@pytest.mark.parametrize(
    "row,column,value",
    [
        (0, 7, "bogus"),
        (1, 0, 2),
        (1, 1, 1011703),
        (1, 2, "selective"),
        (1, 3, 1),
        (1, 4, 1),
        (8, 5, 38),
        (8, 6, "pooled"),
        (8, 7, "NaN"),
        (6, 7, 1.1),
        (6, 17, 11),
        (8, 17, 13),
        (18, 17, 24),  # Both 37-record extensions share at least 25 of the 49.
        (19, 17, 0),
    ],
)
def test_wrong_inputs_cannot_be_silently_paired(row, column, value):
    rows = fixture_rows()
    rows[row][column] = value
    with pytest.raises(ValueError):
        study.read_pairs(serialize(rows), n=2)


def test_extra_or_missing_records_fail():
    rows = fixture_rows()
    for bad in [rows[:-1], rows + rows[-1:], rows[:8] + rows[9:]]:
        with pytest.raises(ValueError):
            study.read_pairs(serialize(bad), n=2)


def test_locked_source_and_exact_replay(monkeypatch, tmp_path):
    src, dst = tmp_path / "input.csv", tmp_path / "output.csv"
    monkeypatch.setattr(study, "LEDGER", src)
    monkeypatch.setattr(study, "OUTPUT", dst)
    src.write_bytes(serialize(fixture_rows()).getvalue().encode())
    with pytest.raises(ValueError, match="ledger changed"):
        study.run()
    monkeypatch.setattr(study, "SHA256", hashlib.sha256(src.read_bytes()).hexdigest())
    reader = study.read_pairs
    monkeypatch.setattr(study, "read_pairs", lambda stream: reader(stream, n=2))
    study.run()
    study.run(verify=True)
    dst.write_bytes(dst.read_bytes() + b"\n")
    with pytest.raises(ValueError, match="reproduce"):
        study.run(verify=True)
