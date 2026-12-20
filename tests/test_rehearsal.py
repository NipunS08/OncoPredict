"""Checks use only constructed examples and known probability models."""

import numpy as np
import pytest

from oncopredict import rehearsal, rehearsal_repeat
from oncopredict.rehearsal_math import MAPPING, TRUTH, integrate


def test_integrated_concordance_orientation_and_scale():
    h = TRUTH @ MAPPING
    orthogonal = np.array([-h[1], h[0]]) @ np.linalg.inv(MAPPING)
    slopes = np.stack([TRUTH, -TRUTH, 7 * TRUTH, orthogonal, [0, 0], [1, 0], [-1, 0]])
    truth, rev, scaled, orth, flat, x, minus_x = integrate(slopes, 2.2)
    assert 0.5 < x < truth < 1
    assert (truth + rev, x + minus_x, scaled, orth, flat) == pytest.approx(
        (1, 1, truth, 0.5, 0.5), abs=1e-11
    )
    np.testing.assert_allclose(
        integrate(slopes, 2.2, 32), integrate(slopes, 2.2, 64), atol=1e-11, rtol=0
    )


def test_population_value_against_independent_pairs():
    # Directly integrate out the exponential clocks for sampled Gaussian pairs.
    x = np.random.default_rng(734).standard_normal((200_000, 2, 2)) @ MAPPING.T
    hazard = np.exp(x @ TRUTH)
    slopes = np.array([[1.0, 0.0], [0.0, 1.0]])
    scores = x @ slopes.T
    denominator = hazard.sum(axis=1) + 4.4
    usable = (hazard.sum(axis=1) / denominator).mean()
    correct = np.where(scores[:, 0] > scores[:, 1], hazard[:, 0, None], hazard[:, 1, None])
    approx = (correct / denominator[:, None]).mean(axis=0) / usable
    np.testing.assert_allclose(approx, integrate(slopes, 2.2), rtol=0, atol=0.002)


def test_paired_difference_cancels_shared_test_noise():
    s = {"c": [0.61, 0.6], "draws": np.array([[0.59, 0.58], [0.73, 0.72], [0.49, 0.48]])}
    c = rehearsal.contrast(s, 0, 1)
    assert c["estimate"] == pytest.approx(0.01)
    assert c["interval"] == pytest.approx([0.01, 0.01])


def test_calibration_counts_attempts_and_rejects_duplicates(monkeypatch):
    monkeypatch.setattr(
        rehearsal,
        "CAL",
        {"reference_batches": 2, "target_sizes": [8], "repetitions": 3, "bootstrap_draws": 100},
    )
    rows = [
        {
            "n": 8,
            "rep": i,
            "events": 3,
            "interval": [-0.5, 0.2 - i * 0.4],
            "estimate": -0.2 * i,
            "invalid": i,
        }
        for i in range(2)
    ]
    rows.append({"n": 8, "rep": 2, "unsupported": True})
    ref = [-0.01, 0.01]
    results = rehearsal.calibrate_intervals(ref, rows)["results"][0]
    assert results["supported"] == 2
    assert results["invalid_draws"] == 1
    assert results["coverage"] == 0.5
    with pytest.raises(ValueError, match="duplicate"):
        rehearsal.calibrate_intervals(ref, rows[:-1] + [rows[0]])
    rows[1]["interval"] = [0.3, -0.1]
    with pytest.raises(ValueError, match="Invalid calibration"):
        rehearsal.calibrate_intervals(ref, rows)


def test_rehearsal_never_enables_biological_inputs(monkeypatch):
    monkeypatch.setitem(rehearsal.PLAN, "synthetic_only", False)
    with pytest.raises(ValueError, match="synthetic"):
        rehearsal.fingerprint()


def test_rehearsal_separates_training_and_test_streams():
    a = rehearsal.population("heavy", 62, 0, 0)
    b = rehearsal.population("heavy", 62, 1, 0)
    same = rehearsal.population("heavy", 62, 1, 0)
    assert not np.array_equal(a[0], b[0])
    for x, y in zip(b, same):
        np.testing.assert_array_equal(x, y)


def test_uncertainty_unit_is_independent_training_pool(monkeypatch):
    monkeypatch.setattr(rehearsal_repeat, "SOURCES", 2)
    monkeypatch.setattr(rehearsal_repeat, "TESTS", 2)
    records = [
        {
            "source": k,
            "bundle": str(k),
            "source_events": 16,
            "truth": k / 10,
            "full": 0.62,
            "full_failure": False,
            "coverage_failures": 0,
            "tests": [{"rep": j, "interval": [-0.02, 0.02], "invalid": 0} for j in (0, 1)],
        }
        for k in (0, 1)
    ]
    report = rehearsal_repeat.summary(records)
    assert report["average"] == 0.5
    assert report["mcse"] == pytest.approx(0.5)
    records[1]["bundle"] = records[0]["bundle"]
    with pytest.raises(ValueError, match="duplicate source"):
        rehearsal_repeat.summary(records)
