"""Validate the model-selection boundary, inference unit and event diagnostics."""

import numpy as np
import pytest

from oncopredict import hybrid as study
from oncopredict import hybrid_analysis as analysis
from oncopredict import hybrid_stats as stats


def test_seed_separation_and_settings():
    assert "docs/hybrid_protocol.md" in study.inputs()
    assert not stats.PLAN["external_scoring"]
    assert [stats.seed_for("development", k) for k in (1, 100)] == [1031701, 1031800]
    assert [stats.seed_for("evaluation", k) for k in (1, 400)] == [1041701, 1042100]
    assert stats.CRIT == pytest.approx(2.9075467244671152, abs=1e-12)
    for bad in (0, True, 101):
        with pytest.raises(ValueError):
            stats.seed_for("development", bad)


def test_only_neural_methods_and_complete_validation_scores_choose_model():
    scores = np.full((100, 12, 1, 22), 0.52)
    scores[..., :2] = 0.8
    scores[..., 21] = 0.99
    assert stats.select(scores)["selected"] == "original"
    scores[1, 1, 0, 7] += 0.03
    assert stats.select(scores)["selected"] == "early"
    with pytest.raises(ValueError):
        stats.select(np.full((400, 12, 7, 22), 0.8))


def test_missing_or_modified_lock_blocks_evaluation(monkeypatch, tmp_path):
    path = tmp_path / "test_selection.json"
    monkeypatch.setattr(study, "LOCK", path)
    record = {"selected": "compact"}
    monkeypatch.setattr(study, "selection_record", lambda: record)
    with pytest.raises(ValueError, match="development"):
        study.run("evaluation", 1)
    assert not list(tmp_path.iterdir())
    path.write_bytes(study.json_bytes(record))
    assert study.locked_choice()[0] == "compact"
    path.write_bytes(study.json_bytes({"selected": "strong"}))
    with pytest.raises(ValueError, match="selection changed"):
        study.run("evaluation", 1)


def test_paired_primary_area_and_full_use_correct_budgets():
    scores = np.full((400, 12, 7, 22), 0.5)
    scores[..., 11:] = 0.99
    scores[0, 0, 4, 9] += 0.12
    scores[0, :, 0, 9] += 0.03
    scores[1, :, -1, 0] += 0.02
    d = stats.differences(scores, "residual")
    np.testing.assert_allclose(d["primary"][:2], [0.01, 0])
    np.testing.assert_allclose(d["full"][:2], [0.01, -0.02])
    np.testing.assert_allclose(d["area"][:2], [(0.01 * 25 + 0.03 * 3) / 116, -0.02 * 12 / 116])
    np.testing.assert_array_equal(d["skip"], d["recovery"])
    assert stats.interval("primary", d["primary"])["se"] == pytest.approx(0.01 / 400)
    with pytest.raises(ValueError):
        stats.interval("primary", np.zeros(4800))
    with pytest.raises(ValueError):
        stats.differences(scores, "cox")


def test_margin_separate_from_replacement_and_no_pass_at_equality():
    assert stats.interval("area", np.zeros(400))["verdict"] == "unclear"
    rows = [{"contrast": k, "verdict": "above"} for k in stats.TARGETS]
    for r in rows:
        r["verdict"] = "unclear"
        d = stats.decisions(rows)
        assert d["advance"] == (r["contrast"] not in ("primary", "area", "linear", "recovery"))
        assert d["full_margin"] == (r["contrast"] != "full")
        r["verdict"] = "above"


def test_event_bands_count_subsets_and_distinct_draws_separately():
    scores = np.full((2, 12, 7, 22), 0.5)
    counts = np.zeros((2, 12, 7, 6), int)
    counts[:, :, 4, 0] = [0, 1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 14]
    rows = [r for r in analysis.event_table(scores, counts) if r["model"] == "strong"]
    assert [r["subsets"] for r in rows] == [6, 6, 6, 6, 0]
    assert [r["draws"] for r in rows] == [2, 2, 2, 2, 0]
    assert rows[-1]["truth"] == ""
    counts[:, :, 4, 4:] = [1, 48]
    counts[0, 0, 4, 4:] = [0, 48]
    counts[0, 1, 4, 3:] = [1, 0, 0]
    counts[0, 2, 4, 5] = 16
    r = analysis.stopping(counts)[4]
    assert (r["eligible"], r["fallback"], r["constant"], r["shorter"]) == (22, 1, 1, 1)
    assert (r["step_48"], r["step_16"]) == (21, 1)
