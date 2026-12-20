"""Frozen-model kit checks on generated tables. No external cohort is read."""

import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

from oncopredict import frozen
from oncopredict import frozen_precision as precision
from oncopredict.survival import concordance

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("frozen_score", ROOT / "scripts/frozen_score.py")
kit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(kit)


@pytest.fixture(scope="module")
def model():
    return kit.load_model(frozen.MODEL)


def synthetic_cohort(model, n=60, seed=0):
    """Generated expression over most of the frozen universe, with outcomes tied to score."""
    rng = np.random.default_rng(seed)
    universe = model["universe"]
    genes = [*universe, "NOT_IN_SOURCE"]
    matrix = rng.normal(size=(n, len(genes)))
    f, _ = kit.features(genes, matrix, model)
    risk = kit.score(f, model)
    time = rng.exponential(np.exp(-3 * (risk - risk.mean()) / risk.std()))
    censor = rng.exponential(1.5, n)
    samples = [f"S{i:03d}" for i in range(n)]
    return samples, genes, matrix, np.minimum(time, censor), time <= censor


def write_tables(tmp_path, samples, genes, matrix, time, event):
    expr = tmp_path / "expr.tsv"
    lines = ["gene\t" + "\t".join(samples)]
    lines += [g + "\t" + "\t".join(f"{v:.8f}" for v in matrix[:, j]) for j, g in enumerate(genes)]
    expr.write_text("\n".join(lines) + "\n")
    out = tmp_path / "outcomes.tsv"
    rows = ["sample\ttime\tevent"] + [
        f"{s}\t{t:.8f}\t{int(d)}" for s, t, d in zip(samples, time, event, strict=True)
    ]
    out.write_text("\n".join(rows) + "\n")
    return expr, out


def test_frozen_model_is_locked_and_checksummed(model):
    frozen.verify_scope()
    assert model["protocol_sha256"] == frozen.LOCK[frozen.PROTOCOL]
    assert model["gene_set_order"] == list(frozen.PLAN["gene_sets"])
    assert np.allclose(np.array(model["beta_standardized"]) / model["source_sd"], model["weights"])
    altered = dict(model, weights=[1.0, 1.0])
    path = ROOT / "reports/frozen_model.json"
    assert json.loads(path.read_text())["sha256"] == model["sha256"]
    assert kit.checksum(altered) != model["sha256"]


def test_altered_model_file_is_refused(tmp_path, model):
    path = tmp_path / "model.json"
    path.write_text(json.dumps(dict(model, weights=[0.0, 1.0])))
    with pytest.raises(kit.ScoringError, match="altered"):
        kit.load_model(path)


def test_scores_invariant_to_monotone_transforms(model):
    _samples, genes, matrix, *_ = synthetic_cohort(model)
    f, _ = kit.features(genes, matrix, model)
    g, _ = kit.features(genes, np.exp(2 * matrix) + 7, model)
    assert np.allclose(f, g, atol=1e-12)


def test_average_ranks_match_scipy():
    from scipy.stats import rankdata

    row = np.array([3.0, 1.0, 3.0, 2.0, 3.0, 0.5])
    assert np.array_equal(kit.average_ranks(row), rankdata(row) - 1)


def test_concordance_matches_package_including_ties():
    rng = np.random.default_rng(4)
    t = rng.exponential(size=80)
    d = rng.random(80) < 0.4
    risk = np.round(rng.normal(size=80), 1)
    twice, pairs = kit.concordance_counts(t, d, risk)
    assert twice / (2 * pairs) == pytest.approx(concordance(t, d, risk))


def test_end_to_end_cli_writes_aggregates_only(tmp_path, model):
    cohort = synthetic_cohort(model, n=90, seed=2)
    expr, out = write_tables(tmp_path, *cohort)
    summary = tmp_path / "summary.json"
    kit.main(
        ["--model", str(frozen.MODEL), "--expression", str(expr), "--outcomes", str(out)]
        + ["--out", str(summary)]
    )
    result = json.loads(summary.read_text())
    assert result["participants"] == 90 and result["concordance"] > 0.6
    low, high = result["bootstrap_95"]
    assert low < result["concordance"] < high
    text = summary.read_text()
    assert "S000" not in text and "frozen_score" not in text
    assert sorted(p.name for p in tmp_path.iterdir()) == [
        "expr.tsv",
        "outcomes.tsv",
        "summary.json",
    ]


def test_scores_file_only_on_request(tmp_path, model):
    samples, genes, matrix, time, event = synthetic_cohort(model, n=30, seed=5)
    expr, _ = write_tables(tmp_path, samples, genes, matrix, time, event)
    scores = tmp_path / "mine.tsv"
    kit.main(["--model", str(frozen.MODEL), "--expression", str(expr), "--scores", str(scores)])
    assert scores.read_text().splitlines()[0] == "sample\tfrozen_score"
    assert len(scores.read_text().splitlines()) == 31


def test_few_events_flagged_descriptive(model):
    samples, genes, matrix, time, event = synthetic_cohort(model, n=30, seed=6)
    event = event & (np.arange(30) < 12)
    result, _ = kit.summarize(model, samples, genes, matrix, time, event)
    assert result["events"] < model["minimum_events"]
    assert result["meets_minimum_events"] is False and "descriptively" in result["note"]


@pytest.mark.parametrize("drop", [0.6, 0.0])
def test_coverage_rules(model, drop):
    _samples, genes, matrix, *_ = synthetic_cohort(model, n=10)
    if drop:
        keep = np.flatnonzero(np.random.default_rng(1).random(len(genes)) >= drop)
        with pytest.raises(kit.ScoringError, match="universe"):
            kit.features([genes[j] for j in keep], matrix[:, keep], model)
        return
    members = set(model["gene_sets"]["HALLMARK_E2F_TARGETS"])
    keep = [j for j, g in enumerate(genes) if g not in members]
    with pytest.raises(kit.ScoringError, match="E2F"):
        kit.features([genes[j] for j in keep], matrix[:, keep], model)


@pytest.mark.parametrize(
    "line, message",
    [("S000\t-1\t0", "Nonpositive"), ("S000\t1\t2", "Event"), ("X\t1\t0", "match")],
)
def test_outcome_table_fails_closed(tmp_path, model, line, message):
    samples, genes, matrix, time, event = synthetic_cohort(model, n=5, seed=7)
    _, out = write_tables(tmp_path, samples, genes, matrix, time, event)
    rows = out.read_text().splitlines()
    rows[1] = line
    out.write_text("\n".join(rows) + "\n")
    with pytest.raises(kit.ScoringError, match=message):
        kit.read_outcomes(out, samples)


def test_duplicate_symbols_collapse_by_median(tmp_path):
    path = tmp_path / "e.tsv"
    path.write_text("g\tA\tB\nX\t1\t5\nX\t3\t1\nX\t2\t9\nY\t0\t0\n")
    samples, genes, matrix = kit.read_expression(path)
    assert samples == ["A", "B"] and genes == ["X", "Y"]
    assert matrix[:, 0].tolist() == [2.0, 5.0]


def test_precision_calibration_and_reproduction():
    b, mu = precision.calibrate(0.7, 0.35, 99)
    assert b > 0 and mu > 0
    text = precision.PRECISION.read_text()
    rows = text.strip().splitlines()
    assert len(rows) == 1 + len(precision.PLAN["precision_true_c"]) * len(
        precision.PLAN["precision_events"]
    )
    found = precision.minimum(text)
    assert found[0.65, 0.1] == 60 and found[0.7, 0.1] == 40


def test_cross_platform_comparison_reports_float_drift_only(model):
    fresh = json.loads(json.dumps(model))
    fresh["weights"][0] *= 1 + 5e-12
    diff, where = frozen.largest_difference(model, fresh)
    assert 0 < diff <= frozen.RELATIVE and where == "model.weights[0]"
    fresh["weights"][0] *= 1 + 1e-6
    assert frozen.largest_difference(model, fresh)[0] > frozen.RELATIVE
    changed = json.loads(json.dumps(model))
    changed["gene_sets"]["HALLMARK_E2F_TARGETS"][0] = "NOT_A_GENE"
    with pytest.raises(ValueError, match="Value changed"):
        frozen.largest_difference(model, changed)
