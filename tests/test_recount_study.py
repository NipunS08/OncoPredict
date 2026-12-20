"""Recount tests use fictional labels and scores only."""

import gzip
import math
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import pytest

spec = spec_from_file_location(
    "recount_study", Path(__file__).parents[1] / "scripts/recount_study.py"
)
rc = module_from_spec(spec)
spec.loader.exec_module(rc)


def test_baseline_metadata_order_and_late_exclusion(tmp_path):
    path = tmp_path / "series.gz"
    raw = (
        "!Sample_geo_accession\tb\ta\tc\n"
        "!Sample_characteristics_ch1\ttime of biopsy: biopsy at baseline"
        "\ttime of biopsy: biopsy at 3 months after inclusion\ttime of biopsy: biopsy at baseline\n"
        "!Sample_characteristics_ch1\toral cancer-free survival time (years): 3"
        "\toral cancer-free survival time (years): 4\toral cancer-free survival time (years): 1\n"
        "!Sample_characteristics_ch1\toutcome: no oral cancer development"
        "\toutcome: oral cancer development\toutcome: oral cancer development\n"
        "!series_matrix_table_begin\nID_REF\tc\ta\tb\n"
    )
    path.write_bytes(gzip.compress(raw.encode()))
    assert rc.baseline(path) == ([(3, False), (1, True)], 3, 2)
    for token, replacement in [
        ("ID_REF\tc", "ID_REF\tb"),
        ("(years): 3", "(years): nan"),
        ("outcome: no oral cancer development", "outcome: unresolved"),
    ]:
        path.write_bytes(gzip.compress(raw.replace(token, replacement).encode()))
        with pytest.raises(rc.Mismatch):
            rc.baseline(path)


def test_strict_pairs_ignore_censored_earlier_and_ties():
    # Only the event at time 2 against times 3 and 4 permits ordering.
    labels = [(1, False), (2, False), (3, False), (2, True), (4, True)]
    ids = [4, 1, 3, 0, 2]
    scores = [[0, 99, 1, 88, 1], [1, 99, 0, 88, 1], [1] * 5]
    assert rc.count_pairs(labels, ids, scores) == ([3, 0, 2], 2)
    assert rc.count_pairs(labels, [0, 1, 3], [[0, 0, 0]]) == ([0], 0)


def test_percentiles_and_area():
    assert rc.bounds([4]) == [4, 4]
    assert rc.bounds([40, 0]) == [1, 39]
    assert rc.bounds(range(1000)) == pytest.approx([24.975, 974.025])
    assert rc.area([0.4, 0.8, 0.4]) == pytest.approx(0.6)
    with pytest.raises(rc.Mismatch):
        rc.bounds([])
    with pytest.raises(rc.Mismatch):
        rc.bounds([math.nan])


def test_differences_are_paired_and_order_subset_is_explicit():
    rows = []
    for i in range(251):
        full = (i % 2) / 2
        r = {"full": full, "random": [0, full, 0], "coverage": [0, full + 0.05, 0]}
        if i < 250:
            r["order"] = full + 0.10
        rows.append({"draw": i, "original": r})
    assert rc.bounds(rc.paired(rows, "order", "original")["vs_coverage"]) == pytest.approx(
        [0.05, 0.05]
    )
    assert len(rc.paired(rows, "order", "original")["vs_full"]) == 250
    assert len(rc.paired(rows, "coverage", "original")["vs_full"]) == 251
    rows[-1]["original"]["order"] = 0.4
    with pytest.raises(rc.Mismatch, match="order scope"):
        rc.paired(rows, "order", "original")


def test_duplicate_trajectory_rejected(tmp_path):
    path = tmp_path / "example.jsonl"
    path.write_text('{"partition":1,"start":2,"fold":0,"policy":"random"}\n' * 2)
    with pytest.raises(rc.Mismatch, match="Duplicate"):
        rc.ledger(path)


@pytest.fixture
def trial(monkeypatch):
    monkeypatch.setattr(rc, "PARTITIONS", [1])
    monkeypatch.setattr(rc, "STARTS", [2])
    labels = [(1, True), (2, True), (3, False)] * 3
    rows = {}
    for fold in rc.FOLDS:
        test = list(range(3 * fold, 3 * fold + 3))
        order = [i for i in range(9) if i not in test]
        for p in rc.POLICIES:
            logs = []
            scores = []
            for b in rc.PERCENT:
                n = math.ceil(b * len(order) / 100)
                events = sum(labels[i][1] for i in order[:n])
                reason = "under_three_events" if events < 3 else ""
                logs.append({"budget": b, "paid": n, "events": events, "fit_failure": reason})
                scores.append([0, 0, 0] if reason else [2, 1, 0])
            rows[1, 2, fold, p] = {
                "test": test.copy(),
                "order": order.copy(),
                "scores": scores,
                "ledger": logs,
            }
    return rows, labels


def test_complete_matched_recount(trial):
    curves, pairs = rc.recount(*trial, {})
    assert pairs == [9]
    assert all(v == [0.5, 0.5, 0.5, 0.5, 1, 1, 1] for v in curves.values())


@pytest.mark.parametrize(
    "failure", ["overlap", "charge", "event", "fallback", "constant", "full", "prefix"]
)
def test_recount_rejects_inconsistent_ledger(trial, failure):
    rows, labels = trial
    row = rows[1, 2, 0, "coverage"]
    if failure == "overlap":
        row["order"][0] = row["test"][0]
    elif failure == "charge":
        row["ledger"][-1]["paid"] += 1
    elif failure == "event":
        row["ledger"][3]["events"] += 1
    elif failure == "fallback":
        row["ledger"][0]["fit_failure"] = ""
    elif failure == "constant":
        row["scores"][0][0] = 1
    elif failure == "full":
        row["scores"][-1][1] = 0
    else:
        row["order"][:2] = reversed(row["order"][:2])
    with pytest.raises(rc.Mismatch):
        rc.recount(rows, labels, {})
