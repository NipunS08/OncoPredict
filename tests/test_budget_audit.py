"""Synthetic, source-only checks for paired acquisition ledgers."""

import json
from types import SimpleNamespace

import numpy as np
import pytest

from oncopredict.benchmark import SPEC, run
from oncopredict.budget_audit import POLICIES, audit, doubled_credit, held_out_pairs, overlap


@pytest.fixture(scope="module")
def ledgers(tmp_path_factory):
    folder = tmp_path_factory.mktemp("source")
    rng = np.random.default_rng(168)
    data = SimpleNamespace(time=rng.integers(1, 15, 32).astype(float), event=np.arange(32) % 2 == 0)
    x = rng.normal(size=(len(data.time), 2))
    expected, rows = {}, {}
    for ref, z in [("original", x), ("common", x + rng.normal(size=x.shape) / 2)]:
        path = folder / f"{ref}.jsonl"
        expected[ref] = run(
            z, data.time, data.event, np.zeros(len(x)), POLICIES, [332], [6, 7], save=path
        )
        rows[ref] = path.read_text().splitlines()
    return data, rows, expected


@pytest.fixture
def experiment(ledgers, monkeypatch, tmp_path):
    monkeypatch.setitem(SPEC, "partitions", [332])
    monkeypatch.setitem(SPEC, "starts", [6, 7])
    data, rows, expected = ledgers
    folder = tmp_path / "study"
    folder.mkdir()
    for ref, lines in rows.items():
        # Inputs may be independently ordered.
        (folder / f"{ref}.jsonl").write_text("\n".join(reversed(lines)) + "\n")
    return folder, data, expected


def test_ordered_pair_direction_and_strict_ties():
    t = np.array([5, 2, 2, 1])
    d = np.array([False, True, False, False])
    pairs = held_out_pairs(t, d)
    assert pairs.tolist() == [[1], [0]]
    values = np.array([[1, 2, 3, 4], [0, 0, 0, 0], [1, 0, 0, 0]])
    assert doubled_credit(values, pairs).tolist() == [2, 1, 0]
    assert held_out_pairs(t, ~np.ones_like(d)).shape == (2, 0)


def test_overlap_excludes_forced_prefix_and_ignores_order():
    a = [0, 1, 2, 3, 4, 5]
    assert overlap(a, [0, 1, 3, 2, 4, 5], 2, 4) == (1, 1, 1)
    assert overlap(a, [0, 1, 5, 4, 3, 2], 2, 4) == (0.5, 0, 0)
    with pytest.raises(ValueError, match="prefix"):
        overlap(a, a[::-1], 2, 4)


def test_all_aggregate_values_and_prior_link(experiment):
    folder, data, expected = experiment
    checks = audit(folder, data)
    json.dumps(checks, allow_nan=False)
    assert checks["trajectories"] == 6
    assert checks["linked"] == {"original": 0, "common": 0}
    assert checks["between"]["random"] == {"overlap": 1, "tail": 1, "identical": 6}
    # Two folds of 21, one of 22. Both have 5 forced reviews, followed by 8 or 9 more.
    assert checks["eligible60"] == 2 * (8 + 8 + 9)
    assert checks["chance_tail"] == pytest.approx((8 / 16 + 8 / 16 + 9 / 17) / 3)
    for ref, result in expected.items():
        actual = [json.loads(s) for s in (folder / f"{ref}.jsonl").read_text().splitlines()]
        order = [row for row in actual if row["policy"] == "order"]
        assert checks["fallback60"][ref] == sum(
            step["policy_fallback"]
            for row in order
            for step in row["ledger"]
            if step["budget"] <= 60
        )
        for p, metrics in result["policies"].items():
            np.testing.assert_allclose(
                checks["curves"][ref][p], metrics["curve"], atol=1e-12, rtol=0
            )
            np.testing.assert_allclose(np.array(checks["events"][ref][p]) / 6, metrics["events"])
            np.testing.assert_allclose(
                np.array(checks["failed"][ref][p]) / 6, metrics["fit_failure_rate"]
            )
            assert checks["paid"][ref][p][4] == 80
    prior = folder.parent / "adaptive.jsonl"
    prior.write_bytes((folder / "original.jsonl").read_bytes())
    common = folder.parent / "compatibility/common.jsonl"
    common.parent.mkdir()
    common.write_bytes((folder / "common.jsonl").read_bytes())
    assert audit(folder, data)["linked"] == {"original": 24, "common": 12}
    prior.write_text("")
    with pytest.raises(ValueError, match="Prior"):
        audit(folder, data)


@pytest.mark.parametrize(
    "defect, message",
    [
        ("duplicate", "Duplicate"),
        ("missing", "Unmatched"),
        ("holdout", "Held-out"),
        ("repeat", "Training pool"),
        ("prefix", "initial prefix"),
        ("random", "random order"),
        ("full", "Full score"),
        ("paid", "review cost"),
        ("events", "event count"),
        ("fallback", "fallback"),
        ("nan", "Invalid scores"),
        ("failed", "tied zero"),
    ],
)
def test_invalid_trajectories_are_rejected(experiment, defect, message):
    folder, data, _ = experiment
    path = folder / "common.jsonl"
    rows = [json.loads(line) for line in path.read_text().splitlines()]
    policy = "random" if defect == "random" else "order"
    row = next(r for r in rows if r["policy"] == policy)
    if defect == "duplicate":
        rows.append(row)
    elif defect == "missing":
        rows.remove(row)
    elif defect == "holdout":
        row["test"].reverse()
    elif defect == "repeat":
        row["order"][-1] = row["order"][0]
    elif defect == "prefix":
        row["order"][:2] = reversed(row["order"][:2])
    elif defect == "random":
        row["order"][-2:] = reversed(row["order"][-2:])
    elif defect == "full":
        row["scores"][-1][0] += 0.1
    elif defect in {"paid", "events"}:
        row["ledger"][4][defect] += 1
    elif defect == "fallback":
        row["ledger"][4]["policy_fallback"] = 100
    elif defect == "nan":
        row["scores"][4][0] = float("nan")
    elif defect == "failed":
        row["scores"][0][0] = 1
    path.write_text("".join(json.dumps(r) + "\n" for r in rows))
    with pytest.raises(ValueError, match=message):
        audit(folder, data)
