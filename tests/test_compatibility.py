import csv
import gzip

import numpy as np
import pytest

from oncopredict.benchmark import SPEC
from oncopredict.compatibility import compare_orders, full_weighted
from oncopredict.compatibility_verify import QUANTITIES, verify_draws
from oncopredict.resampling import full_signal
from oncopredict.shared_genes import (
    META_COLS,
    Expression,
    Reference,
    candidate_universes,
    collapse,
    coverage_ok,
    read_tissue,
    sha,
    shift,
    target_file,
)


def test_within_specimen_median_and_gates():
    x = collapse(
        ["A", "A", "B", "C", "D"],
        np.array([[1.0, np.nan], [3.0, 4.0], [5.0, 6.0], [np.nan, np.nan], [-105.0, 1.0]]),
        -100,
    )
    assert x.genes == ("A", "B", "C", "D")
    np.testing.assert_allclose(x.matrix, [[2, 5, np.nan, -105], [4, 6, np.nan, 1]], equal_nan=True)
    pools = candidate_universes(("A", "B", "C", "D", "E"), x)
    assert pools["common"] == ({"A", "B", "D"}, {"A", "B", "D"})
    assert pools["membership"] == ({"A", "B", "C", "D", "E"}, {"A", "B", "D"})
    assert pools["unique"][0] == {"B", "D"}
    assert pools["unflagged"][0] == {"A", "B"}
    assert coverage_ok([140, 140], [200, 200])
    assert not coverage_ok([139, 200], [200, 200])
    assert not coverage_ok([19, 150], [20, 200])


def test_frozen_gene_transform_and_midrank():
    ref = Reference(("A", "B", "C"), (("A", "B"), ("C",)))
    x = Expression(("C", "B", "Q", "A"), np.array([[7.0, 4.0, -5, 4.0], [3.0, 3.0, -3.0, 3.0]]))
    z = ref.transform(x)
    np.testing.assert_allclose(z, [[-0.25, 0.5], [0, 0]])
    np.testing.assert_array_equal(z[:1], ref.transform(Expression(x.genes, x.matrix[:1])))
    np.testing.assert_array_equal(z, ref.transform(Expression(x.genes, 3 * x.matrix + 10)))
    raw = ref.encode()
    assert Reference.decode(raw, sha(raw.encode())) == ref
    with pytest.raises(ValueError, match="digest"):
        Reference.decode(raw + " ", sha(raw.encode()))


def test_frozen_reference_never_adapts():
    r = Reference(("a", "b", "c"), (("a",), ("b",)))
    for genes, x in [
        (("a", "b"), np.array([[1.0, 2.0]])),
        (("a", "b", "b"), np.array([[1.0, 2.0, 3.0]])),
        (("a", "b", "c"), np.array([[1.0, 2.0, np.nan]])),
    ]:
        with pytest.raises(ValueError):
            r.transform(Expression(genes, x))


def write_tissue(path, names, rows):
    with gzip.open(path, "wt") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(META_COLS + names)
        for gene, *xs in rows:
            writer.writerow(["na"] * 4 + [gene] + ["na"] * 3 + xs)


def test_strip_leaky_headers_and_reverse_columns(tmp_path):
    p = tmp_path / "a.txt.gz"
    q = tmp_path / "b.txt.gz"
    rows = [["A", 2, 4, 8], ["B", 7, 2, 2], ["C", 5, 3, 4], ["B", "NA", 2, 4]]
    write_tissue(p, ["P-A", "P-B", "N-C"], rows)
    write_tissue(q, ["m", "y", "v"], [[s, *reversed(v)] for s, *v in reversed(rows)])
    a = read_tissue(p, 3, len(rows))
    b = read_tissue(q, 3, len(rows))
    assert candidate_universes(a.genes, a) == candidate_universes(a.genes, b)
    r = Reference(("A", "B", "C"), (("A",), ("B", "C")))
    np.testing.assert_array_equal(r.transform(a), r.transform(b)[::-1])
    assert "P-A" not in str(a)
    assert "N-C" not in r.encode()


@pytest.mark.parametrize("value", ["nan", "inf", "-inf", ""])
def test_reject_unexpected_measurements(tmp_path, value):
    p = tmp_path / "bad.gz"
    write_tissue(p, ["x", "y"], [["A", 1, value]])
    with pytest.raises(ValueError):
        read_tissue(p, 2, 1)


def test_reject_duplicate_library_headers(tmp_path):
    p = tmp_path / "bad.gz"
    write_tissue(p, ["dup", "dup"], [["A", 1, 3]])
    with pytest.raises(ValueError, match="columns"):
        read_tissue(p, 2, 1)


def test_order_comparison_detects_changed_patient_sets_and_control():
    keys = [(1, 0, 1, p) for p in ["coverage", "random"]]
    ids = list(range(10))
    old = {k: ([11], ids) for k in keys}
    changed = [0, 1, 4, 5, 2, 3, 6, 7, 8, 9]
    new = old.copy()
    new[keys[0]] = ([11], changed)
    checks = compare_orders(old, new)
    assert checks["mean_intersection"] == [1.0, 1.0, 1.0, 0.5, 1.0, 1.0, 1.0]
    assert checks["identical_sets"] == [1, 1, 1, 0, 1, 1, 1]
    new[keys[1]] = ([11], changed)
    with pytest.raises(ValueError, match="random"):
        compare_orders(old, new)


def test_weighted_replay_without_duplicate_draws():
    rng = np.random.default_rng(SPEC["bootstrap_seed"])
    x = rng.normal(size=(45, 2))
    times = rng.integers(1, 12, len(x))
    events = np.arange(len(x)) % 2 == 0
    assert full_weighted(x, times, events, np.ones(len(x), int)) == pytest.approx(
        full_signal(x, times, events), abs=1e-12
    )


def test_shift_is_only_aggregate_and_invariant_to_order():
    x = np.array([[1.0, 2.0], [3.0, 4.0], [2.0, 9.0]])
    y = np.array([[0.0, 1.0], [1.0, 15.0]])
    d = shift(x, y)
    assert shift(x, y[::-1]) == d
    assert [v["outside_source_range"] for v in d.values()] == [1, 2]
    assert all(isinstance(v, (int, float)) for k in d.values() for v in k.values())


@pytest.mark.parametrize(
    ("override", "value"),
    [
        ("reference_file", "clinical.csv"),
        ("external_predictions_allowed", True),
        ("external_outcomes_allowed", True),
    ],
)
def test_target_permissions_cannot_be_widened(monkeypatch, override, value):
    from oncopredict.shared_genes import RULES

    monkeypatch.setitem(RULES, override, value)
    with pytest.raises(ValueError, match="Unapproved|prohibits"):
        target_file()


def test_verify_draws_rejects_mispaired_results_and_stale_bounds():
    row = {
        "draw": 0,
        "distinct": 1,
        "events": 1,
        "original_gain": 0.125,
        "common_gain": 0.25,
        "original_full": 0.75,
        "common_full": 0.5,
        "delta_gain": 0.125,
        "delta_full": -0.25,
    }
    summary = {
        "attempts": 2,
        "valid": 1,
        "mean_distinct": 1.0,
        "intervals": {k: [row[k], row[k]] for k in QUANTITIES},
    }
    events = np.array([True])
    verify_draws([row, None], summary, events, [[1, 1, 0.125]])
    with pytest.raises(ValueError, match="draw mismatch"):
        verify_draws([None, row], summary, events)
    with pytest.raises(ValueError, match="paired difference"):
        verify_draws([dict(row, delta_gain=0.0), None], summary, events)
    with pytest.raises(ValueError, match="Prior bootstrap"):
        verify_draws([row, None], summary, events, [[1, 1, 0.25]])
    summary["intervals"]["delta_full"][0] = -0.5
    with pytest.raises(ValueError, match="delta_full limits"):
        verify_draws([row, None], summary, events)
