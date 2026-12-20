"""Step 21 checks on constructed designs and exported aggregates. No checkpoint or patient data."""

import csv
import importlib.util
import shutil
from itertools import pairwise
from pathlib import Path

import numpy as np
import pytest

from oncopredict import centered as study
from oncopredict import centered_design as design
from oncopredict import centered_report as report
from oncopredict.foundation_sources import digest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("audit_centered", ROOT / "scripts/audit_centered.py")
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)


def small_design(p=40, m=6, seed=3):
    rng = np.random.default_rng(seed)
    bases = {w: design.directions(rng.normal(size=(p, 2))) for w in design.WORLDS}
    perms = tuple(rng.permutation(p) for _ in design.SHUFFLES)
    groups = (np.arange(0, 10), np.arange(10, 25))
    return design.Design(rng.normal(size=(p, m)), groups, bases, perms, rng.normal(size=(p, 2)))


def test_locked_simulation_scope():
    for path, expected in design.LOCK.items():
        assert digest(path) == expected
    assert design.PLAN["patient_scoring"] is design.PLAN["external_scoring"] is False
    assert design.SIZES == (4, 7, 13, 25, 38, 50, 62)
    assert design.SIZES[design.AT] == 38


def test_directions_are_centered_orthonormal_and_signed():
    rng = np.random.default_rng(0)
    pair = design.directions(rng.normal(size=(50, 2)))
    principal = design.directions(rng.normal(size=(50, 9)), principal=True)
    for d in (pair, principal):
        assert np.allclose(d.sum(axis=0), 0, atol=1e-10)
        assert np.allclose(d.T @ d, np.eye(2), atol=1e-10)
    largest = principal[np.argmax(abs(principal), axis=0), [0, 1]]
    assert (largest > 0).all()
    with pytest.raises(ValueError):
        design.directions(np.ones((50, 2)))


def test_axis_split_and_permutations_are_fixed_and_disjoint():
    generate, predict = design.axis_split()
    assert len(generate) == 287 and len(predict) == 574
    assert sorted([*generate, *predict]) == list(range(861))
    assert np.array_equal(design.axis_split()[0], generate)
    hashes = {design.array_hash(x) for x in design.permutations(100)}
    assert len(hashes) == 5 and design.array_hash(np.arange(100)) not in hashes


def test_outcomes_are_shared_across_gene_count_and_streams_are_independent():
    a, b = design.draw(4, 30), design.draw(4, 60)
    assert np.array_equal(a.time, b.time) and np.array_equal(a.event, b.event)
    assert np.allclose(a.noise.mean(axis=1), 0, atol=1e-12)
    other = design.draw(5, 30)
    assert not np.array_equal(a.time, other.time)
    assert a.time.shape == (design.N + design.PLAN["test"],)
    with pytest.raises(ValueError):
        design.draw(design.PLAN["cohorts"], 30)


def test_shift_correlation_and_conditions():
    factors = np.random.default_rng(1).normal(size=(200_000, 5))
    coeff = np.array(design.PLAN["risk_coefficients"])
    z = factors[:, :2] @ coeff / np.linalg.norm(coeff)
    for rho in (0.0, 0.4, -0.8):
        shift = design.offset(factors, rho)
        assert np.corrcoef(shift, z)[0, 1] == pytest.approx(rho, abs=0.01)
        assert shift.std() == pytest.approx(design.PLAN["shift_strength"], rel=0.01)
    assert list(design.conditions()) == [
        (0.0, (0.0,)),
        (0.4, (0.4, 0.0, -0.4)),
        (0.8, (0.8, 0.0, -0.8)),
    ]
    assert np.array_equal(design.residual_inputs(factors[:3], "no_gene"), 5 * factors[:3, 2:4])


def test_factorized_projection_matches_direct_and_removes_shift():
    d = small_design()
    sample = design.draw(0, len(d.encoder))
    seen = []
    for world, residual, axes in study.projected_inputs(d, sample):
        seen.append(world)
        study.check_projections(d, sample, residual, axes)
        for j, name in enumerate(study.AXES):
            w = d.encoder if j == 0 else d.encoder[d.permutations[j - 1]]
            assert np.allclose(residual @ w, axes[name], atol=1e-9)
    assert tuple(seen) == design.WORLDS


def test_reviews_are_nested_and_reject_repeated_records():
    sample = design.draw(2, 5)
    order = np.random.default_rng(9).permutation(design.N)
    paid = study.reviews(sample.time[: design.N], sample.event[: design.N], order)
    assert [len(x.ids) for x in paid] == list(design.SIZES)
    for small, large in pairwise(paid):
        assert set(small.ids) <= set(large.ids)
    bad = order.copy()
    bad[1] = bad[0]
    with pytest.raises(ValueError):
        study.reviews(sample.time[: design.N], sample.event[: design.N], bad)


def test_summaries_reproduce_and_independent_audit_agrees():
    files, _, decisions = report.analyze()
    for path, text in files.items():
        assert path.read_text() == text
    assert sorted(audit.audit()) == sorted(w for w, ok in decisions.items() if ok)


def copy_inputs(tmp_path):
    for name in (
        audit.CONFIG,
        audit.CHECKS,
        audit.LOSSES,
        "docs/centered_protocol.md",
        *(f"reports/centered_{n}.json" for n in ("design",)),
        *(
            f"reports/centered_{n}.csv"
            for n in ("counts", "shift_counts", "curves", "shifts", "contrasts")
        ),
    ):
        (tmp_path / name).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(ROOT / name, tmp_path / name)
    return tmp_path


@pytest.mark.parametrize(
    "name, column, value",
    [("contrasts", "passed", "1"), ("contrasts", "delta", "0.5"), ("curves", "mean_c", "0.9")],
)
def test_audit_rejects_altered_summaries(tmp_path, name, column, value):
    root = copy_inputs(tmp_path)
    path = root / f"reports/centered_{name}.csv"
    with path.open(newline="") as f:
        rows = list(csv.reader(f))
    target = rows[0].index(column)
    row = next(r for r in rows[1:] if r[target] != value)
    row[target] = value
    with path.open("w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows(rows)
    with pytest.raises(ValueError, match="Step 21 audit failed"):
        audit.audit(root)


def test_audit_rejects_missing_count_row(tmp_path):
    root = copy_inputs(tmp_path)
    path = root / "reports/centered_counts.csv"
    lines = path.read_text().splitlines(keepends=True)
    path.write_text("".join(lines[:-1]))
    with pytest.raises(ValueError, match="missing"):
        audit.audit(root)
