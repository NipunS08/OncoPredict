"""Small offline fixtures. No biological profiles, checkpoint, network or optional reader."""

import io
import json

import numpy as np
import pytest

from oncopredict import cohort
from oncopredict import foundation as sim
from oncopredict import foundation_model as model
from oncopredict import foundation_offset as offset
from oncopredict import foundation_report as report
from oncopredict import foundation_sources as sources
from oncopredict.survival import fit


def test_pinned_local_scope():
    sources.verify_plan()
    assert sources.PLAN["external_scoring"] is False
    assert sources.FILES[sources.PLAN["checkpoint"]]["url"].endswith("generation=1646769943723076")
    assert json.loads(sim.CHECKS.read_text())["gates"] == {
        "axis_coverage": False,
        "gene_coverage": False,
    }


def test_bad_hash_never_replaces_existing_data(tmp_path, monkeypatch):
    path = tmp_path / "local"
    record = {"sha256": "bad", "url": "https://example.invalid/"}
    monkeypatch.setattr(sources, "urlopen", lambda *a, **kw: io.BytesIO(b"download"))
    with pytest.raises(ValueError, match="Upstream"):
        sources.ensure(path, record, True)
    assert not list(tmp_path.iterdir())
    path.write_text("old")
    with pytest.raises(ValueError, match="Changed input"):
        sources.ensure(path, record, True)
    assert path.read_text() == "old"


def test_symbol_intersection_in_model_order():
    i, j = model.align(["D", "B", "Z", "A"], ["A", "B", "C", "D"])
    assert i.tolist() == [3, 1, 0]
    assert j.tolist() == [0, 1, 3]
    for observed, ref in [(["X"], ["B"]), (["B", "B"], ["B"]), (["B"], ["B", "B"])]:
        with pytest.raises(ValueError):
            model.align(observed, ref)


def test_summed_squares_not_absolute_weights_or_symbol_count():
    _, _, loss, keep, stats = model.coverage(
        ["A", "D"], ["A", "B", "C"], np.array([[2.0, 1.0], [1.0, 1.0], [0.0, 1.0]])
    )
    assert loss == pytest.approx([0.2, 2 / 3])
    assert keep.tolist() == [True, False]
    assert stats["matched"] == stats["axes_pass"] == 1
    with pytest.raises(ValueError, match="Empty loading"):
        model.coverage(["A"], ["A"], np.array([[0.0]]))


def test_hand_projection_for_both_package_conventions():
    x = np.array([[1.0, 0.0, 4.0], [2.0, 2.0, 4.0], [3.0, 1.0, 4.0]])
    weights = np.array([[1.0, 2.0], [2.0, -1.0], [0.0, 2.0]])
    centered = np.array([[-3.0, -1.0], [2.0, -1.0], [1.0, 2.0]])
    a, b = model.example_scores(x, weights)
    np.testing.assert_allclose(a, centered / np.sqrt([7, 3]))
    np.testing.assert_allclose(b, centered / [np.sqrt(5), 3])
    with pytest.raises(ValueError, match="Constant"):
        model.example_scores(np.ones_like(x), weights)


def test_train_only_sd_excludes_constant_even_if_held_out_variable():
    tr = np.array([[1.0, 3.0, 1.0], [3.0, 1.0, 1.0], [2.0, 2.0, 1.0]])
    x, y = model.scaled_axes(tr, np.array([[4.0, 0.0, 300.0]]))
    assert x.shape == (3, 2)
    np.testing.assert_allclose(x.std(axis=0, ddof=1), 1)
    np.testing.assert_allclose(y, [[2.0, -2.0]])


@pytest.mark.parametrize("name", sim.MODELS)
def test_changing_one_test_profile_preserves_fit_and_other_scores(name):
    rng = np.random.default_rng(201)
    x = rng.normal(size=(62, 2 if name in ("hallmark", "gaussian") else 15))
    a, b = model.compress(x[:41], x[41:], name)
    x[41] *= 300
    c, d = model.compress(x[:41], x[41:], name)
    np.testing.assert_array_equal(a, c)
    np.testing.assert_allclose(b[1:], d[1:])
    assert not np.allclose(b[0], d[0])
    t = np.arange(1, 42)
    f = fit(a, t, t % 2 == 1)
    g = fit(c, t, t % 2 == 1)
    assert not f.reason and not g.reason
    np.testing.assert_allclose(f.predict(b[1:]), g.predict(d[1:]))


def test_direct_centering_reconstruction():
    rng = np.random.default_rng(202)
    x = rng.normal(size=(62, 14))
    w = rng.normal(size=(14, 6))
    assert model.projection_checks(x, w, x @ w)["held_out_invariance"]
    corrupted = x @ w
    corrupted[-1, 0] += 0.01
    with pytest.raises(ValueError, match="reconstruction"):
        model.projection_checks(x, w, corrupted)


def test_generated_study_disjoint_seeds_and_no_human_calls(monkeypatch):
    def fail(*args, **kwargs):
        pytest.fail("Unexpected biological or outcome input")

    for attr in ["load", "sources", "read_matrix", "map_genes"]:
        monkeypatch.setattr(cohort, attr, fail)
    basis = np.random.default_rng(2000).normal(size=(12, 4))
    x, labels = sim.generate(49, basis)
    y, again = sim.generate(49, basis)
    fresh, different = sim.generate(50, basis)
    assert x.shape == (62, 12) and not np.array_equal(x, fresh)
    assert min(offset.COHORTS) == sim.SIM["cohorts"]
    np.testing.assert_array_equal(x, y)
    assert tuple(labels) == sim.SETTINGS
    for key, (t, d) in labels.items():
        assert (t > 0).all() and d.dtype == bool
        np.testing.assert_array_equal(t, again[key][0])
        assert not np.array_equal(t, different[key][0])


def test_fallback_refuses_eligible_or_external_design():
    for patient, external, passed in [
        (True, False, False),
        (False, True, False),
        (False, False, True),
    ]:
        design = model.Design(
            [],
            np.array([]),
            np.empty((0, 0)),
            {"patient_scoring": patient, "external_scoring": external, "gates": {"ok": passed}},
            "",
        )
        with pytest.raises(ValueError, match="fallback"):
            next(sim.experiments(design))


def test_basis_is_fixed_and_unit_length():
    rng = np.random.default_rng(12)
    indices = np.array([0, 1, 3, 5, 7, 8])
    basis = sim.signal_basis(10, indices, rng.normal(size=(6, 4)), [[1, 2], [3, 4, 6]])
    np.testing.assert_allclose(basis[:, :2].T @ basis[:, :2], np.eye(2), atol=1e-12)
    assert (basis[np.argmax(abs(basis), axis=0), range(4)] > 0).all()
    np.testing.assert_allclose(np.linalg.norm(basis, axis=0), np.ones(4))
    assert not basis[[2, 4, 6, 9], :2].any()


def test_shuffling_keeps_overall_offset_but_centered_response_is_invariant():
    rng = np.random.default_rng(22)
    x = rng.normal(size=(5, 10))
    w = rng.normal(size=(10, 4))
    shuffled = w[rng.permutation(10)]
    a = offset.contrasts(x, w, shuffled, check=True)
    shift = np.arange(5)[:, None]
    b = offset.contrasts(x + shift, w, shuffled, check=True)
    for name in ("rav", "shuffled"):
        np.testing.assert_allclose(b[name] - a[name], shift * w.sum(axis=0))
        np.testing.assert_allclose(a["centered_" + name], b["centered_" + name])
    with pytest.raises(ValueError, match="identity"):
        offset.contrasts(x, w, shuffled + 1, check=True)


def test_offset_projection_sanity():
    geometry = offset.diagnostics(np.array([[1.0, 1.0], [1.0, -1.0]]))
    assert geometry["first"] == 1 and geometry["second"] == 0
    assert geometry["risk_direction"] == pytest.approx(0.49 / 0.65)


def test_fold_replay_keeps_every_review_and_boundary():
    rng = np.random.default_rng(231)
    raw = {
        name: rng.normal(size=(62, 2 if name in ("hallmark", "gaussian") else 8))
        for name in sim.MODELS
    }
    time = np.arange(1, 63)
    event = (time % 3) == 1
    counts = sim.fold_counts(raw, time, event, 3101, 0, np.arange(41), np.arange(41, 62))
    assert counts.shape == (5, 2, 5, 7, 5)
    assert np.all(counts[..., 2] == [3, 5, 9, 17, 25, 33, 41])
    np.testing.assert_array_equal(counts[:, 0, :, :3], counts[:, 1, :, :3])
    assert np.all(counts[:, :, :, -1, :] == counts[0, 0, :, -1, :])
    assert np.all(counts[..., 3] == counts[:, :, 0:1, :, 3])
    with pytest.raises(ValueError, match="Overlapping"):
        sim.fold_counts(raw, time, event, 3101, 0, np.arange(41), np.arange(40, 62))


def test_aggregate_rows_require_valid_order_denominator_and_numerator():
    for bad in [
        ["0", "1", "0", "9", "2", "2"],
        ["0", "31", "15", "9", "2", "2"],
        ["1", "1", "1", "9", "2", "2"],
    ]:
        with pytest.raises(ValueError):
            report.scores(iter([bad]), [(0,)])
    assert report.scores(iter([["0", "3", "3", "9", "0", "3"]]), [(0,)])[0, 0] == 0.5


def test_paired_comparison_uses_cohorts():
    x = np.array([0.4, 0.5, 0.6, 0.7])
    n, _, _, delta, se, low, high = report.paired(x, x - 0.125)
    assert n == 4
    assert [delta, se, low, high] == pytest.approx([0.125, 0, 0.125, 0.125])
