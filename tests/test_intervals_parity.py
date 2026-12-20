"""Compare Step 7's accelerated estimator with the original Python building blocks."""

import numpy as np
import pytest

from oncopredict.acquisition import cover_sequence, kernel
from oncopredict.benchmark import SPEC, permutation, sizes, split_indices
from oncopredict.resampling import paired
from oncopredict.survival import fit, standardize, strict_pairs


def stable_cover(k, perm, prefix, mass, limit):
    selected = perm[:prefix].tolist()
    while len(selected) < limit:
        candidates = perm[~np.isin(perm, selected)]
        current = k[:, selected].max(axis=1)
        gains = mass @ np.maximum(k[:, candidates] - current[:, None], 0)
        selected.append(candidates[np.flatnonzero(gains.max() - gains <= 1e-12)[0]])
    return np.asarray(selected)


def python_oracle(x, time, event, weights, selector=cover_sequence):
    """Expand held-out copies literally, crediting two, one or zero half-points per pair."""
    if min(event.sum(), (~event).sum()) < SPEC["folds"]:
        return None

    def score(chosen, train, a, b, i, j):
        take = np.sort(chosen)
        ids = train[take]
        model = fit(a[take], time[ids], event[ids], SPEC["ridge"], weights[ids])
        s = model.predict(b)
        credits = 2 * np.count_nonzero(s[i] > s[j]) + np.count_nonzero(s[i] == s[j])
        return credits, bool(model.reason)

    partitions = []
    starts = SPEC["starts"]
    failures = np.zeros(7, dtype=int)
    for seed in SPEC["partitions"]:
        half_points = np.zeros((len(starts), 7), dtype=int)
        pair_count = 0
        for fold, (train, test) in enumerate(split_indices(event, seed)):
            w = weights[train]
            expanded = np.repeat(test, weights[test])
            a, b = standardize(x[train], x[expanded], w)
            i, j, _ = strict_pairs(time[expanded], event[expanded])
            pair_count += len(i)
            k = kernel(a)
            prefix, *budgets = sizes(len(train))[2:6]

            full, failed = score(np.arange(len(train)), train, a, b, i, j)
            half_points[:, 0] += full
            failures[0] += len(starts) * failed
            for row, start in enumerate(starts):
                order = permutation(len(train), seed, start, fold)
                cover = selector(k, order, prefix, w / w.sum(), budgets[-1])
                for base, sequence in ((1, order), (4, cover)):
                    for col, n in enumerate(budgets, base):
                        points, failed = score(sequence[:n], train, a, b, i, j)
                        half_points[row, col] += points
                        failures[col] += int(failed)
        if not pair_count:
            return None
        partitions.append(half_points / (2 * pair_count))
    means = np.mean(partitions, axis=(0, 1))
    return {
        "full": means[0],
        "random": means[1:4],
        "coverage": means[4:7],
        "fit_fallbacks": failures,
    }


@pytest.fixture(
    scope="module", params=["baseline", "weighted", "many_events", "sparse", "constant"]
)
def example(request):
    n, events = {
        "baseline": (62, 21),
        "weighted": (37, 12),
        "many_events": (19, 15),
        "sparse": (12, 3),
        "constant": (14, 7),
    }[request.param]
    rng = np.random.default_rng([70831, n])
    x = rng.normal(size=(n, 2))
    event = rng.permutation(n) < events
    time = rng.exponential(size=n)
    weights = np.ones(n, dtype=int)
    if request.param == "baseline":
        # Exercise both possible first labels in the stratified splitter.
        event = np.roll(event, -int(np.flatnonzero(~event)[0]))
    else:
        event = np.roll(event, -int(np.flatnonzero(event)[0]))
        weights += rng.multinomial(62 - n, np.full(n, 1 / n))
        time = np.ceil(time * 3)
        if request.param == "sparse":
            # Every training fold has just two distinct events regardless of multiplicity.
            time = np.where(event, 1.0, 2.0)
        if request.param == "constant":
            # Exactly tied scores can occur even when a fit succeeds.
            x[:] = 1.0
            time = np.where(event, 1.0, 2.0)
    data = x, time, event, weights
    expected = python_oracle(*data)
    assert expected is not None
    return data, expected


def test_python_oracle_reproduces_original_area(example):
    data, expected = example
    diff = expected["coverage"] - expected["random"]
    assert paired(*data) == pytest.approx(diff @ [0.25, 0.5, 0.25], rel=0, abs=1e-12)
    if data[2].sum() == 3:
        assert expected["full"] == 0.5
        np.testing.assert_array_equal(expected["fit_fallbacks"], np.full(7, 150))
    if np.ptp(data[0]) == 0:
        assert expected["full"] == 0.5
        assert expected["fit_fallbacks"][0] == 0
        np.testing.assert_array_equal(expected["random"], expected["coverage"])


@pytest.fixture(scope="module")
def native():
    from oncopredict.intervals_engine import estimate, library_path

    if not library_path().is_file():
        pytest.skip("Step 7 native library has not been built")
    return estimate


def test_native_matches_all_python_checkpoints(native, example):
    data, original = example
    expected = python_oracle(*data, selector=stable_cover)
    actual = native(*data)
    assert actual is not None
    for key in ("full", "random", "coverage"):
        np.testing.assert_allclose(actual[key], expected[key], rtol=0, atol=1e-12)
    np.testing.assert_array_equal(actual["fit_fallbacks"], expected["fit_fallbacks"])
    for key in ("full", "random"):
        np.testing.assert_allclose(actual[key], original[key], rtol=0, atol=1e-12)
    if np.all(data[0] == 1.0) or data[2].sum() == 3:
        strict = native(*data, strict=True)
        np.testing.assert_allclose(strict["coverage"], original["coverage"], rtol=0, atol=1e-12)


@pytest.mark.parametrize("events", [2, 16, 8])
def test_native_rejects_unsupported_draws(native, events):
    n = 18
    x = np.random.default_rng(77321).normal(size=(n, 2))
    event = np.arange(n) < events
    # The balanced case has sufficient events but zero comparable pairs.
    time = np.ones(n) if events == 8 else np.arange(1, n + 1, dtype=float)
    data = x, time, event, np.full(n, 4)
    assert paired(*data) is None
    assert native(*data) is None


def test_intervals_optimizer_retry_on_observed_hard_draw(native, monkeypatch, capsys):
    from oncopredict import intervals, intervals_engine

    x, t, d = intervals.cohort(0, 62, 91, 2)
    sampled = intervals.stream(4, 0, 62, 91).integers(62, size=(414, 62))[-1]
    weights = np.bincount(sampled, minlength=62)
    data = [a[weights > 0] for a in (x, t, d, weights)]
    assert len(data[1]) == 38 and data[2].sum() == 11
    expected = python_oracle(*data, selector=stable_cover)
    actual = native(*data)
    # Force the same exit even on a platform whose Newton path happens to converge.
    monkeypatch.setattr(intervals_engine, "_engine", lambda: lambda *args: -2)
    repeated = native(*data)
    assert "Python optimizer retry" in capsys.readouterr().err
    for key in expected:
        np.testing.assert_allclose(actual[key], expected[key], rtol=0, atol=1e-12)
        np.testing.assert_allclose(repeated[key], expected[key], rtol=0, atol=1e-12)


@pytest.mark.parametrize("setting", range(4))
def test_parity_on_actual_generated_cohort_and_resample(native, setting):
    from oncopredict import intervals

    x, t, d = intervals.cohort(setting, 62, 0, 2)
    sampled = intervals.stream(4, setting, 62, 0).integers(62, size=62)
    for weights in (np.ones(62, int), np.bincount(sampled, minlength=62)):
        data = [a[weights > 0] for a in (x, t, d, weights)]
        expected = python_oracle(*data, selector=stable_cover)
        result = native(*data)
        for key in expected:
            np.testing.assert_allclose(result[key], expected[key], rtol=0, atol=1e-12)


@pytest.mark.parametrize("n", [124, 248])
def test_parity_larger_development_sizes(native, n):
    from oncopredict import intervals

    x, t, d = intervals.cohort(3, n, 0, 3)
    data = x, t, d, np.ones(n, dtype=int)
    expected = python_oracle(*data, selector=stable_cover)
    result = native(*data)
    for key in expected:
        np.testing.assert_allclose(result[key], expected[key], rtol=0, atol=1e-12)
