"""Independent checks of matching, feature isolation and metric conventions."""

import numpy as np
from scipy.optimize import check_grad

from oncopredict.comparators import (
    SVM,
    classification_counts,
    classification_metrics,
    classifiers,
    cox_loss,
    matched_sets,
    project,
    strata,
)
from oncopredict.survival import risk_design


def test_matching_preserves_sizes_overlap_and_expression_bins():
    train = np.random.default_rng(7).normal(size=(14, 3000))
    sets = [np.arange(19), np.arange(11, 31)]
    bins = strata(train)
    first = list(matched_sets(train, sets, 44, count=3))
    repeat = list(matched_sets(train, sets, 44, count=3))
    for pair, again in zip(first, repeat):
        assert np.intersect1d(*pair).size == 8
        assert not np.intersect1d(np.concatenate(pair), np.concatenate(sets)).size
        for genes, control, duplicate in zip(sets, pair, again):
            assert len(np.unique(control)) == len(genes)
            np.testing.assert_array_equal(bins[genes], bins[control])
            np.testing.assert_array_equal(control, duplicate)


def test_training_pca_invariant_to_test_profiles():
    rng = np.random.default_rng(9)
    train, test = rng.normal(size=(12, 56)), rng.normal(size=(5, 56))
    a, b = project(train, test)
    a2, b2 = project(train, np.vstack((test, test * 100)))
    np.testing.assert_allclose(a, a2)
    np.testing.assert_allclose(b, b2[:5])
    _, _, vt = np.linalg.svd(train - train.mean(axis=0), full_matrices=False)
    expected = (test - train.mean(axis=0)) @ vt[:2].T
    np.testing.assert_allclose(b @ b.T, expected @ expected.T)


def test_tied_cox_mlp_gradient():
    rng = np.random.default_rng(5)
    event = np.array([True, True, False, True, False])
    design = risk_design(np.array([1, 1, 1, 3, 5]), event)
    x = rng.normal(size=(5, 2))
    error = check_grad(
        lambda p: cox_loss(p, x, design, event)[0],
        lambda p: cox_loss(p, x, design, event)[1],
        rng.normal(size=16),
    )
    assert error < 1e-6


def test_binary_known_status_ties_and_missing_precision():
    y = np.array([1, 0, -1, 0])
    result = classification_metrics(classification_counts(y, np.array([0.3, 0.3, 1.0, 0.2])))
    assert result["counts"] == [0, 0, 2, 1]
    assert result["Precision"] is None
    assert result["F1"] == 0
    assert result["AUROC"] == 0.75
    assert result["AP"] == 0.5
    assert np.isclose(result["Brier"], (0.49 + 0.09 + 0.04) / 3)
    result = classification_metrics(classification_counts(y * 0, np.ones(4), True), True)
    assert result["Brier"] is result["AUROC"] is result["AP"] is None


def test_few_positives_fall_back_using_only_known_status():
    x = np.ones((12, 2))
    target = np.array([1] * 4 + [0] * 5 + [-1] * 3)
    scores, fallback = classifiers(x, target, x[:2], 533)
    assert fallback
    for name, pred in scores.items():
        np.testing.assert_allclose(pred, 5 / 11 - (0.5 if name == SVM else 0))


def test_random_average_precision_matches_exhaustive_rankings():
    from itertools import combinations

    from sklearn.metrics import average_precision_score

    from oncopredict.comparators import random_ap

    values = []
    for positions in combinations(range(6), 2):
        y = np.zeros(6)
        y[list(positions)] = 1
        values.append(average_precision_score(y, np.arange(6)))
    assert np.isclose(random_ap(4, 2), np.mean(values))
    assert random_ap(4, 0) is None


def test_calibration_uses_known_outcomes_only_and_respects_boundaries():
    from oncopredict.comparators import calibration_bins

    actual = calibration_bins(np.array([0, 0, 1, 1, -1]), np.array([0, 0.2, 0.5, 1.0, 0.3]))
    np.testing.assert_allclose(actual, [[1, 0, 0], [1, 0.2, 0], [2, 1.5, 2]])
