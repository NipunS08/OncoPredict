"""Synthetic fixtures for the single fixed extension of the enrichment experiment."""

import pytest

from oncopredict import budget_precision as p


def rows():
    return [
        {
            "scenario": "enrichment",
            "n": 42,
            "rep": rep,
            "rate": 1.5,
            "train": tr,
            "test": te,
            "train_events": 14,
            "test_events": 850,
            "fallback_reviews": 2,
            "full": 0.65,
            "random": 0.62,
            "coverage": 0.63 + 0.04 * (rep - 200),
            "order": 0.64,
            "diversity": 0.61,
            "full_failed": 0,
            **{k + "_failed": 0 for k in p.study.POLICIES},
            **{k + "_events": 10 for k in p.study.POLICIES},
        }
        for rep in (200, 201)
        for tr, te in p.CELLS
    ]


def test_extension_is_paired_by_cell_and_replicate():
    table = rows()
    p.check(table, 200, 202, 1.5)
    result = p.summarize(table)
    assert result["draws"] == 2 and result["contrasts"] == 32
    assert result["max_mcse"] == pytest.approx(0.02)
    assert result["above_target"] == 12
    for setting in result["settings"]:
        c = setting["contrasts"]
        assert c["coverage_minus_full"]["mean"] == pytest.approx(0)
        assert c["coverage_minus_full"]["mcse"] == pytest.approx(0.02)
        assert c["order_minus_coverage"]["mean"] == pytest.approx(-0.01)
        assert c["coverage_minus_random"]["mean"] == pytest.approx(0.03)


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("rep", 199),
        ("test", "selected"),
        ("train_events", 12),
        ("test_events", 700),
        ("full_failed", 1),
    ],
)
def test_extension_rejects_reused_indices_or_broken_pairs(field, value):
    table = rows()
    table[0][field] = value
    with pytest.raises(ValueError):
        p.check(table, 200, 202, 1.5)
