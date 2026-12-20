"""Fast, synthetic-only checks for the fixed 60% versus 100% stress study."""

import csv

import numpy as np
import pytest

from oncopredict import budget_simulation as sim
from oncopredict.acquisition import Vault, kernel
from oncopredict.benchmark import replay, sizes
from oncopredict.simulation import SCENARIOS, calibrate, sample
from oncopredict.survival import standardize


@pytest.mark.parametrize("n", [42, 60])
def test_truncated_acquisitions_match_full_benchmark(n):
    rng = np.random.default_rng(42)
    x, xt = standardize(rng.normal(size=(n, 2)), rng.normal(size=(15, 2)))
    times = rng.exponential(size=n)
    events = rng.random(n) < 0.72
    perm = rng.permutation(n)
    k = kernel(x)
    checkpoint = sizes(n)[4]
    full_risks = []
    for name in sim.POLICIES:
        vault = Vault(times, events)
        score, failed, observed, fallback = sim.review(
            name, x, xt, k, vault, perm, np.random.default_rng(35)
        )
        all_scores, ledger, ids = replay(
            name, x, xt, k, None, Vault(times, events), perm, np.random.default_rng(35)
        )
        assert vault.paid == ids[:checkpoint]
        assert failed == bool(ledger[4]["fit_failure"])
        assert observed == ledger[4]["events"]
        assert fallback == sum(step["policy_fallback"] for step in ledger[3:5])
        np.testing.assert_array_equal(score, all_scores[4])
        full_risks.append(all_scores[-1])
    for score in full_risks[1:]:
        np.testing.assert_array_equal(score, full_risks[0])


def test_all_censored_train_keeps_constant_risk_and_counts_fallback():
    n = 42
    rng = np.random.default_rng(7)
    x = rng.normal(size=(n, 2))
    k = kernel(x)
    perm = rng.permutation(n)
    paid = []
    for policy in ("order", "coverage"):
        vault = Vault(np.arange(n) + 1, np.zeros(n, bool))
        score, failed, observed, fallback = sim.review(policy, x, x[:6], k, vault, perm, rng)
        assert failed == 1 and observed == 0 and np.all(score == 0)
        assert fallback == (17 if policy == "order" else 0)
        paid.append(vault.paid)
    assert paid[0] == paid[1]


def test_crossed_enrichment_fits_one_full_model_per_pool(monkeypatch):
    scenario = next(s for s in SCENARIOS if s.name == "enrichment")
    job = (scenario, calibrate(scenario), 42, 10, 220)
    original = sim.fit
    sizes_seen = []

    def record(x, t, d, penalty):
        sizes_seen.append(len(t))
        return original(x, t, d, penalty)

    monkeypatch.setattr(sim, "fit", record)
    rows = sim.trial(job)
    assert sizes_seen == [42, 42]
    assert [(r["train"], r["test"]) for r in rows] == [
        ("source", "source"),
        ("source", "selected"),
        ("selected", "source"),
        ("selected", "selected"),
    ]
    assert rows == sim.trial(job)
    assert rows[0]["test_events"] == rows[2]["test_events"]
    assert rows[1]["test_events"] == rows[3]["test_events"]
    assert rows[0]["train_events"] == rows[1]["train_events"]
    assert rows[2]["train_events"] == rows[3]["train_events"]
    # Reconstruct the source stream independently so stream or target swaps fail.
    rng = np.random.default_rng([sim.SEED, 4, SCENARIOS.index(scenario), 42, 10, 10])
    _, _, d = sample(rng, 220, scenario, job[1])
    assert d.sum() == rows[0]["test_events"]


def mock_rows():
    rows = []
    for name in sim.NAMES:
        for n in sim.POOLS:
            for i in range(2):
                for tr in sim.populations(name):
                    for te in sim.populations(name):
                        row = {
                            "scenario": name,
                            "n": n,
                            "rep": i,
                            "train": tr,
                            "test": te,
                            "train_events": 20,
                            "test_events": 40,
                            "rate": 1.0,
                            "full": 0.65,
                            "full_failed": 0,
                            "fallback_reviews": 3,
                        }
                        for policy in sim.POLICIES:
                            row[policy + "_events"] = 13
                            row[policy + "_failed"] = 0
                        row.update(
                            random=0.60, coverage=(0.61, 0.65)[i], order=0.63, diversity=0.64
                        )
                        rows.append(row)
    return rows


def test_csv_roundtrip_and_paired_summary(tmp_path):
    rows = mock_rows()
    path = tmp_path / "fixture.csv"
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    decoded = sim.read_csv(path)
    assert decoded == rows
    result = sim.summarize(decoded, reps=2, test_size=80)
    assert len(result["settings"]) == 20 and result["paired_contrasts"] == 160
    first = result["settings"][0]
    coverage = first["policies"]["coverage"]
    assert coverage["vs_full"]["mean"] == pytest.approx(-0.02)
    assert coverage["vs_full"]["mcse"] == pytest.approx(0.02)
    assert coverage["loss_gt_002"] == 0.5
    assert coverage["vs_random"]["mean"] == pytest.approx(0.03)
    assert first["order_minus_coverage"]["mean"] == pytest.approx(0)
    assert first["order_fallback_rate"] == pytest.approx(3 / 17)
    assert "†" in sim.report(result)
    assert "enrichment source → selected" in sim.report(result)


@pytest.mark.parametrize(
    "problem", ["missing", "duplicate", "bad_fail", "bad_test", "bad_train", "budget"]
)
def test_summary_rejects_inconsistent_paired_design(problem):
    rows = mock_rows()
    if problem == "missing":
        rows.pop()
    elif problem == "duplicate":
        rows.append(rows[-1])
    elif problem == "bad_fail":
        rows[0]["full_failed"] = 1
    elif problem == "bad_test":
        rows[-1]["test_events"] += 1
    elif problem == "bad_train":
        rows[-1]["train_events"] += 1
    elif problem == "budget":
        rows[0]["fallback_reviews"] = 18
    with pytest.raises(ValueError):
        sim.summarize(rows, reps=2, test_size=80)
