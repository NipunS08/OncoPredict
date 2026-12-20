"""Matched perturbations of the Step 11 nonlinear simulation. No assay data."""

import json
from dataclasses import dataclass

import numpy as np

from .pretraining import require
from .simulation import strict_c
from .synthetic import ROOT, SPLITS

CFG = ROOT / "configs/adaptivity.json"
PLAN = json.loads(CFG.read_text())
SCENARIOS = tuple(f"{j:03b}" for j in range(8))


@dataclass(frozen=True)
class Pool:
    x: np.ndarray
    time: np.ndarray
    event: np.ndarray
    truth: np.ndarray
    censor: np.ndarray
    rare: np.ndarray


def make_pool(split, seed, scenario):
    """Reproduce nonlinear v1 (streams 0, 1, 4, 5) and add isolated perturbations."""
    require(split in ("target_train", "target_test"), "Unknown target split")
    require(type(seed) is int and 0 <= seed < 2**32, "Invalid seed")
    require(scenario in SCENARIOS, "Unknown scenario")
    n = SPLITS[split]
    index = list(SPLITS).index(split)

    def stream(k):
        return np.random.default_rng([seed, index, k])

    latent = stream(0).normal(size=(n, 8))
    x = 0.7 * np.repeat(latent, 8, axis=1) + np.sqrt(1 - 0.7**2) * stream(1).normal(size=(n, 64))
    a, b, c, d = latent[:, :4].T
    eta = 0.7 * a - 0.4 * b + 0.8 * np.tanh(c) * np.tanh(d)
    rare = np.zeros(n, dtype=bool)
    if scenario[2] == "1":
        rare = stream(12).random(n) < PLAN["rare_probability"]
        x[rare, -8:] += PLAN["rare_shift"]
        eta[rare] += PLAN["rare_log_hazard"]
    if scenario[0] == "1":
        sd = PLAN["noise_sd"]
        x = (x + sd * stream(10).normal(size=x.shape)) / np.sqrt(1 + sd**2)
    truth = stream(4).exponential(size=n) * np.exp(-eta)
    censor = stream(5).exponential(scale=0.45, size=n)
    if scenario[1] == "1":
        censor /= 1 + np.exp(PLAN["selectivity"] * a)
    return Pool(x.round(7), np.minimum(truth, censor), truth <= censor, truth, censor, rare)


def truth_scores(truth, scores):
    """All pairs in the simulated complete test follow-up, with half credit for ties."""
    require(len(np.unique(truth)) == len(truth), "Tied simulated event times")
    return strict_c(truth, np.ones(len(truth), dtype=bool), scores)


def subgroup_scores(truth, mask, scores, *, overall=None):
    """Partition all true pairs. Derive the between-group numerator by subtraction."""
    truth, mask, scores = map(np.asarray, (truth, mask, scores))
    n = len(truth)
    require(
        truth.shape == mask.shape == (n,)
        and mask.dtype == bool
        and scores.ndim == 2
        and scores.shape[1] == n
        and np.isfinite(truth).all()
        and np.isfinite(scores).all()
        and 2 <= mask.sum() <= n - 2,
        "Invalid subgroup or fewer than two test rows in either group",
    )
    if overall is None:
        overall = truth_scores(truth, scores)
    else:
        overall = np.asarray(overall)
        require(len(np.unique(truth)) == n, "Tied simulated event times")
        require(
            overall.shape == (scores.shape[0],) and np.all((0 <= overall) & (overall <= 1)),
            "Invalid overall concordance",
        )
    a = truth_scores(truth[mask], scores[:, mask])
    b = truth_scores(truth[~mask], scores[:, ~mask])
    k = int(mask.sum())
    # Twice the credited pairs is integral even with tied predictions.
    total = np.rint(overall * n * (n - 1))
    within_a = np.rint(a * k * (k - 1))
    within_b = np.rint(b * (n - k) * (n - k - 1))
    cross = (total - within_a - within_b) / (2 * k * (n - k))
    require(np.all((cross >= 0) & (cross <= 1)), "Invalid pair decomposition")
    return a, b, cross
