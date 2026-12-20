"""Source-only model freeze and prediction for a two-feature synthetic rehearsal."""

import hashlib
import json

import numpy as np

from .acquisition import Vault, kernel
from .benchmark import BUDGET, SPEC, permutation, replay, sizes
from .cohort import require

SCHEMA = "oncopredict.synthetic.review.v1"
POLICIES = ("random", "coverage", "diversity", "order")
LEVELS = (40, 60, 80)
NAMES = tuple(f"{p}_{b}" for p in POLICIES for b in LEVELS) + ("full",)
STARTS = tuple(SPEC["starts"])
N = 62


def checksum(frozen):
    """Detect accidental edits to any field. This is not proof of authorship."""
    body = {k: v for k, v in frozen.items() if k != "sha256"}
    raw = json.dumps(body, allow_nan=False, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(raw.encode("utf-8")).hexdigest()


def features(x):
    x = np.asarray(x, dtype=float)
    require(
        x.ndim == 2 and x.shape[1] == 2 and len(x) > 0 and np.isfinite(x).all(),
        "Expected a finite nonempty matrix with two features",
    )
    return x


def freeze(x, time, event, seed):
    """Fit the locked policies without seeing a target cohort. Log totals across starts."""
    x = features(x)
    time = np.asarray(time, dtype=float)
    event = np.asarray(event)
    require(len(x) == N and time.shape == event.shape == (N,), "Expected 62 aligned source records")
    require(np.isfinite(time).all() and (time > 0).all(), "Invalid source duration")
    require(np.isin(event, [0, 1]).all(), "Expected binary event status")
    event = event.astype(bool)
    require(isinstance(seed, (int, np.integer)) and seed >= 0, "Expected a nonnegative seed")
    seed = int(seed)

    # Retain the exact population moments used by survival.standardize.
    center = np.average(x, axis=0)
    scale = np.sqrt(np.average((x - center) ** 2, axis=0))
    scale[scale < 1e-12] = 1.0
    z = (x - center) / scale
    k = kernel(z)
    budgets = sizes(N)
    coefficients = np.zeros((len(NAMES), len(STARTS), 2))
    logs = {
        name: {
            "fits": 0,
            "failures": 0,
            "paid": 0,
            "events": 0,
            "fallback_reviews": 0,
            "adaptive_reviews": 0,
        }
        for name in NAMES
    }
    full = None
    for j, start in enumerate(STARTS):
        perm = permutation(N, seed, start, 0)
        for policy in POLICIES:
            # A linear Cox score evaluated on the standard basis is exactly beta.
            beta, ledger, order = replay(
                policy,
                z,
                np.eye(2),
                k,
                None,
                Vault(time, event),
                perm,
                np.random.default_rng([seed, start, 0, 738]),
                SPEC["ridge"],
            )
            require(sorted(order) == list(range(N)), "Missing or repeated source review")
            require(
                np.array_equal(order[: budgets[2]], perm[: budgets[2]]), "Initial reviews differ"
            )
            require(np.isfinite(beta).all(), "Nonfinite model coefficient")
            if full is None:
                full = beta[-1].copy()
            require(np.array_equal(beta[-1], full), "Full review mismatch")
            fallback = 0
            for i, item in enumerate(ledger):
                level = item["budget"]
                require(level == BUDGET[i] and item["paid"] == budgets[i], "Review cost mismatch")
                fallback += item["policy_fallback"]
                if level in LEVELS:
                    name = f"{policy}_{level}"
                elif level == 100 and policy == "random":
                    # The four replays also check that all canonical full fits agree.
                    name = "full"
                else:
                    continue
                coefficients[NAMES.index(name), j] = beta[i]
                log = logs[name]
                log["fits"] += 1
                log["failures"] += int(bool(item["fit_failure"]))
                log["paid"] += item["paid"]
                log["events"] += item["events"]
                if policy == "order":
                    log["adaptive_reviews"] += int(item["paid"] - budgets[2])
                    log["fallback_reviews"] += fallback
    require(all(log["fits"] == len(STARTS) for log in logs.values()), "Missing model")
    frozen = {
        "schema": SCHEMA,
        "names": list(NAMES),
        "starts": list(STARTS),
        "seed": seed,
        "center": center.tolist(),
        "scale": scale.tolist(),
        "coefficients": coefficients.tolist(),
        "logs": logs,
    }
    frozen["sha256"] = checksum(frozen)
    return frozen


def predict(frozen, target_x):
    """Return log-relative risk indexed by method, start and target row."""
    require(
        isinstance(frozen, dict) and frozen.get("sha256") == checksum(frozen),
        "Frozen model checksum mismatch",
    )
    require(
        frozen.get("schema") == SCHEMA
        and frozen.get("names") == list(NAMES)
        and frozen.get("starts") == list(STARTS),
        "Incompatible frozen model schema",
    )
    beta = np.asarray(frozen["coefficients"], dtype=float)
    center = np.asarray(frozen["center"], dtype=float)
    scale = np.asarray(frozen["scale"], dtype=float)
    require(
        beta.shape == (len(NAMES), len(STARTS), 2) and np.isfinite(beta).all(),
        "Invalid frozen coefficients",
    )
    require(
        center.shape == scale.shape == (2,)
        and np.isfinite(center).all()
        and np.isfinite(scale).all()
        and (scale > 0).all(),
        "Invalid frozen scaling",
    )
    require(np.all(beta[-1] == beta[-1, 0]), "Full review differs across starts")
    z = (features(target_x) - center) / scale
    # Keep the reduction order fixed even if a row is scored alone.
    scores = np.einsum("msd,td->mst", beta, z, optimize=False)
    require(np.isfinite(scores).all(), "Nonfinite target prediction")
    return scores
