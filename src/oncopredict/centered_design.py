"""Disjoint generator and encoder columns for a purely synthetic transfer study."""

import csv
import hashlib
import io
import json
from dataclasses import dataclass

import numpy as np

from .cohort import ROOT, require
from .foundation import CHECKS, LOSSES, pathway_indices
from .foundation_model import REPORTS, prepare
from .foundation_sources import digest, verify_plan

CONFIG = ROOT / "configs/centered.json"
PROTOCOL = ROOT / "docs/centered_protocol.md"
PLAN = json.loads(CONFIG.read_text())
LOCK = {
    CONFIG: "fd49174e3e9f31e5cfac70e800b3df1f6f85c1bef0379d24dae434af8161fb0b",
    PROTOCOL: "0347ff67e90356ae9585eea97569505f83b2b103d7d80b844a871fe11eb7c59d",
    CHECKS: PLAN["foundation_checks_sha256"],
    LOSSES: PLAN["foundation_loss_sha256"],
}
WORLDS = tuple(PLAN["worlds"])
BUDGETS = tuple(PLAN["budgets"])
N = PLAN["training"]
SIZES = tuple((N * b + 99) // 100 for b in BUDGETS)
AT = BUDGETS.index(PLAN["comparison_budget"])
SHUFFLES = tuple(f"shuffle{i + 1}" for i in range(len(PLAN["shuffle_seeds"])))
SHIFT_MODELS = ("rav", *SHUFFLES, "mean")
MODELS = ("rav", *SHUFFLES, "pca", "hallmark", "gaussian", "mean")
DESIGN = REPORTS / "centered_design.json"
COUNTS = REPORTS / "centered_counts.csv"
SHIFT = REPORTS / "centered_shift_counts.csv"


def verify_scope():
    verify_plan()
    for path, expected in LOCK.items():
        require(digest(path) == expected, f"Changed Step 21 prerequisite {path.name}")
    evidence = json.loads(CHECKS.read_text())
    require(
        PLAN["scope"] == "synthetic_survival_only"
        and PLAN["patient_scoring"] is PLAN["external_scoring"] is False
        and evidence["patient_scoring"] is evidence["external_scoring"] is False
        and not any(evidence["gates"].values())
        and evidence["patient_models_fitted"] == 0,
        "Simulation only",
    )


def remove_mean(x):
    return x - x.mean(axis=1, keepdims=True)


def directions(matrix, *, principal=False):
    """Two orthogonal, unit-length, zero-sum columns with deterministic signs."""
    x = matrix - matrix.mean(axis=0)
    if principal:
        length = np.linalg.norm(x, axis=0)
        require((length > 1e-12).all(), "Constant generator axis")
        x /= length
        eig, v = np.linalg.eigh(x.T @ x)
        require(eig[-2] > 1e-12, "Need two generator components")
        d = (x @ v[:, -2:])[:, ::-1] / np.sqrt(eig[-2:][::-1])
        d *= np.sign(d[np.argmax(abs(d), axis=0), np.arange(2)])
    else:
        require(x.shape[1] == 2, "Expected a pair of directions")
        d, r = np.linalg.qr(x, mode="reduced")
        require((np.abs(np.diag(r)) > 1e-12).all(), "Aliased directions")
        d *= np.sign(np.diag(r))
    require(
        np.max(abs(d.sum(axis=0))) < PLAN["tolerance"]
        and np.max(abs(d.T @ d - np.eye(2))) < PLAN["tolerance"],
        "Direction geometry",
    )
    return d


def axis_split():
    cut = PLAN["generator_columns"]
    order = np.random.default_rng(PLAN["axis_seed"]).permutation(cut + PLAN["encoder_columns"])
    return order[:cut], order[cut:]


def permutations(p):
    return tuple(np.random.default_rng(seed).permutation(p) for seed in PLAN["shuffle_seeds"])


def array_hash(order):
    return hashlib.sha256(np.asarray(order, dtype="<i8").tobytes()).hexdigest()


@dataclass
class Design:
    encoder: np.ndarray
    groups: tuple
    bases: dict
    permutations: tuple
    gaussian: np.ndarray


def build():
    verify_scope()
    original = prepare()
    require(
        original.checks == json.loads(CHECKS.read_text()) and original.losses == LOSSES.read_text(),
        "Earlier platform evidence changed",
    )
    axes = [
        row["axis"]
        for row in csv.DictReader(io.StringIO(original.losses))
        if row["source_pass"] == "1"
    ]
    p, m = original.weights.shape
    require((p, m) == (9683, 861) and len(axes) == m, "Unexpected matched matrix")
    generate, predict = axis_split()
    require(sorted([*generate, *predict]) == list(range(m)), "Generator and encoder overlap")
    symbols = [original.symbols[i] for i in original.indices]
    groups = tuple(pathway_indices(symbols))
    membership = np.zeros((p, 2))
    for k, ids in enumerate(groups):
        membership[ids, k] = 1
    related = directions(original.weights[:, generate], principal=True)
    unrelated = np.random.default_rng(PLAN["random_basis_seed"]).normal(size=(p, 2))
    bases = {
        "reserved": related,
        "pathway": directions(membership),
        "unrelated": directions(unrelated),
        "no_gene": related,
    }
    encoder = np.ascontiguousarray(original.weights[:, predict])
    shuffles = permutations(p)
    digests = [array_hash(x) for x in shuffles]
    require(
        len(set(digests)) == len(SHUFFLES) and array_hash(np.arange(p)) not in digests,
        "Repeated permutation",
    )
    gaussian = np.random.default_rng(PLAN["projection_seed"]).normal(size=(p, 2))
    record = {
        "scope": PLAN["scope"],
        "patient_scoring": False,
        "external_scoring": False,
        "checkpoint": original.checks["checkpoint"],
        "matched_genes": p,
        "generator_axes": [axes[i] for i in generate],
        "encoder_axes": [axes[i] for i in predict],
        "permutation_hashes": digests,
        "pathway_sizes": [len(k) for k in groups],
        "locked_files": {str(path.relative_to(ROOT)): value for path, value in LOCK.items()},
        "max_squared_cosine_with_mean_below_1e_16": all(
            float(np.max(np.square(d.sum(axis=0)) / p)) < 1e-16 for d in bases.values()
        ),
    }
    require(record["max_squared_cosine_with_mean_below_1e_16"], "Common shift in generator")
    return Design(encoder, groups, bases, shuffles, gaussian), record


@dataclass
class Draw:
    noise: np.ndarray
    factors: np.ndarray
    time: np.ndarray
    event: np.ndarray


def draw(index, p):
    """Independent train/test streams. Outcomes are paired over all four expression worlds."""
    require(0 <= index < PLAN["cohorts"], "Unplanned replicate")

    def sample(split, n):
        def stream(key):
            return np.random.default_rng([PLAN["seed"], index, split, key])

        factors = stream(0).normal(size=(n, 5))
        eta = factors[:, :2] @ PLAN["risk_coefficients"]
        event = stream(1).exponential(size=n) * np.exp(-eta)
        censor = stream(2).exponential(scale=PLAN["censor_mean"], size=n)
        return (stream(3).normal(size=(n, p)), factors, np.minimum(event, censor), event <= censor)

    train, test = sample(0, N), sample(1, PLAN["test"])
    noise, factors, time, event = (np.concatenate(pair) for pair in zip(train, test, strict=True))
    return Draw(remove_mean(noise), factors, time, event)


def offset(factors, rho):
    """Coefficient of the constant unit vector. Divide by sqrt(p) for the profile mean."""
    require(abs(rho) <= 1, "Invalid correlation")
    coeff = np.array(PLAN["risk_coefficients"])
    z = factors[:, :2] @ (coeff / np.linalg.norm(coeff))
    return PLAN["shift_strength"] * (rho * z + np.sqrt(1 - rho * rho) * factors[:, 4])


def conditions():
    for rho in PLAN["correlations"]:
        yield rho, (rho, 0.0, -rho) if rho else (0.0,)


def residual_inputs(factors, world):
    require(world in WORLDS, "Unexpected setting")
    return PLAN["signal_strength"] * (factors[:, 2:4] if world == "no_gene" else factors[:, :2])
