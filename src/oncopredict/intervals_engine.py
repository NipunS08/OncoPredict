"""Build and validate a local accelerator for the Step 7 synthetic simulation."""

import ctypes
import hashlib
import os
import platform
import subprocess
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np

from .benchmark import SPEC, permutation, split_indices
from .cohort import ROOT, require

SOURCE = Path(__file__).with_suffix(".cpp")
CACHE = ROOT / ".cache" / "intervals"
FLAGS = ["-std=c++17", "-O3", "-ffp-contract=off", "-fPIC", "-shared", "-Wall", "-Wextra"]


@lru_cache
def library_path():
    token = hashlib.sha256(SOURCE.read_bytes() + str(FLAGS).encode()).hexdigest()[:20]
    return CACHE / f"eval-{platform.machine()}-{token}.so"


def build():
    """Only a local C++17 compiler and the standard library are required."""
    CACHE.mkdir(mode=0o700, parents=True, exist_ok=True)
    flags = FLAGS.copy()
    if platform.system() == "Darwin":
        # Some hosts have a newer, linker-incompatible beta SDK alongside the default.
        default = Path("/Library/Developer/CommandLineTools/SDKs/MacOSX.sdk")
        if default.is_dir():
            flags.extend(["-isysroot", str(default)])
    target = library_path()
    tmp = target.with_suffix(f".{os.getpid()}.tmp")
    subprocess.run([os.environ.get("CXX", "c++"), *flags, SOURCE, "-o", tmp], check=True)
    tmp.replace(target)
    print(f"Built {target.relative_to(ROOT)}")


@lru_cache
def _engine():
    require(library_path().is_file(), "Run make intervals-engine first")
    require(
        SPEC["folds"] == 3
        and len(SPEC["partitions"]) == 10
        and len(SPEC["starts"]) == 5
        and SPEC["ridge"] == 1.0
        and SPEC["budgets"] == [5, 10, 20, 40, 60, 80, 100]
        and SPEC["area_weights"] == {"40": 0.25, "60": 0.5, "80": 0.25},
        "Step 7 requires the original study design",
    )
    func = ctypes.CDLL(str(library_path())).intervals_eval
    integer = np.ctypeslib.ndpointer(np.int32, flags=("C_CONTIGUOUS", "ALIGNED"))
    real = np.ctypeslib.ndpointer(np.float64, flags=("C_CONTIGUOUS", "ALIGNED"))
    func.argtypes = [
        ctypes.c_int,
        real,
        real,
        integer,
        integer,
        integer,
        integer,
        real,
        integer,
        ctypes.c_double,
    ]
    func.restype = ctypes.c_int
    return func


@lru_cache(maxsize=128)
def _perms(n):
    perms = np.zeros((10, 3, 5, n), np.int32)
    for p, seed in enumerate(SPEC["partitions"]):
        for f in range(3):
            size = n - (n + 2 - f) // 3
            for j, start in enumerate(SPEC["starts"]):
                perms[p, f, j, :size] = permutation(size, seed, start, f)
    return perms


@lru_cache(maxsize=2048)
def _templates(n, first_count):
    """StratifiedKFold shuffles within each class in first-appearance order."""
    labels = np.arange(n) < first_count
    codes = np.empty((10, n), np.int32)
    for p, seed in enumerate(SPEC["partitions"]):
        for f, (_, test) in enumerate(split_indices(labels, seed)):
            codes[p, test] = f
    return codes


def _folds(d):
    first = d == d[0]
    order = np.r_[np.flatnonzero(first), np.flatnonzero(~first)]
    codes = np.empty((10, len(d)), np.int32)
    codes[:, order] = _templates(len(d), int(first.sum()))
    return codes


def estimate(x, t, d, weights, *, strict=False):
    """Compute C100, C40/60/80 by policy and failure counts for one distinct pool."""
    n = len(t)
    x = np.require(x, dtype=np.float64, requirements=["C", "A"])
    t = np.require(t, dtype=np.float64, requirements=["C", "A"])
    d = np.asarray(d)
    weights = np.asarray(weights)
    require(
        0 < n <= 512
        and x.shape == (n, 2)
        and d.shape == t.shape == weights.shape == (n,)
        and d.dtype == np.bool_
        and np.isfinite(x).all()
        and np.isfinite(t).all()
        and np.issubdtype(weights.dtype, np.integer)
        and (weights > 0).all()
        and (weights <= 512).all(),
        "Invalid simulation inputs",
    )
    if min(d.sum(), (~d).sum()) < 3:
        return None
    result = np.zeros(7)
    failures = np.zeros(7, dtype=np.int32)
    rc = _engine()(
        n,
        x,
        t,
        d.astype(np.int32),
        weights.astype(np.int32),
        _folds(d),
        _perms(n),
        result,
        failures,
        0.0 if strict else 1e-12,
    )
    if rc == -2:
        from .intervals_python import reference_estimate

        recovered = reference_estimate(x, t, d, weights, strict=strict)
        print("Step 7 completed a full Python optimizer retry", file=sys.stderr, flush=True)
        return recovered
    require(rc >= 0, f"Numerical or design error {rc} in Step 7 fit")
    if not rc:
        return None
    require(np.all((result >= 0) & (result <= 1 + 1e-12)), "Invalid concordance")
    return {
        "full": float(result[0]),
        "random": result[1:4].tolist(),
        "coverage": result[4:7].tolist(),
        "fit_fallbacks": failures.tolist(),
    }


if __name__ == "__main__":
    build()
