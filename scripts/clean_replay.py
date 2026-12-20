"""Repeat the principal analyses in an empty temporary project, without network access."""

import argparse
import hashlib
import json
import os
import platform
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
INPUTS = (
    "uv.lock",
    "pyproject.toml",
    "data/sources.tsv",
    "data/raw/GPL6244.annot.gz",
    "data/raw/GSE26549_series_matrix.txt.gz",
    "data/raw/h.all.v2025.1.Hs.symbols.gmt",
    "configs/protocol.json",
    "docs/protocol.md",
    "configs/compatibility.json",
    "configs/budget.json",
    "docs/budget_protocol.md",
    "runs/compatibility/reference.json",
)
ARTIFACTS = (
    "runs/primary.jsonl",
    "runs/adaptive.jsonl",
    "runs/draws.json",
    "runs/budget/original.jsonl",
    "runs/budget/common.jsonl",
    "runs/budget/points.json",
    "runs/budget/bootstrap.json",
    "web/results.js",
)
SUMMARIES = ("primary", "adaptive", "sensitivity", "uncertainty")
LOG = ROOT / "runs/review/clean_replay.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def without_runtime(path):
    data = json.loads(path.read_text())
    data.pop("seconds")
    if path.stem == "uncertainty":
        data.pop("workers")
    return data


def snapshot():
    inputs = list(INPUTS) + [
        f"src/oncopredict/{m}.py"
        for m in (
            "__init__",
            "acquisition",
            "benchmark",
            "budget",
            "budget_resampling",
            "cohort",
            "report",
            "resampling",
            "shared_genes",
            "survival",
        )
    ]
    return {
        "inputs": {name: sha(ROOT / name) for name in inputs},
        "script": sha(Path(__file__)),
        "expected": {name: sha(ROOT / name) for name in ARTIFACTS},
        "other": {name: sha(ROOT / f"runs/{name}.json") for name in SUMMARIES},
    }


def reproduce(workers):
    before = snapshot()
    cache = ROOT / ".cache"
    cache.mkdir(mode=0o700, exist_ok=True)
    env = {k: v for k, v in os.environ.items() if k in ("PATH", "HOME", "LANG", "TMPDIR", "LC_ALL")}
    env.update(
        UV_OFFLINE="1",
        UV_CACHE_DIR=str(cache / "uv"),
        UV_LINK_MODE="copy",
        UV_PYTHON_DOWNLOADS="never",
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
        PYTHONNOUSERSITE="1",
        PYTHONPATH="src",
    )
    with TemporaryDirectory(prefix="replay-", dir=cache) as folder:
        dest = Path(folder)
        (dest / "web").mkdir()
        for name, digest in before["inputs"].items():
            path = dest / name
            path.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(ROOT / name, path)
            if sha(path) != digest:
                raise ValueError(f"Changed input {name}")
        subprocess.run(
            ["uv", "sync", "--locked", "--offline", "--python", "3.12"],
            cwd=dest,
            env=env,
            check=True,
        )
        python = str(dest / ".venv/bin/python")
        version = subprocess.check_output(
            [python, "--version"], cwd=dest, env=env, text=True
        ).strip()

        def launch(module, *args):
            subprocess.run(
                [python, "-m", "oncopredict." + module, *args], cwd=dest, env=env, check=True
            )

        launch("benchmark", "--mode", "primary")
        launch("benchmark", "--mode", "sensitivity")
        with ThreadPoolExecutor(max_workers=min(2, workers)) as pool:
            earlier = pool.submit(launch, "benchmark", "--mode", "adaptive")
            later = pool.submit(launch, "resampling", "--workers", str(max(1, workers - 1)))
            earlier.result()
            later.result()
        launch("report")
        for name in SUMMARIES:
            path = f"runs/{name}.json"
            if without_runtime(dest / path) != without_runtime(ROOT / path):
                raise ValueError(f"Summary mismatch in {name}")
        print("Original benchmark, resampling and sensitivity summaries reproduced.", flush=True)
        launch("budget", "--workers", str(workers))
        launch("budget_resampling", "--workers", str(workers))
        actual = {name: sha(dest / name) for name in ARTIFACTS}
        if actual != before["expected"] or snapshot() != before:
            raise ValueError("Replay or source artifacts changed. Compare hashes before reporting.")
    payload = {
        "snapshot": before,
        "recomputed": actual,
        "summaries": list(SUMMARIES),
        "python": version,
        "system": platform.system(),
        "machine": platform.machine(),
        "workers": workers,
        "same_machine": True,
        "human_review": False,
    }
    LOG.parent.mkdir(parents=True, exist_ok=True, mode=0o700)
    LOG.write_text(json.dumps(payload, sort_keys=True, indent=2) + "\n")
    print(f"Matched {len(actual)} files byte for byte and {len(SUMMARIES)} numerical summaries.")


def verify():
    payload = json.loads(LOG.read_text())
    current = snapshot()
    if (
        payload["snapshot"] != current
        or payload["recomputed"] != current["expected"]
        or payload["summaries"] != list(SUMMARIES)
        or payload["human_review"] is not False
    ):
        raise ValueError("Stale clean replay record. Run make review-replay.")
    print("Prior same-machine replay still matches the current inputs and results.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("Workers must be positive")
    if args.verify:
        verify()
    else:
        reproduce(args.workers)
