"""Step 4. Matched four-policy learning curves on GSE26549 only."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from .benchmark import SPEC, fingerprint, run
from .cohort import BASE, BIOPSY, ROOT, load, map_genes, read_matrix, require, sources
from .shared_genes import Expression, Reference, sha

PLAN = json.loads((ROOT / "configs/budget.json").read_text())
POLICIES = tuple(PLAN["policies"])
REFS = ("original", "common")
OUT = ROOT / "runs/budget"
FROZEN = ROOT / "runs/compatibility/reference.json"


def inputs():
    """Read only the original primary inputs and the signed-off symbol list."""
    require(PLAN["source"] == "GSE26549" and not PLAN["external_scoring"], "Source-only study")
    require(POLICIES == ("random", "coverage", "diversity", "order"), "Policy drift")
    require(FROZEN.is_file(), "Generate the fixed Step 3 reference first")
    frozen = Reference.decode(FROZEN.read_text(), PLAN["reference_sha256"])
    data = load()
    paths = sources()
    meta, probes, values = read_matrix(paths["GSE26549_series_matrix.txt.gz"])
    symbols, matrix, _ = map_genes(paths["GPL6244.annot.gz"], probes, values[meta[BIOPSY] == BASE])
    shared = frozen.transform(Expression(tuple(symbols), matrix))
    original = data.features[:, :2].copy()
    require(original.shape == shared.shape == (62, 2), "Unexpected source design")
    return data, {"original": original, "common": shared}


def hashes(*modules):
    files = [
        ROOT / name
        for name in ("configs/budget.json", "docs/budget_protocol.md", "configs/compatibility.json")
    ]
    files.extend(Path(__file__).with_name(s + ".py") for s in ("budget", "shared_genes", *modules))
    return {
        **fingerprint(),
        **{str(f.relative_to(ROOT)): sha(f.read_bytes()) for f in files},
        "reference_sha256": PLAN["reference_sha256"],
    }


def save(name, obj):
    OUT.mkdir(exist_ok=True, parents=True, mode=0o700)
    path = OUT / name
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(obj, allow_nan=False, sort_keys=True, indent=2) + "\n")
    tmp.replace(path)


def estimate(args):
    label, x, t, d = args
    tmp = OUT / f"{label}.tmp"
    result = run(
        x,
        t,
        d,
        np.zeros(len(t)),
        POLICIES,
        SPEC["partitions"],
        SPEC["starts"],
        SPEC["ridge"],
        save=tmp,
    )
    tmp.replace(OUT / f"{label}.jsonl")
    print(
        label,
        "60% concordance",
        {p: round(v["curve"][4], 5) for p, v in result["policies"].items()},
        flush=True,
    )
    return result


def points(workers):
    require(workers > 0, "Workers must be positive")
    OUT.mkdir(exist_ok=True, mode=0o700, parents=True)
    data, features = inputs()
    jobs = [(k, features[k], data.time, data.event) for k in REFS]
    with ProcessPoolExecutor(max_workers=min(2, workers)) as pool:
        results = dict(zip(REFS, pool.map(estimate, jobs)))
    save(
        "points.json",
        {
            "hashes": hashes(),
            "results": results,
            "source_n": len(data.event),
            "source_events": int(data.event.sum()),
            "external_scores": 0,
            "ledgers": {k: sha((OUT / f"{k}.jsonl").read_bytes()) for k in REFS},
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    points(parser.parse_args().workers)
