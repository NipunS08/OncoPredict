"""Freeze the full-review source model for an external test. Source data only."""

import argparse
import csv
import hashlib
import importlib.util
import json

import numpy as np

from . import cohort
from .cohort import ROOT, require
from .survival import fit, standardize

CONFIG = ROOT / "configs/frozen.json"
PROTOCOL = ROOT / "docs/frozen_protocol.md"
PLAN = json.loads(CONFIG.read_text())
LOCK = {
    CONFIG: "e4300d478918278cd8811b3c30a1f61cd63f9d7b9c0552b4700ae3c37ff646a9",
    PROTOCOL: "d9bc710cffde301c7563c2358905accddcf0cc5bb1148ad47f089f7170dbc994",
}
MODEL = ROOT / "reports/frozen_model.json"
KIT = ROOT / "scripts/frozen_score.py"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_scope():
    for path, expected in LOCK.items():
        require(digest(path) == expected, f"Changed Step 23 prerequisite {path.name}")
    require(
        PLAN["patient_scoring_by_project"] is PLAN["external_outcomes_received"] is False
        and tuple(PLAN["gene_sets"]) == cohort.SETS,
        "Step 23 prepares a test and receives no external outcomes",
    )


def kit():
    spec = importlib.util.spec_from_file_location("frozen_score", KIT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def source():
    """Baseline genes and outcomes through the original fail-closed ingestion."""
    data = cohort.load()
    paths = cohort.sources()
    meta, probes, expr = cohort.read_matrix(paths["GSE26549_series_matrix.txt.gz"])
    baseline = meta[cohort.BIOPSY] == cohort.BASE
    genes, matrix, _ = cohort.map_genes(paths["GPL6244.annot.gz"], probes, expr[baseline])
    members = {}
    with paths["h.all.v2025.1.Hs.symbols.gmt"].open() as f:
        for name, _, *genes_in_set in csv.reader(f, delimiter="\t"):
            if name in cohort.SETS:
                members[name] = sorted(set(genes_in_set) & set(genes))
    return data, genes, matrix, members


def build():
    verify_scope()
    data, genes, matrix, members = source()
    x = data.features[:, :2]
    require(x.shape == (62, 2) and int(data.event.sum()) == 21, "Unexpected source population")
    xs, _ = standardize(x, x)
    mean = x.mean(axis=0)
    sd = x.std(axis=0)
    model = fit(xs, data.time, data.event, PLAN["ridge"])
    require(model.reason == "", f"Source fit failed: {model.reason}")
    beta = model.beta
    artifact = {
        "schema": "oncopredict.frozen.full_review.v1",
        "description": (
            "Ridge Cox on two Hallmark within-profile rank means, fitted on all 62 GSE26549 "
            "baseline participants. Research use only. Not a clinical tool."
        ),
        "protocol_sha256": LOCK[PROTOCOL],
        "config_sha256": LOCK[CONFIG],
        "gene_set_order": list(cohort.SETS),
        "gene_sets": members,
        "gene_set_source": "MSigDB Hallmark v2025.1 symbols, restricted to source genes",
        "universe": genes,
        "source": {"participants": 62, "events": 21, "array": "GPL6244, GEO RMA"},
        "ridge": PLAN["ridge"],
        "source_mean": mean.tolist(),
        "source_sd": sd.tolist(),
        "beta_standardized": beta.tolist(),
        "weights": (beta / sd).tolist(),
        "minimum_universe_fraction": PLAN["minimum_universe_fraction"],
        "minimum_set_genes": PLAN["minimum_set_genes"],
        "minimum_set_fraction": PLAN["minimum_set_fraction"],
        "minimum_events": PLAN["minimum_events"],
        "bootstrap_draws": PLAN["bootstrap_draws"],
        "bootstrap_seed": PLAN["bootstrap_seed"],
    }
    scorer = kit()
    artifact["sha256"] = scorer.checksum(artifact)
    # The kit's independent feature path must reproduce the original ingestion exactly.
    f, stats = scorer.features(genes, matrix, artifact)
    require(np.max(np.abs(f - x)) < 1e-12, "Kit features differ from the source pipeline")
    require(stats["universe_present"] == len(genes), "Universe mismatch")
    return artifact


RELATIVE = 1e-9


def largest_difference(saved, fresh, path="model"):
    """Largest relative float difference. Every non-float field must match exactly."""
    if isinstance(saved, float) and isinstance(fresh, float):
        return abs(saved - fresh) / max(abs(saved), abs(fresh), 1e-300), path
    require(type(saved) is type(fresh), f"Field type changed at {path}")
    if isinstance(saved, dict):
        require(saved.keys() == fresh.keys(), f"Fields changed at {path}")
        pairs = [(saved[k], fresh[k], f"{path}.{k}") for k in saved if k != "sha256"]
    elif isinstance(saved, list):
        require(len(saved) == len(fresh), f"Length changed at {path}")
        pairs = [(a, b, f"{path}[{i}]") for i, (a, b) in enumerate(zip(saved, fresh, strict=True))]
    else:
        require(saved == fresh, f"Value changed at {path}")
        return 0.0, path
    return max((largest_difference(*pair) for pair in pairs), default=(0.0, path))


def run(verify):
    artifact = build()
    text = json.dumps(artifact, indent=1, sort_keys=True, allow_nan=False) + "\n"
    w = artifact["weights"]
    detail = f"weights E2F {w[0]:+.4f}, inflammatory {w[1]:+.4f}"
    if not verify:
        MODEL.write_text(text)
        print(f"Froze model {artifact['sha256'][:12]}: {detail}")
        return
    saved = MODEL.read_text()
    if saved == text:
        print(f"Verified model {artifact['sha256'][:12]} byte for byte: {detail}")
        return
    # Another platform's numerical libraries may change the last digits. The committed
    # file stays the frozen reference. Report the size of the difference, never hide it.
    diff, where = largest_difference(json.loads(saved), artifact)
    require(diff <= RELATIVE, f"Frozen model does not reproduce: {diff:.2e} at {where}")
    print(
        f"Reproduced model within relative {diff:.2e} (at {where}), not byte for byte. "
        f"The committed file {json.loads(saved)['sha256'][:12]} remains the frozen reference."
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    run(cli.parse_args().verify)
