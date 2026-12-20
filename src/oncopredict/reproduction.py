"""Recover cohort quantities and assess panel coverage without target outcomes."""

import argparse
import csv
import gzip
import hashlib
import json
from urllib.request import urlopen

import numpy as np

from .benchmark import fingerprint
from .cohort import (
    BASE,
    BIOPSY,
    DURATION,
    GRADE,
    OUTCOMES,
    ROOT,
    SETS,
    load,
    read_matrix,
    require,
    sources,
)

PANEL = "GSE324769_Hs_R_NGS_CTA_v1.0.pkc.gz"
PANEL_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE324nnn/GSE324769/suppl/" + PANEL
PANEL_SHA = "c942a4cceefae72ce1a607c92e8c1ebe617bef0063937fcb4835a6ed07910687"


def panel_path(fetch=False):
    path = ROOT / "data/raw" / PANEL
    if fetch and not path.exists():
        with urlopen(PANEL_URL, timeout=120) as stream:
            raw = stream.read()
        require(hashlib.sha256(raw).hexdigest() == PANEL_SHA, "New panel file. Review source.")
        path.parent.mkdir(exist_ok=True, mode=0o700)
        with path.open("xb") as f:
            f.write(raw)
    require(path.exists(), "Missing transport panel. Run make fetch.")
    require(hashlib.sha256(path.read_bytes()).hexdigest() == PANEL_SHA, "Panel checksum mismatch")
    return path


def panel_counts(targets, gene_sets):
    symbols = {t["DisplayName"] for t in targets if t["CodeClass"].startswith("Endogenous")}
    mapped = {k: len(symbols & v) for k, v in gene_sets.items()}
    ok = all(mapped[k] >= max(20, 0.7 * len(v)) for k, v in gene_sets.items())
    return len(symbols), mapped, ok


def km_at(t, d, horizon):
    """Descriptive product-limit estimate with event-before-censor ties."""
    p = 1.0
    for u in np.unique(t[d & (t <= horizon)]):
        p *= 1 - np.sum((t == u) & d) / np.sum(t >= u)
    return float(p)


def reverse_median(t, d):
    """Time at which estimated probability of remaining under observation reaches 0.5."""
    p = 1.0
    for u in np.unique(t[~d]):
        # Cancer events at u leave the risk set before the censoring jump.
        risk = np.sum(t >= u) - np.sum((t == u) & d)
        p *= 1 - np.sum((t == u) & ~d) / risk
        if p <= 0.5:
            return float(u)
    return None


def summarize(t, d, grade):
    return {
        "n": len(t),
        "events": int(d.sum()),
        "censored": int((~d).sum()),
        "hyperplasia": int((grade == "hyperplasia").sum()),
        "dysplasia": int((grade == "dysplasia").sum()),
        "median_observed": float(np.median(t)),
        "median_censored": float(np.median(t[~d])),
        "censored_range": [float(t[~d].min()), float(t[~d].max())],
        "reverse_km_median": reverse_median(t, d),
        "km_three_year": km_at(t, d, 3),
        "km_five_year": km_at(t, d, 5),
    }


def audit(path):
    files = sources()
    data = load()
    m, _, _ = read_matrix(files["GSE26549_series_matrix.txt.gz"])
    t = m[DURATION].astype(float)
    d = np.array([OUTCOMES[z] for z in m["outcome"]])
    baseline = m[BIOPSY] == BASE
    groups = {
        name: summarize(t[keep], d[keep], m[GRADE][keep])
        for name, keep in [
            ("All deposited specimens", np.ones(len(t), bool)),
            ("Baseline only", baseline),
            ("Month-three tissue", ~baseline),
        ]
    }
    with gzip.open(path, "rt") as f:
        panel = json.load(f)
    with files["h.all.v2025.1.Hs.symbols.gmt"].open() as f:
        sets = {
            name: set(genes) for name, _, *genes in csv.reader(f, delimiter="\t") if name in SETS
        }
    require(set(sets) == set(SETS), "Missing frozen pathway")
    n, mapped, passed = panel_counts(panel["Targets"], sets)
    return {
        "hashes": fingerprint(),
        "audit": data.audit,
        "groups": groups,
        "panel": {
            "url": PANEL_URL,
            "sha256": PANEL_SHA,
            "symbols": n,
            "mapped": mapped,
            "passed": passed,
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    if args.fetch:
        sources(fetch=True)
        panel_path(fetch=True)
        print("Verified all three study files and independent panel definition.")
        return
    results = audit(panel_path())
    (ROOT / "runs").mkdir(mode=0o700, exist_ok=True)
    (ROOT / "runs/reproduction.json").write_text(
        json.dumps(results, indent=2, allow_nan=False) + "\n"
    )
    print(json.dumps({k: results[k] for k in ("groups", "panel")}, indent=2))


if __name__ == "__main__":
    main()
