"""Strict, fail-closed ingestion of the pinned public oral microarray study."""

import csv
import gzip
import hashlib
import io
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from urllib.request import urlopen

import numpy as np
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parents[2]
SETS = ("HALLMARK_E2F_TARGETS", "HALLMARK_INFLAMMATORY_RESPONSE")
BIOPSY = "time of biopsy"
DURATION = "oral cancer-free survival time (years)"
GRADE = "histology at baseline (hyperplasia versus dysplasia)"
BASE = "biopsy at baseline"
LATE = "biopsy at 3 months after inclusion"
OUTCOMES = {"oral cancer development": True, "no oral cancer development": False}


@dataclass
class Cohort:
    features: np.ndarray
    time: np.ndarray
    event: np.ndarray
    audit: dict
    ranks: np.ndarray
    gene_sets: list
    quality: np.ndarray
    arm: np.ndarray


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sources(fetch=False):
    paths = {}
    with (ROOT / "data/sources.tsv").open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            path = ROOT / "data/raw" / row["file"]
            if fetch and not path.exists():
                with urlopen(row["url"], timeout=120) as response:
                    raw = response.read()
                require(
                    hashlib.sha256(raw).hexdigest() == row["sha256"], "Upstream content changed"
                )
                path.parent.mkdir(exist_ok=True, mode=0o700)
                with path.open("xb") as out:
                    out.write(raw)
            require(path.is_file(), f"Missing {path.name}. Run make fetch first.")
            require(
                hashlib.sha256(path.read_bytes()).hexdigest() == row["sha256"],
                f"Checksum mismatch for {path.name}. Review before replacing.",
            )
            paths[path.name] = path
    return paths


def horizon(time, event, years=3.0):
    """1 = observed event by t, 0 = event-free at t, -1 = unknown."""
    return np.where(event & (time <= years), 1, np.where(time >= years, 0, -1))


def aligned_index(ids, columns):
    require(len(set(ids)) == len(ids) and len(set(columns)) == len(columns), "Duplicate sample")
    require(set(ids) == set(columns), "Sample join mismatch")
    offsets = {name: i for i, name in enumerate(columns)}
    return [offsets[name] for name in ids]


def read_matrix(path):
    meta = {}
    with gzip.open(path, "rt", encoding="utf-8") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
            if not line.startswith("!Sample_"):
                continue
            key, *vals = next(csv.reader([line], delimiter="\t"))
            if key == "!Sample_characteristics_ch1":
                parts = [s.split(": ", 1) for s in vals]
                key = parts[0][0]
                require(all(k == key for k, v in parts), "Mixed metadata fields")
                vals = [v for k, v in parts]
            elif key not in {"!Sample_geo_accession", "!Sample_title", "!Sample_platform_id"}:
                continue
            require(key not in meta, f"Duplicate metadata field {key}")
            meta[key] = np.asarray(vals)
        ids = meta["!Sample_geo_accession"]
        require(all(len(a) == len(ids) for a in meta.values()), "Metadata length mismatch")
        require(set(meta["!Sample_platform_id"]) == {"GPL6244"}, "Unexpected platform")
        require(len(set(meta["!Sample_title"])) == len(ids), "Repeated specimen title")
        key, *names = next(csv.reader([next(f)], delimiter="\t"))
        require(key == "ID_REF", "Missing expression header")
        order = aligned_index(ids, names)
        rows = np.loadtxt(
            io.StringIO(f.read().split("!series_matrix_table_end")[0]), delimiter="\t"
        )
    require(
        rows.shape == (29096, 87) and np.isfinite(rows).all(), "Wrong shape or missing expression"
    )
    probes = rows[:, 0].astype(int)
    require(len(np.unique(probes)) == len(probes) and np.all(probes == rows[:, 0]), "Bad probe IDs")
    return meta, probes, rows[:, 1:][:, order].T


def map_genes(annotation, probes, expr):
    symbol = {}
    with gzip.open(annotation, "rt", encoding="latin1") as f:
        for row in f:
            if row.startswith("!platform_table_begin"):
                break
        require(next(f).split("\t")[2] == "Gene symbol", "Annotation format changed")
        for line in f:
            if line.startswith("!platform_table_end"):
                break
            key, _, name, *_ = line.rstrip("\n").split("\t")
            require(int(key) not in symbol, "Duplicate probe in annotation")
            symbol[int(key)] = name.strip()
    groups = defaultdict(list)
    for i, key in enumerate(probes):
        name = symbol.get(key, "")
        if name and name != "---" and "///" not in name:
            groups[name].append(i)
    genes = sorted(groups)
    merged = expr[:, [groups[name][0] for name in genes]].copy()
    for j, name in enumerate(genes):
        if len(groups[name]) > 1:
            merged[:, j] = np.median(expr[:, groups[name]], axis=1)
    return genes, merged, sum(map(len, groups.values()))


def score_ranks(matrix):
    require(matrix.shape[1] > 1, "Need a gene universe")
    return (rankdata(matrix, axis=1, method="average") - 1) / (matrix.shape[1] - 1) - 0.5


def load():
    paths = sources()
    meta, probes, expr = read_matrix(paths["GSE26549_series_matrix.txt.gz"])
    require(
        set(meta[BIOPSY]) == {BASE, LATE} and set(meta["outcome"]) == set(OUTCOMES),
        "Unknown cohort codes",
    )
    require(set(meta[GRADE]) == {"dysplasia", "hyperplasia"}, "Unknown histology")
    baseline = meta[BIOPSY] == BASE
    event = np.array([OUTCOMES[s] for s in meta["outcome"]])
    time = meta[DURATION].astype(float)
    require(np.all(np.isfinite(time) & (time > 0)), "Invalid follow-up duration")
    require(
        (len(time), event.sum(), baseline.sum(), event[baseline].sum()) == (86, 35, 62, 21),
        "Source population diverges from the study plan",
    )
    t, d = time[baseline], event[baseline]
    counts = {str(h): [int((horizon(t, d, h) == v).sum()) for v in [1, 0, -1]] for h in [3, 5]}
    require(counts == {"3": [12, 45, 5], "5": [16, 31, 15]}, "Horizon count discrepancy")
    genes, matrix, mapped = map_genes(paths["GPL6244.annot.gz"], probes, expr[baseline])
    ranks = score_ranks(matrix)
    sets = {}
    with paths["h.all.v2025.1.Hs.symbols.gmt"].open() as f:
        for name, _, *members in csv.reader(f, delimiter="\t"):
            if name in SETS:
                sets[name] = set(members)
    idx = [np.array([j for j, g in enumerate(genes) if g in sets[k]], dtype=int) for k in SETS]
    sizes = {k: [len(ix), len(sets[k])] for k, ix in zip(SETS, idx)}
    require(all(n >= 20 and n >= 0.7 * m for n, m in sizes.values()), "Insufficient gene coverage")
    grade = (meta[GRADE][baseline] == "dysplasia").astype(float)
    z = np.column_stack([ranks[:, ix].mean(axis=1) for ix in idx] + [grade])
    require(np.all(np.isfinite(z)) and (z.std(axis=0) > 0).all(), "Invalid scores")
    audit = {
        "records": 86,
        "events": 35,
        "baseline": 62,
        "baseline_events": 21,
        "late": 24,
        "late_events": 14,
        "horizons": counts,
        "probes": len(probes),
        "mapped_probes": mapped,
        "genes": len(genes),
        "coverage": sizes,
        "grade_counts": dict(Counter(meta[GRADE][baseline].tolist())),
        "processed": "GEO RMA, jointly processed",
    }
    quality = np.column_stack([np.median(matrix, axis=1), matrix.std(axis=1)])
    return Cohort(z, t, d, audit, ranks, idx, quality, meta["treatment arm"][baseline])
