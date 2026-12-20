"""Preprocess expression on the same frozen gene universe without target outcomes."""

import csv
import gzip
import hashlib
import json
from collections import defaultdict
from dataclasses import dataclass
from urllib.request import urlopen

import numpy as np

from .cohort import BASE, BIOPSY, ROOT, SETS, map_genes, read_matrix, require, score_ranks, sources

CONFIG = ROOT / "configs/compatibility.json"
RULES = json.loads(CONFIG.read_text())
OUT = ROOT / "runs/compatibility"
META_COLS = [
    "tracking_id",
    "class_code",
    "nearest_ref_id",
    "gene_id",
    "gene_short_name",
    "tss_id",
    "locus",
    "length",
]


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def target_file(fetch=False):
    """Verify the single permitted Taiwan expression object, independent of clinical metadata."""
    name = RULES["reference_file"]
    require(name == "GSE305747_s40_preprocessed.txt.gz", "Unapproved expression input")
    require(
        RULES["external_outcomes_allowed"] is False
        and RULES["external_predictions_allowed"] is False,
        "This protocol prohibits target outcomes and risk prediction",
    )
    with (ROOT / "configs/validation_sources.tsv").open() as f:
        (row,) = [r for r in csv.DictReader(f, delimiter="\t") if r["file"] == name]
    path = ROOT / "data/validation" / name
    if fetch and not path.exists():
        require(row["url"].startswith("https://ftp.ncbi.nlm.nih.gov/"), "Unexpected repository")
        with urlopen(row["url"], timeout=120) as response:
            raw = response.read()
        require(sha(raw) == row["sha256"], "Changed expression download")
        path.parent.mkdir(mode=0o700, exist_ok=True, parents=True)
        with path.open("xb") as f:
            f.write(raw)
    require(
        path.is_file() and sha(path.read_bytes()) == row["sha256"],
        "Missing or changed Taiwan expression. Check the pinned release.",
    )
    return path


@dataclass(frozen=True)
class Expression:
    genes: tuple
    matrix: np.ndarray  # specimens by unique gene symbols
    repeated: frozenset = frozenset()
    flagged: frozenset = frozenset()


def collapse(symbols, raw, flag):
    """Combine duplicate RNA-seq rows within each library, keeping missing genes missing."""
    require(
        raw.ndim == 2 and len(symbols) == len(raw) and raw.shape[1] > 0, "Bad measurement matrix"
    )
    require(not np.isinf(raw).any(), "Infinite measurement")
    groups = defaultdict(list)
    for i, s in enumerate(symbols):
        if s and s not in ("-", "---") and "///" not in s:
            groups[s].append(i)
    genes = tuple(sorted(groups))
    require(genes, "No mapped genes")
    matrix = raw[[groups[s][0] for s in genes], :].T.copy()
    repeated = set()
    for j, s in enumerate(genes):
        if len(groups[s]) > 1:
            repeated.add(s)
            x = raw[groups[s]]
            valid = np.isfinite(x).any(axis=0)
            matrix[:, j] = np.nan
            if valid.any():
                matrix[valid, j] = np.nanmedian(x[:, valid], axis=0)
    flagged = {symbols[i] for i in np.flatnonzero((raw < flag).any(axis=1))}
    return Expression(genes, matrix, frozenset(repeated), frozenset(flagged))


def read_tissue(path, n_libraries, n_rows):
    """Parse only gene identity and expression. Never carry header text into model features."""
    with gzip.open(path, "rt", encoding="utf-8") as f:
        reader = csv.reader(f, delimiter="\t")
        head = next(reader)
        k = len(META_COLS)
        require(head[:k] == META_COLS, "Unexpected tissue annotations")
        require(
            len(head) - k == len(set(head[k:])) == n_libraries and all(v.strip() for v in head[k:]),
            "Duplicate, missing or extra expression columns",
        )
        del head
        raw = np.empty((n_rows, n_libraries))
        names = []
        for i, row in enumerate(reader):
            require(i < n_rows and len(row) == k + n_libraries, "Invalid tissue row")
            names.append(row[4].strip())
            values = np.array([np.nan if x == "NA" else float(x) for x in row[k:]])
            require(
                all(x == "NA" or finite for x, finite in zip(row[k:], np.isfinite(values))),
                "Only NA is accepted for missing entries",
            )
            raw[i] = values
    require(len(names) == n_rows, "Truncated tissue matrix")
    return collapse(names, raw, RULES["extreme_flag"])


@dataclass(frozen=True)
class Reference:
    genes: tuple
    members: tuple  # frozen symbols per pathway, in protocol order

    def __post_init__(self):
        require(
            len(self.genes) > 1 and self.genes == tuple(sorted(set(self.genes))),
            "Invalid reference",
        )
        universe = set(self.genes)
        require(
            len(self.members) == len(SETS)
            and all(p and p == tuple(sorted(set(p))) and set(p) <= universe for p in self.members),
            "Invalid pathway membership",
        )

    def transform(self, expression):
        """Apply this list unchanged to any expression object using within-sample ranks."""
        cols = {g: i for i, g in enumerate(expression.genes)}
        require(
            len(cols) == len(expression.genes)
            and expression.matrix.ndim == 2
            and expression.matrix.shape[1] == len(cols),
            "Duplicate symbols or misaligned matrix",
        )
        require(all(g in cols for g in self.genes), "Frozen symbol missing")
        matrix = expression.matrix[:, [cols[g] for g in self.genes]]
        require(np.isfinite(matrix).all(), "Frozen reference has missing values")
        ranks = score_ranks(matrix)
        index = {g: i for i, g in enumerate(self.genes)}
        z = np.column_stack([ranks[:, [index[g] for g in p]].mean(axis=1) for p in self.members])
        require(np.isfinite(z).all() and np.all(np.abs(z) <= 0.5), "Invalid score")
        return z

    def encode(self):
        return (
            json.dumps(
                {
                    "version": RULES["version"],
                    "genes": self.genes,
                    "pathways": list(SETS),
                    "members": self.members,
                },
                separators=(",", ":"),
            )
            + "\n"
        )

    @classmethod
    def decode(cls, encoded, expected_sha):
        require(sha(encoded.encode()) == expected_sha, "Reference digest mismatch")
        obj = json.loads(encoded)
        require(
            obj["version"] == RULES["version"] and obj["pathways"] == list(SETS),
            "Incompatible reference",
        )
        return cls(tuple(obj["genes"]), tuple(tuple(m) for m in obj["members"]))


def coverage_ok(counts, sizes):
    return len(counts) == len(sizes) == len(SETS) and all(
        n >= RULES["min_members"] and n * 100 >= round(100 * RULES["min_fraction"]) * m
        for n, m in zip(counts, sizes)
    )


def candidate_universes(source_genes, tissue):
    observed = {
        gene for gene, ok in zip(tissue.genes, np.isfinite(tissue.matrix).all(axis=0)) if ok
    }
    base = set(source_genes)
    common = base & observed
    return {
        "original": (base, base),
        "membership": (base, common),
        "common": (common, common),
        "unflagged": (common - tissue.flagged, common - tissue.flagged),
        "unique": (common - tissue.repeated, common - tissue.repeated),
    }


def shift(source, target):
    """Descriptive summaries only, without any outcome or risk score."""
    diagnostics = {}
    for i, k in enumerate(SETS):
        x, y = source[:, i], target[:, i]
        require(x.std() > 0, "Constant source score")
        diagnostics[k] = {
            "source_mean": float(x.mean()),
            "source_sd": float(x.std()),
            "target_mean": float(y.mean()),
            "target_sd": float(y.std()),
            "mean_offset_in_source_sd": float((y.mean() - x.mean()) / x.std()),
            "outside_source_range": int(((y < x.min()) | (y > x.max())).sum()),
        }
    return diagnostics


def prepare():
    """Return only source features, the reference and aggregate diagnostics."""
    require(tuple(RULES["pathways"]) == SETS, "Changed pathways")
    tissue = read_tissue(target_file(), RULES["reference_libraries"], RULES["reference_rows"])
    paths = sources()
    meta, probes, arr = read_matrix(paths["GSE26549_series_matrix.txt.gz"])
    baseline = meta[BIOPSY] == BASE
    names, x, _ = map_genes(paths["GPL6244.annot.gz"], probes, arr[baseline])
    require(x.shape == (RULES["source_baseline"], RULES["source_symbols"]), "Wrong source cohort")
    source = Expression(tuple(names), x)
    with paths["h.all.v2025.1.Hs.symbols.gmt"].open() as f:
        sets = {k: set(genes) for k, _, *genes in csv.reader(f, delimiter="\t") if k in SETS}
    require(all(len(sets[k]) == 200 for k in SETS), "Changed Hallmarks")
    features, details = {}, {}
    frozen = None
    for label, (genes, eligible) in candidate_universes(source.genes, tissue).items():
        members = tuple(tuple(sorted(sets[k] & eligible)) for k in SETS)
        counts = list(map(len, members))
        ok = coverage_ok(counts, [len(sets[k]) for k in SETS])
        details[label] = {"genes": len(genes), "members": counts, "passes": ok}
        if not ok:
            require(label in ("unique", "unflagged"), "Primary pathway gate failed")
            continue
        ref = Reference(tuple(sorted(genes)), members)
        signature = sha(ref.encode().encode())
        details[label]["sha256"] = signature
        if label == "common":
            require(
                len(genes) == RULES["common_symbols"] and counts == RULES["common_members"],
                "Shared symbols differ from the Step 2 audit",
            )
            frozen = Reference.decode(ref.encode(), signature)
        features[label] = ref.transform(source)
    require(frozen is not None, "No transferable gene list")
    diagnostic = shift(features["common"], frozen.transform(tissue))
    return features, frozen, {"references": details, "shift": diagnostic}
