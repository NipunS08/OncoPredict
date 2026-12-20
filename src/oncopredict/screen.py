"""Aggregate eligibility checks only. No prediction, merging of cohorts or label imputation."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import tarfile
from collections import Counter, defaultdict
from pathlib import Path
from urllib.request import urlopen

import numpy as np

from .cohort import ROOT, SETS, aligned_index, map_genes, read_matrix, require, sources

MANIFEST = ROOT / "configs/validation_sources.tsv"
FOLDER = ROOT / "data/validation"


def inputs(fetch=False):
    FOLDER.mkdir(exist_ok=True, mode=0o700)
    with MANIFEST.open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            name, url = row["file"], row["url"]
            require(Path(name).name == name and url.startswith("https://"), "Invalid source")
            path = FOLDER / name
            if fetch and not path.exists():
                with urlopen(url, timeout=120) as response:
                    raw = response.read()
                require(hashlib.sha256(raw).hexdigest() == row["sha256"], f"Source changed: {name}")
                with path.open("xb") as out:
                    out.write(raw)
            require(path.is_file(), f"Missing {name}. Run make screen-fetch")
            require(
                hashlib.sha256(path.read_bytes()).hexdigest() == row["sha256"],
                f"Invalid hash: {name}",
            )


def metadata(group):
    result = {}
    with gzip.open(FOLDER / f"GSE{group}_series_matrix.txt.gz", "rt") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
            if not line.startswith(
                (
                    "!Sample_title",
                    "!Sample_geo_accession",
                    "!Sample_description",
                    "!Sample_characteristics_ch1",
                )
            ):
                continue
            key, *vals = next(csv.reader([line], delimiter="\t"))
            if key == "!Sample_characteristics_ch1":
                field = vals[0].partition(": ")[0]
                require(all(v.startswith(field + ": ") for v in vals), "Mixed characteristics")
                key = field
                vals = [v.partition(": ")[2] for v in vals]
            result.setdefault(key, []).append(vals)
    return result


def collapse_status(ids, status):
    require(len(ids) == len(status), "Unpaired outcomes")
    indexed = {}
    for person, label in zip(ids, status):
        require(bool(person) and label in ("Yes", "No"), "Unknown code")
        require(indexed.setdefault(person, label) == label, "Discordant outcomes for one patient")
    return dict(Counter(indexed.values()))


def overlap(symbols, source, pathways):
    symbols = set(symbols) - {"", "-", "---"}
    shared = symbols & source
    return {
        "symbols": len(symbols),
        "shared": len(shared),
        "panel": [len(symbols & p) for p in pathways],
        "shared_panel": [len(shared & p) for p in pathways],
    }


def taiwan(source, pathways):
    meta = metadata(305747)
    libs = [s.removeprefix("Library name: ") for s in meta["!Sample_description"][0]]
    status = meta["malignant transformation"][0]
    with gzip.open(FOLDER / "GSE305747_s40_preprocessed.txt.gz", "rt") as f:
        records = csv.reader(f, delimiter="\t")
        h = next(records)
        require(h[4] == "gene_short_name", "Changed symbol field")
        ix = aligned_index(libs, h[8:])
        symbols = []
        rows = []
        for row in records:
            require(len(row) == len(h), "Ragged tissue table")
            symbols.append(row[4])
            rows.append([float(v) if v != "NA" else np.nan for v in row[8:]])
    x = np.array(rows)[:, ix]
    require(not np.isinf(x).any(), "Infinite measurement")
    # Across rows for a symbol, at least one finite measurement per specimen.
    valid = defaultdict(lambda: np.zeros(len(libs), bool))
    for k, v in zip(symbols, np.isfinite(x)):
        valid[k] |= v
    complete = {s for s, m in valid.items() if m.all()}
    return {
        "profiles": len(libs),
        "profile_status": dict(Counter(status)),
        "unique_patient_status": collapse_status(meta["patient"][0], status),
        "rows": len(symbols),
        "entries": x.size,
        "missing": int(np.isnan(x).sum()),
        "below_minus_100": int((x < -100).sum()),
        "minimum": float(np.nanmin(x)),
        **overlap(symbols, source, pathways),
        "complete": overlap(complete, source, pathways),
    }


def ensembl_cohort(group, name, lookup, source, pathways):
    meta = metadata(group)
    titles = [v.removeprefix("Sample_") for v in meta["!Sample_title"][0]]
    markers = []
    with gzip.open(FOLDER / name, "rt") as f:
        table = csv.reader(f, delimiter="\t")
        header = next(table)
        # The Newcastle header lacks a placeholder for its gene ID column.
        columns = header if group == 156208 else header[1:]
        aligned_index(titles, columns)
        for line in table:
            require(len(line) == 1 + len(titles), "Unexpected count width")
            markers.append(line[0])
    result = {
        "profiles": len(titles),
        "rows": len(markers),
        "mapped_rows": sum(v in lookup for v in markers),
        **overlap((lookup[v] for v in markers if v in lookup), source, pathways),
    }
    if group == 156208:
        result["condition"] = dict(Counter(meta["condition"][0]))
    return result


def toronto(source, pathways):
    with gzip.open(FOLDER / "GSE347584_metadata.csv.gz", "rt", encoding="utf-8-sig") as f:
        records = list(csv.DictReader(f))
    aligned_index(metadata(347584)["!Sample_geo_accession"][0], [v["GSM"] for v in records])
    passed = [v for v in records if v["Quality Control"] == "PASS"]
    index = [
        v
        for v in passed
        if v["Biopsy"] == "Baseline biopsy"
        and v["Diagnosis"] in {"High-grade dysplasia", "Low-grade dysplasia"}
    ]

    def donors(rows):
        return {v["PatientNo"] for v in rows}

    require(all(v["PatientNo"].strip() for v in records), "Missing donor")
    cancers = donors(
        v
        for v in passed
        if v["Biopsy"] == "Follow-up biopsy" and v["Diagnosis"] == "Oral squamous cell carcinoma"
    )
    with gzip.open(FOLDER / "GSE347584_Hs_R_NGS_WTA_v1.0.pkc.gz", "rt") as f:
        panel = json.load(f)["Targets"]
    symbols = {v["DisplayName"] for v in panel if v["CodeClass"].startswith("Endogenous")}
    return {
        "segments": len(records),
        "donor_keys": len(donors(records)),
        "pass_segments": len(passed),
        "baseline_dysplasia_donors": len(donors(index)),
        "epithelial_donors": len(donors(v for v in index if v["segment"] == "PanCK+")),
        "with_later_carcinoma_sample": len(donors(index) & cancers),
        "design_only": overlap(symbols, source, pathways),
    }


def other_bulk(source, pathways):
    with gzip.open(
        FOLDER / "GSE227919_2023_21_03_pml_annotations.csv.gz", "rt", encoding="utf-8-sig"
    ) as f:
        annotation = list(csv.DictReader(f))
    with gzip.open(FOLDER / "GSE227919_2023_20_03_expr_mat_raw.txt.gz", "rt") as f:
        names = next(f).split()
        aligned_index([r["Sample_ID"] for r in annotation], names)
        markers = [line.split(maxsplit=1)[0] for line in f]
    counts = Counter(
        r["Progression_status"] for r in annotation if r["Class"] in ("HkNR", "Dysplasia")
    )
    result = {
        "GSE227919": {
            "profiles": len(names),
            "index_records": sum(counts.values()),
            "index_status": dict(counts),
            **overlap(markers, source, pathways),
        }
    }
    with gzip.open(FOLDER / "GSE202048_raw_counts.OPMD.txt.gz", "rt") as f:
        columns = next(f).rstrip().split("\t")[1:]
        markers = [row.partition("\t")[0] for row in f]
    result["GSE202048"] = {
        "columns": len(columns),
        "unique_headers": len(set(columns)),
        **overlap(markers, source, pathways),
    }
    with gzip.open(FOLDER / "GSE184944_series_matrix.txt.gz", "rt") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
        columns = next(f).strip().split("\t")[1:]
        markers = [line.partition("\t")[0].strip('"') for line in f if not line.startswith("!")]
    result["GSE184944"] = {"profiles": len(columns), **overlap(markers, source, pathways)}
    with tarfile.open(FOLDER / "BJC_data.tar.gz", "r:gz") as tar:
        panels = []
        sizes = []
        for member in tar:
            if not member.isfile():
                continue
            with io.TextIOWrapper(tar.extractfile(member), encoding="utf-8") as f:
                reader = csv.reader(f, delimiter="\t")
                header = next(reader)[1:]
                require(
                    len({s.split("_", 1)[1] for s in header}) == len(header), "Duplicate suffix"
                )
                sizes.append(len(header))
                panels.append({v[0] for v in reader})
    require(len(panels) == 2 and panels[0] == panels[1], "UK panels differ")
    result["Zenodo4643470"] = {"profiles": sorted(sizes), **overlap(panels[0], source, pathways)}
    return result


def additional_series():
    spatial = metadata("351967-GPL33762")
    paired = metadata("351967-GPL37309")
    cell_lines = metadata("351967-GPL34284")
    microrna = metadata(62809)
    descriptions = next(v for v in microrna["!Sample_description"] if "incisional biopsy" in v[0])
    return {
        "GSE351967": {
            "spatial_records": dict(Counter(spatial["subject group"][0])),
            "paired_donors": len(set(paired["donor"][0])),
            "paired_states": dict(Counter(paired["disease state"][0])),
            "cell_line_profiles": len(cell_lines["!Sample_geo_accession"][0]),
        },
        "GSE62809": {"small_RNA_records": dict(Counter(descriptions))},
        "GSE72627": {"source_patients": len(set(metadata(72627)["source patient id"][0]))},
    }


def audit():
    original = sources()
    _, probes, mat = read_matrix(original["GSE26549_series_matrix.txt.gz"])
    symbols, _, _ = map_genes(original["GPL6244.annot.gz"], probes, mat[:1])
    source = set(symbols)
    with original["h.all.v2025.1.Hs.symbols.gmt"].open() as f:
        ref = {k: set(gs) for k, _, *gs in csv.reader(f, delimiter="\t") if k in SETS}
    pathways = [ref[k] for k in SETS]
    require(len(source) == 19036 and all(len(p) == 200 for p in pathways), "Baseline changed")
    with (FOLDER / "Human_Ensembl_Gene_ID_MSigDB.v2025.1.Hs.chip").open() as f:
        reader = csv.reader(f, delimiter="\t")
        next(reader)
        lookup = {}
        for key, sym, *_ in reader:
            require(key not in lookup, "Ambiguous Ensembl key")
            if sym:
                lookup[key] = sym
    return {
        "manifest_sha256": hashlib.sha256(MANIFEST.read_bytes()).hexdigest(),
        "pathways": list(SETS),
        "source_symbols": len(source),
        "GSE305747": taiwan(source, pathways),
        "GSE156208": ensembl_cohort(
            156208, "GSE156208_count_table.tsv.gz", lookup, source, pathways
        ),
        "GSE302239": ensembl_cohort(302239, "GSE302239_OPL_raw.txt.gz", lookup, source, pathways),
        "GSE347584": toronto(source, pathways),
        **other_bulk(source, pathways),
        **additional_series(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true", help="Fetch missing public study files")
    args = parser.parse_args()
    inputs(args.fetch)
    result = audit()
    (ROOT / "runs").mkdir(mode=0o700, exist_ok=True)
    (ROOT / "runs/cohort_screen.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    print("Verified candidate inputs. Aggregate audit in runs/cohort_screen.json")


if __name__ == "__main__":
    main()
