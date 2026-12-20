"""Step 2. Verify public annotations and isolate candidate outcomes from model inputs."""

import argparse
import csv
import gzip
import hashlib
import io
import itertools
import json
import os
import tarfile
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path
from urllib.request import Request, urlopen

import numpy as np

from .cohort import ROOT, SETS, aligned_index, map_genes, read_matrix, require, sources
from .screen import FOLDER, inputs, metadata

DATA = ROOT / "data/followup"
OUT = ROOT / "runs/followup"
MANIFEST = ROOT / "configs/followup_sources.tsv"
RANGES = ROOT / "configs/spatial_ranges.tsv"
GROUPS = (305747, 156208, 302239, 227919, 347584, 202048)
TW_FIELDS = ("patient", "malignant transformation", "specimen", "tissue")
UK_REVIEW = "2715e0eee0a1960b330543cad8b9ae5dac6aa21f1bf31d58f71f5bd5e765afcd"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def checked_file(path, sha, url, fetch, span=None):
    """Only write complete, verified objects. Volatile repository exports may require review."""
    if not path.exists() and fetch:
        require(url.startswith("https://"), "HTTPS required")
        request = Request(url, headers={"Accept-Encoding": "identity"})
        if span is not None:
            lo, n, size = span
            request.add_header("Range", f"bytes={lo}-{lo + n - 1}")
        with urlopen(request, timeout=90) as r:
            if span is not None:
                require(
                    r.status == 206
                    and r.getheader("Content-Range") == f"bytes {lo}-{lo + n - 1}/{size}",
                    "Repository ignored byte range",
                )
            data = r.read(n + 1 if span is not None else 16 * 1024 * 1024)
        require(digest(data) == sha, f"Changed source {path.name}. Review snapshot before use.")
        path.parent.mkdir(parents=True, exist_ok=True, mode=0o700)
        with path.open("xb") as f:
            f.write(data)
    require(path.is_file(), f"Missing {path.name}. Run make followup-fetch")
    require(digest(path.read_bytes()) == sha, f"Checksum mismatch {path.name}")


def check_sources(fetch):
    inputs()
    with MANIFEST.open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            require(Path(row["file"]).name == row["file"], "Invalid path")
            checked_file(DATA / row["file"], row["sha256"], row["url"], fetch)


def geo_links(group):
    """Use declared source accessions, never the order of an independent download."""
    with gzip.open(FOLDER / f"GSE{group}_series_matrix.txt.gz", "rt") as f:
        relations = {}
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith("!Sample_relation"):
                vals = next(csv.reader([line], delimiter="\t"))[1:]
                k = vals[0].split(": ", 1)[0]
                links = [v.rsplit("/", 1)[-1].rsplit("=", 1)[-1] for v in vals]
                require(k not in relations and len(set(links)) == len(links), "Ambiguous links")
                relations[k] = links
    meta = metadata(group)
    geo = meta["!Sample_geo_accession"][0]
    require(len(geo) == len(set(geo)) == len(relations["BioSample"]), "Ambiguous samples")
    return meta, geo, relations


def biosample_audit(group):
    meta, geo, relations = geo_links(group)
    rows = ET.parse(DATA / f"{group}.xml").getroot()
    keys = [s.findtext("./Ids/Id[@db='GEO']") for s in rows]
    fields = Counter()
    missing_dates = 0
    for i, j in enumerate(aligned_index(geo, keys)):
        sample = rows[j]
        require(
            sample.get("accession") == relations["BioSample"][i], "Incorrect BioSample relation"
        )
        attributes = sample.findall(".//Attribute")
        attrs = {v.get("attribute_name"): v.text for v in attributes}
        fields.update(attrs.keys())
        missing_dates += int(attrs.get("collection_date") == "missing")
        if group == 305747:
            require(len(attributes) == len(attrs), "Repeated Taiwan field")
            for k in TW_FIELDS:
                require(attrs[k] == meta[k][0][i], f"Taiwan BioSample mismatch in {k}")
    return {
        "samples": len(rows),
        "attribute_counts": dict(sorted(fields.items())),
        "collection_date_missing_literal": missing_dates,
    }


def verify_runs(meta, geo, relations):
    """Confirm the entire GEO → BioSample → experiment → sequencing-run hierarchy."""
    packages = ET.parse(DATA / "sra.xml").getroot()
    ids = [p.findtext("./SAMPLE/IDENTIFIERS/EXTERNAL_ID[@namespace='GEO']") for p in packages]
    expected = {}
    for i, j in enumerate(aligned_index(geo, ids)):
        p = packages[j]
        study = p.findtext("./STUDY/IDENTIFIERS/EXTERNAL_ID[@namespace='BioProject']")
        bio = p.findtext("./SAMPLE/IDENTIFIERS/EXTERNAL_ID[@namespace='BioSample']")
        exp = p.find("./EXPERIMENT").get("accession")
        library = p.findtext("./EXPERIMENT/DESIGN/LIBRARY_DESCRIPTOR/LIBRARY_NAME")
        require(study == "PRJNA1307543" and library == geo[i], "Unexpected library or project")
        require(
            bio == relations["BioSample"][i] and exp == relations["SRA"][i],
            "Cross-repository mismatch",
        )
        attrs = {v.findtext("TAG"): v.findtext("VALUE") for v in p.findall(".//SAMPLE_ATTRIBUTE")}
        require(all(attrs[k] == meta[k][0][i] for k in TW_FIELDS), "SRA characteristics differ")
        for run in p.findall("./RUN_SET/RUN"):
            key = run.get("accession")
            require(key and key not in expected, "Repeated run")
            expected[key] = (study, bio, exp, library)
    with (DATA / "ena.tsv").open() as f:
        ena = list(csv.DictReader(f, delimiter="\t"))
    aligned_index(list(expected), [r["run_accession"] for r in ena])
    for r in ena:
        fields = tuple(
            r[k]
            for k in ("study_accession", "sample_accession", "experiment_accession", "library_name")
        )
        require(expected[r["run_accession"]] == fields, "ENA sample link mismatch")
    n = Counter(v[3] for v in expected.values())
    require(len(n) == len(geo) and set(n.values()) == {4}, "Unexpected sequencing depth structure")
    return len(expected)


def private_table(name, rows):
    """Local audit ledgers only. Never copy these tables into a training matrix."""
    require(rows and Path(name).name == name, "Invalid private export")
    OUT.mkdir(exist_ok=True, parents=True, mode=0o700)
    p = OUT / name
    with p.open("w", newline="") as f:
        os.chmod(p, 0o600)
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def group_libraries(patients, labels, columns):
    """Return all column positions for a person. Numbering does not imply visit order."""
    require(
        len(patients) == len(labels) == len(columns) == len(set(columns)),
        "Unpaired or duplicate library",
    )
    groups = defaultdict(list)
    statuses = {}
    for person, outcome, pos in zip(patients, labels, columns):
        require(
            person and outcome in {"Yes", "No"} and pos >= 1, "Invalid patient, status or column"
        )
        require(statuses.setdefault(person, outcome) == outcome, "Patient has inconsistent labels")
        groups[person].append(int(pos))
    rows = []
    for person, positions in groups.items():
        # Hashing avoids outcome-coded prefixes and a label-sorted export. It is not anonymization.
        key = digest(("GSE305747|" + person).encode())[:16]
        rows.append(
            {
                "group_key": key,
                "expression_positions_1based": "|".join(map(str, sorted(positions))),
                "n_profiles": len(positions),
                "observed_transformation": int(statuses[person] == "Yes"),
                "followup_years": "",
                "index_review": "multiple" if len(positions) > 1 else "single_unverified",
            }
        )
    require(len({row["group_key"] for row in rows}) == len(rows), "Group collision")
    return sorted(rows, key=lambda row: row["group_key"])


def inspect_tw(m, geo, relations, source, sets):
    n_runs = verify_runs(m, geo, relations)
    names = [s.removeprefix("Library name: ") for s in m["!Sample_description"][0]]
    with gzip.open(FOLDER / "GSE305747_s40_preprocessed.txt.gz", "rt") as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader)
        require(header[4] == "gene_short_name", "Wrong symbol column")
        order = aligned_index(names, header[8:])
        values = []
        symbols = []
        for row in reader:
            require(len(row) == len(header), "Inconsistent library count")
            values.append([float(x) if x != "NA" else np.nan for x in row[8:]])
            symbols.append(row[4])
    labels = m["malignant transformation"][0]
    patients = m["patient"][0]
    rows = group_libraries(patients, labels, [i + 1 for i in order])
    require(
        len(rows) == 39 and sum(v["observed_transformation"] for v in rows) == 17,
        "Taiwan sample flow changed",
    )
    repeated = [v for v in rows if v["n_profiles"] > 1]
    require(len(repeated) == 1 and repeated[0]["n_profiles"] == 2, "Unexpected multiplicity")
    private_table("taiwan_groups.csv", rows)
    x = np.asarray(values)
    require(not np.isinf(x).any(), "Infinite value")
    ranges = []
    for k in SETS:
        mask = np.array([s in source and s in sets[k] for s in symbols])
        y = x[mask]
        # Count a symbol once even when duplicated. This is solely a QC diagnostic.
        present = {s for s, ok in zip(symbols, mask & np.isfinite(x).all(axis=1)) if ok}
        ranges.append(
            {
                "shared_gene_rows": len(y),
                "missing": int(np.isnan(y).sum()),
                "below_minus_100": int((y < -100).sum()),
                "fully_finite_symbols": len(present),
            }
        )

    def encoded(values):
        return (
            len({v[:1] for v in values}) == len({(v[:1], d) for v, d in zip(values, labels)}) == 2
        )

    return {
        "runs": n_runs,
        "libraries": len(names),
        "patient_groups": len(rows),
        "observed_events": sum(v["observed_transformation"] for v in rows),
        "single_profile_groups": sum(v["n_profiles"] == 1 for v in rows),
        "single_profile_events": sum(
            v["observed_transformation"] for v in rows if v["n_profiles"] == 1
        ),
        "repeated_groups": len(repeated),
        "verified_times": 0,
        "patient_prefix_encodes_status": encoded(patients),
        "library_prefix_encodes_status": encoded(names),
        "contiguous_status_blocks": 1 + sum(a != b for a, b in itertools.pairwise(labels)),
        "libraries_below_minus_100": int((x < -100).any(axis=0).sum()),
        "pathways": list(SETS),
        "shared_measurements": ranges,
    }


def uk_review():
    """Optional private manual transcription. Aggregate consistency cannot adjudicate a plot."""
    path = DATA / "uk_figure_review.csv"
    if not path.exists():
        return {"verified": False, "reason": "Local manual transcription absent"}
    require(digest(path.read_bytes()) == UK_REVIEW, "Review transcription before accepting edits")
    with path.open() as f:
        rows = list(csv.DictReader(f))
    results = {}
    with tarfile.open(FOLDER / "BJC_data.tar.gz", "r:gz") as archive:
        for cohort, expected in [("training", 20), ("validation", 23)]:
            (member,) = [m for m in archive if m.name.endswith("_" + cohort + ".txt")]
            with io.TextIOWrapper(archive.extractfile(member), encoding="utf-8") as f:
                header = next(csv.reader(f, delimiter="\t"))[1:]
            indexed = [row for row in rows if row["cohort"] == cohort]
            aligned_index(header, [row["expression_column"] for row in indexed])
            require(
                all(
                    r["sample_code"] == r["expression_column"].rsplit("_", 1)[1]
                    and r["observed_mt"] in ("0", "1")
                    for r in indexed
                ),
                "Unconfirmed figure match",
            )
            events = sum(int(r["observed_mt"]) for r in indexed)
            require(events == expected, "UK figure event count mismatch")
            results[cohort] = {"samples": len(indexed), "observed_events": events}
    require(len(rows) == 122 == len({r["sample_code"] for r in rows}), "Ambiguous figure key")
    return {
        "verified": True,
        "scope": "Header match and totals only. Provisional transcription.",
        **results,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true", help="Fetch missing public snapshots")
    args = parser.parse_args()
    check_sources(args.fetch)
    original = sources()
    _, probe, expr = read_matrix(original["GSE26549_series_matrix.txt.gz"])
    source = set(map_genes(original["GPL6244.annot.gz"], probe, expr[:1])[0])
    with original["h.all.v2025.1.Hs.symbols.gmt"].open() as f:
        sets = {
            name: set(genes) for name, _, *genes in csv.reader(f, delimiter="\t") if name in SETS
        }
    scans = {str(k): biosample_audit(k) for k in GROUPS}
    result = {
        "manifest_sha256": digest(MANIFEST.read_bytes()),
        "biosamples": scans,
        "records": sum(a["samples"] for a in scans.values()),
        "taiwan": inspect_tw(*geo_links(305747), source, sets),
        "UK_figure": uk_review(),
    }
    (OUT / "audit.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print("Verified", result["records"], "BioSample records. No new survival endpoints released.")


if __name__ == "__main__":
    main()
