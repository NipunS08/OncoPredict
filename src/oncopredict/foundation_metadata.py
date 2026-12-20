"""Screen public study identifiers only. No profiles, weights, outcomes or inference."""

import argparse
import csv
import gzip
import io
import json
import re
from collections import Counter
from pathlib import Path
from time import sleep
from urllib.parse import urlencode
from urllib.request import urlopen
from xml.etree import ElementTree

from .pretraining import require, sha

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/foundation"
TABLE = DATA / "studyMeta.tsv.gz"
COMMIT = "ec8cbf9cb69bc65418c0377cbec154a530eeddab"
SOURCE = f"https://raw.githubusercontent.com/shbrief/GenomicSuperSignature/{COMMIT}/inst/extdata/{TABLE.name}"
TRAIN_SHA = "8ef09c3942720ed58074676e98853f277e9ed11491bf12f98f3063ae2594916a"
ENA = "https://www.ebi.ac.uk/ena"
OUTPUT = ROOT / "reports/foundation_screen.json"
MAPPING = ROOT / "reports/foundation_projects.tsv"
TARGETS = {"PRJNA136631": ("GSE26549", None), "PRJNA1307543": ("GSE305747", "SRP610919")}
TITLE = re.compile(
    r"\b(?:oral|oropharyn\w*|tongue|mouth|buccal|gingiv\w*|leukoplak\w*|premalign\w*|"
    r"head.and.neck|HNSCC|OSCC|OPMD|squamous|GSE26549|GSE305747|leuco?plak\w*|"
    r"dysplas\w*|aerodigestive|retinoid\w*|isotretinoin|13-cis|fenretinide|"
    r"leukoerythroplak\w*|erythroplak\w*)\b",
    re.IGNORECASE,
)
STUDY = re.compile(r"[DES]RP\d+")
PROJECT = re.compile(r"PRJ(?:NA|EB|DB)\d+")
BATCH = 55


def obtain(path, url, fetch):
    if not path.exists() and fetch:
        path.parent.mkdir(exist_ok=True, parents=True)
        with urlopen(url, timeout=30) as response:
            body = response.read(500001)
        require(0 < len(body) <= 500000, "Unexpected metadata size")
        path.write_bytes(body)
        sleep(0.4)
    require(path.is_file(), f"Missing {path.name}. Fetch public metadata first.")
    return path


def training(path):
    require(sha(path) == TRAIN_SHA, "Upstream training metadata changed")
    # R write.table added a leading row name to each record, but not the header.
    with gzip.open(path, "rt", encoding="utf-8", newline="") as f:
        reader = csv.reader(f, delimiter=" ", skipinitialspace=True, escapechar="\\", strict=True)
        header = next(reader)
        require(
            header[0] == "studyName" and header[-2:] == ["RAVmodel_536", "title"],
            "Changed manifest schema",
        )
        rows = list(reader)
    require(
        len(rows) == len({r[1] for r in rows}) == 6457
        and all(len(r) == 9 and STUDY.fullmatch(r[1]) and r[7] in {"TRUE", "FALSE"} for r in rows),
        "Malformed study metadata",
    )
    titles = {r[1]: r[8] for r in rows if r[7] == "TRUE"}
    require(len(titles) == 536, "Unexpected number of pretraining studies")
    return titles


def map_url(ids):
    require(
        0 < len(ids) <= BATCH and all(STUDY.fullmatch(s) for s in ids), "Expected public study IDs"
    )
    query = " OR ".join(f'secondary_study_accession="{s}"' for s in ids)
    return (
        ENA
        + "/portal/api/search?"
        + urlencode(
            {
                "result": "study",
                "query": query,
                "fields": "study_accession,secondary_study_accession",
                "format": "tsv",
                "limit": 100,
            }
        )
    )


def read_map(path, ids):
    with path.open(newline="", encoding="utf-8") as f:
        reader = csv.reader(f, delimiter="\t", strict=True)
        require(
            next(reader, None) == ["study_accession", "secondary_study_accession"],
            "Unexpected ENA columns",
        )
        found = {}
        for primary, secondary in reader:
            require(
                PROJECT.fullmatch(primary) and secondary in ids and secondary not in found,
                "Unexpected or repeated project mapping",
            )
            found[secondary] = primary
        return found


def project_record(path):
    root = ElementTree.parse(path).getroot()
    projects = root.findall("PROJECT")
    require(len(projects) == 1, "Expected a single public project")
    project = projects[0]
    primary = project.findtext("IDENTIFIERS/PRIMARY_ID")
    secondary = project.findtext("IDENTIFIERS/SECONDARY_ID")
    geo = project.findtext("IDENTIFIERS/EXTERNAL_ID[@namespace='GEO']")
    require(
        project.get("accession") == primary and PROJECT.fullmatch(primary or ""),
        "Invalid project XML",
    )
    return primary, secondary, geo


def screen(fetch=False):
    titles = training(obtain(TABLE, SOURCE, fetch))
    ids = sorted(titles)
    flagged = {s for s, t in titles.items() if TITLE.search(t)}
    found = {}
    evidence = {}
    for i in range(0, len(ids), BATCH):
        part = ids[i : i + BATCH]
        path = obtain(DATA / f"projects_{i // BATCH:02d}.tsv", map_url(part), fetch)
        found.update(read_map(path, part))
    for key in sorted(set(TARGETS) | flagged):
        path = obtain(DATA / f"{key}.xml", ENA + "/browser/api/xml/" + key, fetch)
        project, secondary, geo = project_record(path)
        if key in TARGETS:
            require(
                project == key and (geo, secondary) == TARGETS[key],
                "Target project identity changed",
            )
        else:
            require(
                secondary == key and project == found.get(key), "Flagged project identity changed"
            )
        evidence[key] = {"project": project, "study": secondary, "geo": geo, "sha256": sha(path)}
    matches = {
        s: found.get(s)
        for s in ids
        if found.get(s) in TARGETS or s in {v[1] for v in TARGETS.values()}
    }
    summary = {
        "source_revision": COMMIT,
        "source_sha256": TRAIN_SHA,
        "studies": len(ids),
        "prefixes": dict(Counter(s[:3] for s in ids)),
        "mapped": len(found),
        "unique_projects": len(set(found.values())),
        "unresolved": sorted(set(ids) - found.keys()),
        "flagged": sorted(flagged),
        "project_records": evidence,
        "direct_matches": matches,
        "patient_overlap": "unresolved",
        "transfer_ready": False,
        "external_scoring": False,
    }
    stream = io.StringIO()
    writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
    writer.writerow(["study", "project", "title_flag"])
    writer.writerows((s, found.get(s, ""), int(s in flagged)) for s in ids)
    return summary, stream.getvalue()


def run(fetch=False, verify=False):
    summary, text = screen(fetch)
    for path, content in (
        (MAPPING, text),
        (OUTPUT, json.dumps(summary, sort_keys=True, indent=2) + "\n"),
    ):
        if verify:
            require(path.read_text() == content, f"Changed transfer evidence in {path.name}")
        else:
            path.write_text(content)
    print(
        "Checked",
        summary["mapped"],
        "of",
        summary["studies"],
        "project mappings.",
        "Direct matches",
        summary["direct_matches"],
        "Participant overlap remains unresolved.",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    run(args.fetch, args.verify)
