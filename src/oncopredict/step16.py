"""Check external study metadata. Never output patient records or enable inference."""

import argparse
import csv
import gzip
import hashlib
import json
import re
from collections import Counter
from pathlib import Path
from time import sleep
from urllib.parse import parse_qs, urlsplit
from urllib.request import urlopen

from .readiness import check

ROOT = Path(__file__).resolve().parents[2]
CONFIG = ROOT / "configs"
DATA = ROOT / "data/step16"
OUTPUT = ROOT / "reports/step16_audit.json"
SOURCE = CONFIG / "step16_sources.json"
DECISIONS = CONFIG / "step16_decisions.json"
ORIGINAL = ROOT / "reports/geo_search.tsv"
TRUSTED = {"eutils.ncbi.nlm.nih.gov", "ftp.ncbi.nlm.nih.gov", "pmc-oa-opendata.s3.amazonaws.com"}
ACC = re.compile(r"GSE[1-9][0-9]*")
SPECIAL = {
    ("GSE213346", "clinical type (oral mucosa at one-year follow-up)"): {"SOLP", "REOLP"},
    ("GSE131567", "time"): {"fresh"},
    ("GSE319719", "genotype"): {"Denovo OSCC", "OSMF to OSCC"},
}


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sources(fetch):
    manifest = json.loads(SOURCE.read_text())
    entries = manifest["sources"]
    names = {entry["file"] for entry in entries}
    matrices = {f.split("_")[0] for f in names if f.endswith("_series_matrix.txt.gz")}
    require(
        names
        == {f"{a}_series_matrix.txt.gz" for a in matrices}
        | {
            "esearch.json",
            "summary0.json",
            "summary40.json",
            "summary80.json",
            "Table_1.xlsx",
            "Table_3.xlsx",
        }
        and len(names) == len(entries) == 29
        and all(ACC.fullmatch(a) for a in matrices),
        "Invalid source inventory",
    )
    if fetch:
        DATA.mkdir(mode=0o700, parents=True, exist_ok=True)
    for entry in entries:
        name = entry["file"]
        path = DATA / name
        url = urlsplit(entry["url"])
        require(
            url.scheme == "https" and url.hostname in TRUSTED and not path.is_symlink(),
            "Invalid source",
        )
        if name == "esearch.json":
            require(parse_qs(url.query).get("term") == [manifest["search"]], "Search term changed")
        if fetch and not path.exists():
            with urlopen(entry["url"], timeout=60) as response:
                raw = response.read()
            require(
                hashlib.sha256(raw).hexdigest() == entry["sha256"],
                f"New version of {name}, review separately",
            )
            with path.open("xb") as stream:
                stream.write(raw)
            sleep(0.4)
        require(
            path.is_file() and sha(path) == entry["sha256"],
            f"Missing or changed public source {name}",
        )
    return matrices


def matrix(path, accession, expected, *, summaries=None):
    """Read the header only. Export field names, never free-text specimen values."""
    require(ACC.fullmatch(accession) and type(expected) is int and expected > 0, "Invalid series")
    series = samples = complete = False
    fields = set()
    with gzip.open(path, "rt", encoding="utf-8") as f:
        for line in f:
            if line.rstrip("\r\n") == "!series_matrix_table_begin":
                complete = True
                break
            if not line.startswith(
                (
                    "!Series_geo_accession",
                    "!Sample_geo_accession",
                    "!Sample_characteristics_ch1",
                    "!Sample_characteristics_ch2",
                )
            ):
                continue
            try:
                k, *values = next(csv.reader([line], delimiter="\t", strict=True))
            except csv.Error as exc:
                raise ValueError("Malformed matrix header") from exc
            if k == "!Series_geo_accession":
                require(
                    not series and values == [accession], "Missing, duplicate or wrong accession"
                )
                series = True
                continue
            require(len(values) == expected, "Unmatched sample count")
            if k == "!Sample_geo_accession":
                require(
                    not samples
                    and len(set(values)) == expected
                    and all(re.fullmatch(r"GSM[1-9][0-9]*", v) for v in values),
                    "Invalid or duplicate sample keys",
                )
                samples = True
                continue
            require(
                k in {"!Sample_characteristics_ch1", "!Sample_characteristics_ch2"},
                "Unexpected channel",
            )
            parts = [value.partition(":") for value in values]
            labels = {name.strip().lower() for name, _, _ in parts}
            require(
                len(labels) == 1
                and "" not in labels
                and all(sep and v.strip() for _, sep, v in parts),
                "Mixed or missing characteristic labels or values",
            )
            field = labels.pop()
            fields.add(field)
            if summaries is not None and (accession, field) in SPECIAL:
                values = Counter(v.strip() for _, _, v in parts)
                require(
                    accession not in summaries and set(values) == SPECIAL[accession, field],
                    "Unexpected endpoint categories",
                )
                summaries[accession] = {"field": field, "counts": dict(values)}
    require(series and samples and complete and fields, "Incomplete series matrix header")
    return {"records": expected, "fields": sorted(fields)}


def combine(original, returned, matrices, decisions):
    found = set(returned)
    new = found - original
    union = found | original
    require(
        all(isinstance(code, str) and ACC.fullmatch(code) for code in union), "Invalid accession"
    )
    require(len(found) == len(returned), "Duplicate returned accession")
    require(matrices <= union, "Matrix outside catalogue")
    require(
        set(decisions) == new | matrices
        and all(isinstance(v, str) and v.strip() for v in decisions.values()),
        "Missing, blank or extra decisions",
    )
    return {
        "previous": len(original),
        "returned": len(found),
        "overlap": len(found & original),
        "added": len(new),
        "union": len(union),
        "matrices": len(matrices),
        "new_matrices": len(matrices & new),
    }


def catalogue():
    with ORIGINAL.open(newline="") as f:
        original = list(csv.DictReader(f, delimiter="\t"))
    old = {r["accession"]: int(r["GEO_records"]) for r in original}
    require(len(original) == len(old) == 164, "Changed original census")
    request = json.loads((DATA / "esearch.json").read_text())["esearchresult"]
    ids = request["idlist"]
    require(len(ids) == len(set(ids)) == int(request["count"]) == 85, "Incomplete search")
    new = {}
    for offset in (0, 40, 80):
        answer = json.loads((DATA / f"summary{offset}.json").read_text())["result"]
        require(answer["uids"] == ids[offset : offset + 40], "Wrong study batch")
        for key in answer["uids"]:
            item = answer[key]
            a, n = item["accession"], item["n_samples"]
            require(
                item["entrytype"] == "GSE"
                and item["uid"] == key
                and a not in new
                and a == f"GSE{int(key) - 200000000}"
                and n > 0
                and old.get(a, n) == n,
                "Inconsistent GEO summaries",
            )
            new[a] = n
    return old, new, request["warninglist"]["quotedphrasesnotfound"]


def audit(fetch=False):
    from .step16_linkage import linkage

    permissions = check()
    require(
        permissions["status"] == "blocked" and not permissions["external_predictions_allowed"],
        "Cohort contract changed",
    )
    matrices = sources(fetch)
    old, new, warnings = catalogue()
    decisions = json.loads(DECISIONS.read_text())
    totals = combine(set(old), list(new), matrices, decisions)
    sizes = old | new
    records = {}
    categories = {}
    for a in sorted(decisions):
        entry = {
            "in_previous": a in old,
            "in_expansion": a in new,
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + a,
            "review": "matrix header" if a in matrices else "series summary",
            "records": sizes[a],
            "reason": decisions[a],
        }
        if a in matrices:
            entry.update(
                matrix(DATA / f"{a}_series_matrix.txt.gz", a, sizes[a], summaries=categories)
            )
        records[a] = entry
    require(set(categories) == {a for a, _ in SPECIAL}, "Missing endpoint fields")
    return {
        "snapshot": json.loads(SOURCE.read_text())["date"],
        "input_sha256": {
            p.name: sha(p)
            for p in (
                SOURCE,
                DECISIONS,
                ORIGINAL,
                CONFIG / "cohort_roles.tsv",
                CONFIG / "compatibility.json",
            )
        },
        "catalogue": totals,
        "quoted_phrases_not_found": warnings,
        "previous_registry": permissions,
        "geo_review": records,
        "field_checks": categories,
        "gan_supplements": linkage(DATA),
        "external_evaluations_run": 0,
    }


def run(fetch=False, verify=False):
    data = audit(fetch)
    content = json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + "\n"
    if verify:
        require(OUTPUT.read_text() == content, "Step 16 audit differs")
    else:
        OUTPUT.write_text(content)
    print("Checked public metadata", data["catalogue"])
    print("Verified external eligibility remains blocked. No patient scoring.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--verify", action="store_true")
    run(**vars(parser.parse_args()))
