"""Pinned, local-only inputs for the Step 20 transfer experiment."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
from tempfile import NamedTemporaryFile
from time import sleep
from urllib.request import urlopen

from . import foundation_metadata as screen
from .cohort import ROOT, require

DATA = screen.DATA
CONFIG = ROOT / "configs/foundation.json"
PROTOCOL = ROOT / "docs/foundation_protocol.md"
SOURCES = ROOT / "configs/foundation_sources.json"
PLAN = json.loads(CONFIG.read_text())
FILES = json.loads(SOURCES.read_text())
PINNED = {
    SOURCES: "f969623a9f419c5e38b91e7b34aac6c0bbd533f07c0b2c5090f45983b50d1604",
    ROOT
    / "configs/foundation_rehearsal.json": "baf16fbe0a16219d649ddb6b4db73cd6791193f9ab8098fa56bc08786c46b909",
    ROOT
    / "docs/foundation_rehearsal.md": "1f08bded99ade834e570be6c939b1441693147df552b4325223e88684ae84b02",
    CONFIG: "8c0d35367d1636fc798e251141d82654962f96d6647e64b6808c16eb20bce25d",
    PROTOCOL: "6fb829bce3f41c5c13d7cd29aac917a1ace3be68143bcc5e2c485358abd2cca1",
    ROOT / "configs/protocol.json": PLAN["protocol_sha256"],
    ROOT / "configs/cohort_roles.tsv": PLAN["roles_sha256"],
}


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def verify_plan():
    for path, expected in PINNED.items():
        require(digest(path) == expected, f"Changed protocol or role in {path.name}")
    with (ROOT / "configs/cohort_roles.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    allowed = [r["cohort"] for r in rows if r["allow_training"] == "yes"]
    require(
        allowed == [PLAN["cohort"]] == ["GSE26549_baseline"]
        and not PLAN["external_scoring"]
        and all(r["allow_external_survival"] == "no" for r in rows),
        "Source only. Check cohort permissions.",
    )


def ensure(path, record, fetch=False):
    """Only install a completed, digest-verified download. Never replace existing records."""
    if not path.exists() and fetch:
        path.parent.mkdir(exist_ok=True, parents=True)
        print("Retrieving", path.name, flush=True)
        with NamedTemporaryFile(dir=path.parent) as tmp:
            with urlopen(record["url"], timeout=180) as response:
                while chunk := response.read(1024 * 1024):
                    tmp.write(chunk)
            tmp.flush()
            require(digest(Path(tmp.name)) == record["sha256"], f"Upstream change in {path.name}")
            path.hardlink_to(tmp.name)
        sleep(0.4)
    require(path.is_file(), f"Missing {path.name}. See make foundation-fetch")
    require(digest(path) == record["sha256"], f"Changed input {path.name}")


def supplemental(directory):
    """Require exact accession evidence. Never infer a project from a shared title."""
    for geo, study in [("GSE84023", "SRP077921"), ("GSE33480", "SRP014320")]:
        lines = (directory / f"{geo}.txt").read_text().splitlines()
        require(
            lines[0] == "^SERIES = " + geo
            and f"!Series_relation = SRA: https://www.ncbi.nlm.nih.gov/sra?term={study}" in lines,
            "Missing GEO study link",
        )
        if geo == "GSE84023":
            require(
                "!Series_relation = BioProject: https://www.ncbi.nlm.nih.gov/bioproject/PRJNA327834"
                in lines,
                "Missing GEO BioProject",
            )

    def read(name):
        return json.loads((directory / name).read_text())

    query = read("srp014320_uids.json")["esearchresult"]
    links = read("srp014320_alllinks.json")["linksets"]
    project = read("encode_prjna.json")["result"]["30709"]
    require(
        query["querytranslation"] == "SRP014320[All Fields]"
        and int(query["count"]) == len(set(query["idlist"])) == len(links) == 24
        and sorted([row["ids"] for row in links]) == sorted([[s] for s in query["idlist"]])
        and project["project_acc"] == "PRJNA30709",
        "Incomplete ENCODE evidence",
    )
    for row in links:
        direct = [
            db["links"]
            for db in row["linksetdbs"]
            if db["linkname"] == "sra_bioproject" and db["dbto"] == "bioproject"
        ]
        require(row["dbfrom"] == "sra" and direct == [["30709"]], "Ambiguous direct link")
    other = read("mtab4801.json")
    require(
        other["accno"] == "E-MTAB-4801"
        and '"ERP113092"' in json.dumps(other)
        and "ERP023082" not in json.dumps(other),
        "Review title ambiguity",
    )
    return {"SRP014320": "PRJNA30709", "SRP077921": "PRJNA327834"}


def provenance(fetch=False):
    verify_plan()
    screen.run(fetch=fetch, verify=True)
    for name, record in FILES.items():
        ensure(DATA / name, record, fetch)
    original = json.loads(screen.OUTPUT.read_text())
    extra = supplemental(DATA)
    require(
        not original["direct_matches"]
        and not set(extra.values()).intersection(screen.TARGETS)
        and set(original["unresolved"]) == set(extra) | {"ERP023082"},
        "Review possible project overlap or changed evidence",
    )
    return {
        "mapped": original["mapped"] + len(extra),
        "additional_links": extra,
        "unresolved": ["ERP023082"],
        "direct_matches": [],
        "donor_independence": "unknown",
        "external_scoring": False,
        "inputs": {name: rec["sha256"] for name, rec in FILES.items()},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    print(json.dumps(provenance(parser.parse_args().fetch), indent=2))
