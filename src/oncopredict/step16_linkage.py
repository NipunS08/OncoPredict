"""Aggregate linkage check for Gan et al. (2022) supplementary tables 1 and 3.

Only the two pinned worksheets are supported. Matching specimen keys across the
tables does not establish patient independence or the time of an invasive event.
"""

import hashlib
import io
import json
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree
from zipfile import ZipFile

MANIFEST = Path(__file__).resolve().parents[2] / "configs/step16_sources.json"
ASSAY = {"B": "Sample type", "C": "Pathology grading", "D": "Sample ID", "E": "RNA sequencing"}
CLINICAL = {
    "A": "ID",
    "B": "Pathological evaluation",
    "C": "Date of diagnosis",
    "D": "Last follow up date",
    "E": "Duration (months)",
    "F": "Progression status",
    "G": "History of OSCC",
}


def _check(ok, reason):
    if not ok:
        raise ValueError(reason)


def _value(cell, strings):
    # The audited columns only contain shared strings, blanks and integral numbers.
    _check(cell.find("{*}f") is None, "Unexpected calculated cell")
    raw = cell.findtext("{*}v")
    if raw is None:
        return None
    kind = cell.get("t", "n")
    _check(kind in ("n", "s") and raw.isascii() and raw.isdecimal(), "Unexpected cell type")
    n = int(raw)
    if kind == "n":
        return n
    _check(n < len(strings), "Invalid shared string index")
    return strings[n]


def _sheet(content, columns):
    with ZipFile(io.BytesIO(content)) as book:
        shared = ElementTree.fromstring(book.read("xl/sharedStrings.xml"))
        strings = ["".join(t.text or "" for t in s.findall(".//{*}t")) for s in shared]
        sheet = ElementTree.fromstring(book.read("xl/worksheets/sheet1.xml"))
    rows = sheet.findall("{*}sheetData/{*}row")
    _check(len(rows) == 129, "Unexpected worksheet size")
    records = []
    for number, row in enumerate(rows[1:], 2):
        _check(row.get("r") == str(number), "Unexpected row order")
        record = {}
        for col, key in columns.items():
            cells = row.findall(f"{{*}}c[@r='{col}{number}']")
            _check(len(cells) == 1, "Missing or duplicate cell")
            record[key] = _value(cells[0], strings)
        if number == 2:
            _check(all(k == v for k, v in record.items()), "Changed headers or duration units")
        else:
            records.append(record)
    return records


def _index(rows, field):
    out = {}
    for r in rows:
        key = r[field]
        # Preserve text exactly. Never cast a string that resembles a numeric identifier.
        _check(type(key) is int or isinstance(key, str) and key.strip(), "Invalid specimen key")
        _check(key not in out, "Duplicate specimen key")
        out[key] = r
    return out


def _recount(assay, clinical):
    samples, visits = _index(assay, "Sample ID"), _index(clinical, "ID")
    _check(samples.keys() == visits.keys(), "Unmatched specimen keys")
    statuses, histories, grades = Counter(), Counter(), Counter()
    leukoplakia = missing = agreements = 0
    durations = []
    for key, sample in samples.items():
        tissue = sample["Sample type"]
        _check(isinstance(tissue, str) and tissue.strip(), "Missing tissue classification")
        if tissue.strip() != "Oral leukoplakia":
            continue
        leukoplakia += 1
        visit = visits[key]
        grade = sample["Pathology grading"]
        _check(grade == visit["Pathological evaluation"], "Inconsistent tissue classification")
        assay_type = sample["RNA sequencing"]
        if assay_type is None:
            missing += 1
            continue
        _check(isinstance(assay_type, str), "Unknown assay assignment")
        if assay_type.strip() in ("Pilot", "no"):
            continue
        _check(assay_type in ("Experiment", "Pilot + Experiment"), "Unknown assay assignment")
        _check(grade in ("Moderate OED", "Severe OED"), "Unexpected RNA experiment grade")
        status = visit["Progression status"]
        duration = visit["Duration (months)"]
        statuses[status] += 1
        if status == "unknown":
            _check(duration == "unknown", "Duration present with unknown progression")
            continue
        _check(status in ("Progressed to OSCC", "No progression"), "Ambiguous progression")
        history = visit["History of OSCC"]
        _check(history in ("yes", "no", "unknown"), "Ambiguous history")
        start, end = visit["Date of diagnosis"], visit["Last follow up date"]
        _check(
            all(type(v) is int and v > 0 for v in (start, end, duration)) and end >= start,
            "Invalid or missing follow-up fields",
        )
        # Numeric dates on this worksheet use Excel day serials. A day difference
        # needs no calendar epoch. This checks last contact, never time to cancer.
        agreements += abs((end - start) / 30.4375 - duration) <= 1
        durations.append(duration)
        grades[grade] += 1
        histories[history] += 1
    _check(bool(durations), "No measurable follow-up")
    return {
        "matched_samples": len(samples),
        "leukoplakia": leukoplakia,
        "missing_rna_assignment": missing,
        "rna_experiment_leukoplakia": statuses.total(),
        "unknown_progression": statuses["unknown"],
        "known_progression": len(durations),
        "progressed_to_oscc": statuses["Progressed to OSCC"],
        "no_progression": statuses["No progression"],
        "moderate_oed": grades["Moderate OED"],
        "severe_oed": grades["Severe OED"],
        "prior_oscc_yes": histories["yes"],
        "prior_oscc_no": histories["no"],
        "prior_oscc_unknown": histories["unknown"],
        "min_months": min(durations),
        "max_months": max(durations),
        "duration_agrees_with_last_followup": agreements,
    }


def linkage(folder: Path) -> dict:
    """Validate the pinned public evidence and return only specimen-level aggregate counts."""
    sources = json.loads(MANIFEST.read_text())["sources"]
    hashes = {s["file"]: s["sha256"] for s in sources}
    tables = []
    for name, columns in (("Table_1.xlsx", ASSAY), ("Table_3.xlsx", CLINICAL)):
        data = (folder / name).read_bytes()
        _check(hashlib.sha256(data).hexdigest() == hashes[name], "Changed Gan supplement")
        tables.append(_sheet(data, columns))
    summary = _recount(*tables)
    _check(
        (summary["matched_samples"], summary["rna_experiment_leukoplakia"]) == (127, 31)
        and (summary["progressed_to_oscc"], summary["no_progression"]) == (2, 10)
        and summary["known_progression"] == summary["duration_agrees_with_last_followup"] == 12
        and summary["unknown_progression"] == 19
        and (summary["min_months"], summary["max_months"]) == (2, 50)
        and (summary["prior_oscc_yes"], summary["prior_oscc_no"], summary["prior_oscc_unknown"])
        == (1, 9, 2),
        "Published sample linkage disagrees with the audited counts",
    )
    return summary
