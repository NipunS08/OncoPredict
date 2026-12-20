"""Metadata-only checks. No network, study files, model or outcome needed."""

from urllib.parse import parse_qs, urlsplit

import pytest

from oncopredict import foundation_metadata as screen


def test_query_requests_public_identifiers_only():
    params = parse_qs(urlsplit(screen.map_url(["ERP001", "SRP002"])).query)
    assert params["result"] == ["study"]
    assert params["fields"] == ["study_accession,secondary_study_accession"]
    assert params["query"] == [
        'secondary_study_accession="ERP001" OR secondary_study_accession="SRP002"'
    ]
    for bad in ([], ["SRP123 & query"], ["GSE123"], ["SRR123"], ["SRP01"] * 56):
        with pytest.raises(ValueError):
            screen.map_url(bad)


def test_missing_studies_stay_missing_and_unknown_rejected(tmp_path):
    p = tmp_path / "ids.tsv"
    h = "study_accession\tsecondary_study_accession\n"
    item = "PRJNA234\tSRP123\n"
    p.write_text(h + item)
    assert screen.read_map(p, ["SRP123", "ERP234"]) == {"SRP123": "PRJNA234"}
    for text in (
        "",
        h + item * 2,
        h + item.replace("SRP123", "SRP444"),
        h + item.replace("PRJNA", "GSE"),
    ):
        p.write_text(text)
        with pytest.raises(ValueError):
            screen.read_map(p, ["SRP123"])


def test_screen_retains_positive_hits_and_cannot_enable_inference(tmp_path, monkeypatch):
    monkeypatch.setattr(screen, "DATA", tmp_path)
    titles = {
        "SRP123": "oral squamous tumor",
        "ERP456": "temporal expression",
        "SRP610919": "unflagged",
    }
    monkeypatch.setattr(screen, "training", lambda path: titles)
    monkeypatch.setattr(screen, "obtain", lambda path, url, fetch: path)
    records = {
        "PRJNA1307543": ("PRJNA1307543", "SRP610919", "GSE305747"),
        "PRJNA136631": ("PRJNA136631", None, "GSE26549"),
        "SRP123": ("PRJNA136631", "SRP123", None),
    }
    monkeypatch.setattr(screen, "project_record", lambda path: records[path.stem])
    monkeypatch.setattr(screen, "sha", lambda path: "fixture")
    (tmp_path / "projects_00.tsv").write_text(
        "study_accession\tsecondary_study_accession\nPRJNA136631\tSRP123\n"
    )
    data, tsv = screen.screen()
    assert data["direct_matches"] == {"SRP123": "PRJNA136631", "SRP610919": None}
    assert data["unresolved"] == ["ERP456", "SRP610919"]
    assert "ERP456\t\t0" in tsv and data["flagged"] == ["SRP123"]
    assert data["patient_overlap"] == "unresolved"
    assert not data["transfer_ready"] and not data["external_scoring"]


def test_check_xml_identity_and_manifest_pin(tmp_path):
    xml = tmp_path / "source.xml"
    xml.write_text(
        '<PROJECT_SET><PROJECT accession="PRJNA01"><IDENTIFIERS><PRIMARY_ID>PRJNA01</PRIMARY_ID><EXTERNAL_ID namespace="GEO">GSE1</EXTERNAL_ID></IDENTIFIERS></PROJECT></PROJECT_SET>'
    )
    assert screen.project_record(xml) == ("PRJNA01", None, "GSE1")
    xml.write_text(xml.read_text().replace("PRJNA01", "PRJNA02", 1))
    with pytest.raises(ValueError, match="XML"):
        screen.project_record(xml)
    with pytest.raises(ValueError, match="metadata changed"):
        screen.training(xml)
    with pytest.raises(ValueError, match="Missing"):
        screen.obtain(tmp_path / "absent", "", False)
