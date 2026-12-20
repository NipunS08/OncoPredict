import csv
import gzip

import pytest

from oncopredict import screen


def test_multiple_biopsies_are_not_additional_events():
    assert screen.collapse_status(["a", "a", "b"], ["Yes", "Yes", "No"]) == {"Yes": 1, "No": 1}
    with pytest.raises(ValueError, match="Discordant"):
        screen.collapse_status(["a", "a"], ["Yes", "No"])
    with pytest.raises(ValueError, match="Unknown"):
        screen.collapse_status(["b"], ["unknown"])


def test_observed_coverage_is_distinct_from_shared_coverage():
    result = screen.overlap(["a", "b", "b", "z", "-", ""], {"a", "b", "c"}, [{"b", "z"}, {"c"}])
    assert result == {"symbols": 3, "shared": 2, "panel": [2, 0], "shared_panel": [1, 0]}


def test_tissue_join_counts_missing_and_uses_finite_duplicate_rows(monkeypatch, tmp_path):
    monkeypatch.setattr(screen, "FOLDER", tmp_path)
    meta = {
        "!Sample_description": [["Library name: a", "Library name: b"]],
        "malignant transformation": [["Yes", "No"]],
        "patient": [["x", "y"]],
    }
    monkeypatch.setattr(screen, "metadata", lambda _: meta)
    with gzip.open(tmp_path / "GSE305747_s40_preprocessed.txt.gz", "wt") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["id"] * 4 + ["gene_short_name"] + ["id"] * 3 + ["b", "a"])
        for gene, b, a in [("A", "NA", 1), ("A", 2, "NA"), ("B", 0, "NA")]:
            w.writerow([""] * 4 + [gene] + [""] * 3 + [b, a])
    result = screen.taiwan({"A", "B"}, [{"A"}, {"B"}])
    assert result["missing"] == 3
    assert result["entries"] == 6
    assert result["complete"]["shared_panel"] == [1, 0]
    meta["!Sample_description"][0][0] = "Library name: c"
    with pytest.raises(ValueError, match="join mismatch"):
        screen.taiwan({"A", "B"}, [{"A"}, {"B"}])


def test_check_files_fails_on_changed_content(monkeypatch, tmp_path):
    monkeypatch.setattr(screen, "FOLDER", tmp_path)
    manifest = tmp_path / "manifest.tsv"
    manifest.write_text("file\tsha256\turl\nfile.gz\tinvalid\thttps://example.org/file.gz\n")
    monkeypatch.setattr(screen, "MANIFEST", manifest)
    (tmp_path / "file.gz").write_bytes(b"changed")
    with pytest.raises(ValueError, match="Invalid hash"):
        screen.inputs(fetch=False)
