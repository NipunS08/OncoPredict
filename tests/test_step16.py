"""Metadata-only audits use fictional headers and accessions, never a remote service."""

import gzip

import pytest

from oncopredict.step16 import combine, matrix

SERIES = '!Series_geo_accession\t"GSE101"'
SAMPLES = '!Sample_geo_accession\t"GSM10"\t"GSM20"'
TISSUE = '!Sample_characteristics_ch1\t"Tissue: buccal"\t"Tissue: tongue"'
MARKER = "!series_matrix_table_begin"


def write_matrix(tmp_path, rows):
    path = tmp_path / "fixture.txt.gz"
    path.write_bytes(gzip.compress(("\r\n".join(rows) + "\r\n").encode()))
    return path


def test_matrix_returns_only_unique_field_names_and_sample_count(tmp_path):
    path = write_matrix(
        tmp_path,
        [
            SERIES,
            "",
            SAMPLES,
            '!Sample_title\t"private A"\t"private B"',
            TISSUE,
            '!Sample_characteristics_ch1\t"Stage: missing"\t"Stage: mild"',
            '!Sample_characteristics_ch2\t"tissue: control"\t"tissue: control"',
            '!Sample_characteristics_ch2\t"Clinical Type: label: a"\t"Clinical Type: label: b"',
            MARKER,
            '"ID_REF"\t"GSM10"\t"GSM20"',
            "probe1\t0.2\t0.8",
            "!Sample_characteristics_ch1\tinvalid",
        ],
    )
    assert matrix(path, "GSE101", 2) == {
        "records": 2,
        "fields": ["clinical type", "stage", "tissue"],
    }


@pytest.mark.parametrize(
    "rows",
    [
        [SAMPLES, TISSUE, MARKER],
        [SERIES.replace("101", "102"), SAMPLES, TISSUE, MARKER],
        [SERIES, SERIES, SAMPLES, TISSUE, MARKER],
        [SERIES + '\t"GSE102"', SAMPLES, TISSUE, MARKER],
        [SERIES, TISSUE, MARKER],
        [SERIES, SAMPLES, SAMPLES, TISSUE, MARKER],
        [SERIES, SAMPLES.replace("GSM20", "GSM10"), TISSUE, MARKER],
        [SERIES, SAMPLES.replace("GSM20", "GSE20"), TISSUE, MARKER],
        [SERIES, SAMPLES.replace("GSM20", ""), TISSUE, MARKER],
        [SERIES, SAMPLES.replace("GSM20", "GSM20extra"), TISSUE, MARKER],
        [SERIES, SAMPLES, TISSUE],
        [SERIES, SAMPLES, TISSUE, "!series_matrix_table_beginning"],
        [SERIES, SAMPLES, MARKER, TISSUE],
    ],
)
def test_matrix_rejects_ambiguous_or_incomplete_headers(tmp_path, rows):
    with pytest.raises(ValueError):
        matrix(write_matrix(tmp_path, rows), "GSE101", 2)


@pytest.mark.parametrize("channel", [1, 2])
@pytest.mark.parametrize(
    "cells",
    [
        '"time: fresh"',
        '"time: fresh"\t"time: stored"\t"time: stored"',
        '"time: fresh"\t"age: 29"',
        '"time: fresh"\t"stored"',
        '"fresh"\t"fresh"',
        '": fresh"\t": fresh"',
        '"   : fresh"\t"   : fresh"',
        '""\t""',
    ],
)
def test_malformed_field_does_not_pass_because_another_row_is_valid(tmp_path, channel, cells):
    row = f"!Sample_characteristics_ch{channel}\t{cells}"
    path = write_matrix(tmp_path, [SERIES, SAMPLES, TISSUE, row, MARKER])
    with pytest.raises(ValueError):
        matrix(path, "GSE101", 2)


def test_matrix_checks_declared_size_against_header(tmp_path):
    path = write_matrix(tmp_path, [SERIES, SAMPLES, TISSUE, MARKER])
    with pytest.raises(ValueError):
        matrix(path, "GSE101", 3)


def inventory():
    # GSE101 is a prior series inspected in detail only now. GSE104 gets summary review.
    return {
        "original": {"GSE101", "GSE102", "GSE105"},
        "returned": ["GSE104", "GSE102", "GSE103"],
        "matrices": {"GSE103", "GSE101"},
        "decisions": {
            "GSE101": "Wrong tissue",
            "GSE103": "Histology only",
            "GSE104": "Different assay",
        },
    }


def test_search_counts_overlap_once_and_tracks_review_depth():
    assert combine(**inventory()) == {
        "previous": 3,
        "returned": 3,
        "overlap": 1,
        "added": 2,
        "union": 5,
        "matrices": 2,
        "new_matrices": 1,
    }


@pytest.mark.parametrize("field", ["original", "returned", "matrices"])
@pytest.mark.parametrize("bad_code", ["GSM110", "GSE", "GSE-9", "GSE110extra", ""])
def test_invalid_series_code_cannot_enter_catalogue(field, bad_code):
    args = inventory()
    if field == "original":
        args["original"].add(bad_code)
    elif field == "returned":
        args["returned"].append(bad_code)
        args["decisions"][bad_code] = "Unrelated"
    else:
        args["matrices"].add(bad_code)
    with pytest.raises(ValueError):
        combine(**args)


def test_duplicate_query_hits_cannot_silently_collapse():
    args = inventory()
    args["returned"].append("GSE102")
    with pytest.raises(ValueError):
        combine(**args)


def test_matrix_needs_an_auditable_search_origin_even_with_a_decision():
    args = inventory()
    args["matrices"].add("GSE110")
    args["decisions"]["GSE110"] = "Unrelated"
    with pytest.raises(ValueError):
        combine(**args)


@pytest.mark.parametrize("key", ["GSE101", "GSE103", "GSE104"])
def test_missing_decision_at_either_review_depth(key):
    args = inventory()
    del args["decisions"][key]
    with pytest.raises(ValueError):
        combine(**args)


def test_prior_hit_outside_matrix_review_cannot_gain_an_untracked_decision():
    args = inventory()
    args["decisions"]["GSE102"] = "Unrelated"
    with pytest.raises(ValueError):
        combine(**args)


@pytest.mark.parametrize("reason", ["", "  \t "])
def test_each_exclusion_needs_a_reason(reason):
    args = inventory()
    args["decisions"]["GSE104"] = reason
    with pytest.raises(ValueError):
        combine(**args)
