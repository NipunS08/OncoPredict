"""Synthetic input checks for the aggregate publication-table recount."""

from pathlib import Path
from xml.etree.ElementTree import fromstring

import pytest

from oncopredict.step16_linkage import _recount, _value, linkage


def sample(key, assay="Experiment", grade="Moderate OED"):
    return {
        "Sample ID": key,
        "Sample type": "Oral leukoplakia ",
        "Pathology grading": grade,
        "RNA sequencing": assay,
    }


def visit(key, status="No progression", grade="Moderate OED"):
    return {
        "ID": key,
        "Pathological evaluation": grade,
        "Date of diagnosis": 50000,
        "Last follow up date": 50120,
        "Duration (months)": "unknown" if status == "unknown" else 4,
        "Progression status": status,
        "History of OSCC": "unknown",
    }


def test_link_by_exact_typed_key_only_and_separate_missing_status():
    number = _value(fromstring('<c t="n"><v>1</v></c>'), [])
    text = _value(fromstring('<c t="s"><v>0</v></c>'), ["1"])
    specimens = [
        sample(number),
        sample(text, "Pilot + Experiment", "Severe OED"),
        sample(3),
        sample(4, "Pilot "),
        sample(5, None),
    ]
    visits = [
        visit(text, "Progressed to OSCC", "Severe OED"),
        visit(3, "unknown"),
        visit(number),
        visit(4),
        visit(5),
    ]
    out = _recount(specimens, visits)
    assert out == _recount(specimens, visits[::-1])
    assert out["matched_samples"] == out["leukoplakia"] == 5
    assert out["missing_rna_assignment"] == 1
    assert out["rna_experiment_leukoplakia"] == 3
    assert out["known_progression"] == out["prior_oscc_unknown"] == 2
    assert out["progressed_to_oscc"] == out["no_progression"] == out["unknown_progression"] == 1
    assert out["moderate_oed"] == out["severe_oed"] == 1
    assert out["duration_agrees_with_last_followup"] == 2
    assert all(type(v) is int for v in out.values())


@pytest.mark.parametrize(
    "specimens, visits",
    [
        ([sample(1), sample(1)], [visit(1)]),
        ([sample(1)], [visit(1), visit(1)]),
        ([sample("1")], [visit(1)]),
        ([sample(1)], [visit(1), visit(2)]),
        ([sample(" ")], [visit(" ")]),
        ([sample(None)], [visit(None)]),
        ([sample(True)], [visit(1)]),
    ],
)
def test_reject_ambiguous_keys(specimens, visits):
    with pytest.raises(ValueError, match="specimen key"):
        _recount(specimens, visits)


@pytest.mark.parametrize(
    "field, bad",
    [
        ("History of OSCC", "maybe"),
        ("Progression status", "lost"),
        ("Progression status", "unknown"),
        ("Pathological evaluation", "Severe OED"),
        ("Duration (months)", None),
        ("Duration (months)", "4"),
        ("Last follow up date", 49999),
        ("Date of diagnosis", None),
    ],
)
def test_reject_conflicting_fields_and_avoid_exposing_keys(field, bad):
    person = "fictional"
    with pytest.raises(ValueError) as error:
        _recount([sample(person)], [visit(person) | {field: bad}])
    assert person not in str(error.value)


def test_last_contact_consistency_flag_preserves_published_duration():
    discrepant = visit(1, "Progressed to OSCC") | {"Duration (months)": 9}
    out = _recount([sample(1)], [discrepant])
    assert out["duration_agrees_with_last_followup"] == 0
    assert out["min_months"] == out["max_months"] == 9


def test_changed_supplement_fails_before_read(tmp_path):
    (tmp_path / "Table_1.xlsx").write_bytes(b"incorrect source")
    with pytest.raises(ValueError, match="Changed Gan supplement"):
        linkage(tmp_path)


def test_pinned_source_recount_when_present():
    data = Path(__file__).resolve().parents[1] / "data/step16"
    if not all((data / name).is_file() for name in ("Table_1.xlsx", "Table_3.xlsx")):
        pytest.skip("Optional published supplements absent")
    result = linkage(data)
    assert result["leukoplakia"] == 98
    assert result["missing_rna_assignment"] == result["moderate_oed"] == 4
    assert result["severe_oed"] == 8
    assert result["prior_oscc_yes"] + result["prior_oscc_unknown"] == 3
    assert result["progressed_to_oscc"] == 2
    assert result["known_progression"] + result["unknown_progression"] == 31


@pytest.mark.parametrize("field, bad", [("Sample type", None), ("RNA sequencing", 1)])
def test_reject_uninterpretable_specimens(field, bad):
    with pytest.raises(ValueError):
        _recount([sample(1) | {field: bad}], [visit(1)])
