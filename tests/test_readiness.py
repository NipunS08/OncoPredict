"""Exercise the metadata contract without study files or outcome ledgers."""

import json

import pytest

from oncopredict.readiness import CONFIGS, check


@pytest.fixture
def configs(tmp_path):
    for name in ["cohort_roles.tsv", "compatibility.json"]:
        (tmp_path / name).write_bytes((CONFIGS / name).read_bytes())
    return tmp_path


def test_current_assignments_need_only_configs(configs):
    result = check(configs)
    assert result == check() == json.loads(json.dumps(result, allow_nan=False))
    assert result["external_groups"] == 13
    assert result["eligible"] == result["verified_external_time_event_links"] == 0
    assert result["status"] == "blocked"
    assert result["training_cohort"] == "GSE26549_baseline"
    assert result["external_training_allowed"] is result["external_survival_allowed"] is False
    assert result["external_outcomes_allowed"] is result["external_predictions_allowed"] is False


@pytest.mark.parametrize(
    "column,value",
    [
        ("allow_external_survival", "yes"),
        ("allow_training", "yes"),
        ("allow_external_survival", "pending"),
        ("allow_training", "No"),
        ("allow_training", ""),
        ("role", "development_and_internal_benchmark"),
        ("verified_individual_time_and_event", "1"),
        ("n", "-1"),
    ],
)
def test_external_row_cannot_grant_permission(configs, column, value):
    path = configs / "cohort_roles.tsv"
    rows = [r.split("\t") for r in path.read_text().splitlines()]
    row = next(r for r in rows if r[0] == "GSE305747")
    row[rows[0].index(column)] = value
    path.write_text("".join("\t".join(r) + "\n" for r in rows))
    with pytest.raises(ValueError):
        check(configs)


@pytest.mark.parametrize("mutation", ["duplicate", "missing", "extra_column"])
def test_incomplete_or_ambiguous_assignments(configs, mutation):
    path = configs / "cohort_roles.tsv"
    lines = path.read_text().splitlines()
    if mutation == "duplicate":
        lines.append(lines[-1])
    elif mutation == "missing":
        lines.pop()
    else:
        lines[0] += "\tallow_transfer"
    path.write_text("\n".join(lines))
    with pytest.raises(ValueError):
        check(configs)


@pytest.mark.parametrize(
    "key,bad",
    [
        ("external_outcomes_allowed", True),
        ("external_predictions_allowed", True),
        ("external_predictions_allowed", 0),
        ("external_outcomes_allowed", "false"),
        ("external_outcomes_allowed", None),
        ("external_training_allowed", True),
        ("source", "GSE305747"),
        ("source_baseline", 39),
    ],
)
def test_compatibility_rejects_changed_flags(configs, key, bad):
    path = configs / "compatibility.json"
    obj = json.loads(path.read_text())
    obj[key] = bad
    path.write_text(json.dumps(obj))
    with pytest.raises(ValueError):
        check(configs)


def test_missing_or_duplicate_json_flags(configs):
    path = configs / "compatibility.json"
    original = path.read_text()
    obj = json.loads(original)
    del obj["external_predictions_allowed"]
    path.write_text(json.dumps(obj))
    with pytest.raises(ValueError):
        check(configs)
    path.write_text('{"external_outcomes_allowed": true,' + original.split("{", 1)[1])
    with pytest.raises(ValueError):
        check(configs)
