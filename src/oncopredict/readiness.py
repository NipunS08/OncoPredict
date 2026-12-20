"""Check the current validation contract using only two public configuration files.

A successful check certifies the metadata restrictions. It never enables scoring.
"""

import csv
import json
from pathlib import Path

CONFIGS = Path(__file__).resolve().parents[2] / "configs"
SOURCE = "GSE26549_baseline"
LATE = "GSE26549_month_three"
COLUMNS = (
    "cohort",
    "unit",
    "n",
    "verified_individual_time_and_event",
    "role",
    "allow_training",
    "allow_external_survival",
    "required_before_expansion",
)
# A new release with better evidence needs a new assessment. It cannot change
# which rows are held out simply by editing a permission or relabelling a role.
ROLES = {
    SOURCE: "development_and_internal_benchmark",
    LATE: "excluded_from_baseline_design",
    "GSE305747": "held_out_candidate_status_only",
    "GSE156208": "secondary_status_candidate",
    "GSE302239": "clinical_key_missing",
    "GSE351967_discovery": "separate_spatial_methods_review",
    "GSE351967_validation": "separate_spatial_methods_review",
    "GSE347584": "descriptive_spatial_only",
    "Zenodo4643470": "provisional_figure_labels_only",
    "GSE227919": "incomplete_status_only",
    "GSE202048": "cross_sectional_only",
    "GSE184944": "panel_incompatible",
    "GSE324769": "panel_incompatible",
    "GSE62809": "different_assay",
    "GSE72627": "insufficient_outcomes",
}
LOCKED_FLAGS = {"external_outcomes_allowed", "external_predictions_allowed"}
ASSAY_FIELDS = {
    "version",
    "source",
    "source_baseline",
    "source_symbols",
    "reference_file",
    "reference_libraries",
    "reference_rows",
    "common_symbols",
    "common_members",
    "pathways",
    "min_members",
    "min_fraction",
    "extreme_flag",
    "bootstrap_draws",
}


def _unique_object(pairs):
    data = {}
    for key, value in pairs:
        if key in data:
            raise ValueError("Duplicate compatibility key")
        data[key] = value
    return data


def _read_roles(path):
    seen = set()
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t", strict=True)
        if tuple(reader.fieldnames or ()) != COLUMNS:
            raise ValueError("Unexpected cohort role columns")
        for row in reader:
            if None in row or any(not (v or "").strip() for v in row.values()):
                raise ValueError("Missing or extra cohort field")
            name = row["cohort"]
            if name in seen or ROLES.get(name) != row["role"]:
                raise ValueError("Duplicate, unknown or changed cohort role")
            seen.add(name)
            expected = "yes" if name == SOURCE else "no"
            if row["allow_training"] != expected or row["allow_external_survival"] != "no":
                raise ValueError("Unrecognized or unauthorized cohort permission")
            n = row["n"]
            verified = row["verified_individual_time_and_event"]
            if not n.isascii() or not n.isdecimal() or int(n) < 1:
                raise ValueError("Invalid cohort size")
            if name == SOURCE and (row["unit"] != "baseline_participant" or n != "62"):
                raise ValueError("Development cohort changed")
            if verified != (n if name == SOURCE else "0"):
                raise ValueError("Changed follow-up evidence needs reassessment")
    if seen != set(ROLES):
        raise ValueError("Missing cohort group")
    return len(seen - {SOURCE, LATE})


def check(config_dir=CONFIGS):
    """Return a JSON-safe blocked decision, or raise on an inconsistent contract."""
    directory = Path(config_dir)
    spec = json.loads(
        (directory / "compatibility.json").read_text(encoding="utf-8"),
        object_pairs_hook=_unique_object,
    )
    if not isinstance(spec, dict) or set(spec) != ASSAY_FIELDS | LOCKED_FLAGS:
        raise ValueError("Unknown or missing compatibility fields")
    if any(spec[key] is not False for key in LOCKED_FLAGS):
        raise ValueError("External outcomes and scoring must remain disabled")
    if spec["source"] != "GSE26549" or spec["source_baseline"] != 62:
        raise ValueError("Unexpected compatibility source")
    groups = _read_roles(directory / "cohort_roles.tsv")
    return {
        "external_groups": groups,
        "eligible": 0,
        "status": "blocked",
        "training_cohort": SOURCE,
        "verified_external_time_event_links": 0,
        "external_training_allowed": False,
        "external_survival_allowed": False,
        **{key: spec[key] for key in sorted(LOCKED_FLAGS)},
    }


if __name__ == "__main__":
    print(json.dumps(check(), sort_keys=True, indent=2, allow_nan=False))
