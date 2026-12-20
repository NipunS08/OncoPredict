import csv
import io

import numpy as np
import pytest

from oncopredict import followup
from oncopredict.spatial_followup import RangeFile, aggregate


def test_tw_repeat_is_grouped_with_no_assumed_baseline_or_time():
    args = (["A", "B", "A"], ["Yes", "No", "Yes"], [3, 2, 1])
    rows = followup.group_libraries(*args)
    assert rows == followup.group_libraries(*[v[::-1] for v in args])
    assert len(rows) == 2
    assert all(not r["followup_years"] for r in rows)
    assert sum(r["observed_transformation"] for r in rows) == 1
    repeat = next(r for r in rows if r["index_review"] == "multiple")
    assert repeat["expression_positions_1based"] == "1|3"
    assert repeat["n_profiles"] == 2


@pytest.mark.parametrize(
    "labels,columns",
    [(["Yes", "No"], [1, 2]), (["No", "No"], [1, 1]), (["Unknown", "Unknown"], [1, 2])],
)
def test_inconsistent_or_ambiguous_status_stops(labels, columns):
    with pytest.raises(ValueError):
        followup.group_libraries(["A", "A"], labels, columns)


def test_spatial_collapse_excludes_tumours_and_missing_visits():
    rows, missing = aggregate(
        "test",
        np.array([2, 1, 1, 1, 3, 4]),
        np.array([4.0, 2.0, 2.0, 0.0, 3.0, 6.0]),
        np.array(["G", "H"]),
        np.array([0, 1, 1, 1, 0, 1]),
        np.array(["first_dys", "cancer", "last_dys"]),
        np.array([2, 0, 0, 1, -1, 0]),
    )
    assert missing == {"G": 2}
    assert len(rows) == 2
    assert all(not r["survival_eligible"] for r in rows)
    assert sorted(r["years_until_event_update"] for r in rows) == [2, 6]
    assert sum(r["first_dys_cells"] for r in rows) == 3


@pytest.mark.parametrize(
    "times,codes",
    [([1.0, 2.0], [0, 0]), ([1.0, 1.0], [0, 1]), ([1.0, np.nan], [0, 0]), ([0.0, 0.0], [1, 1])],
)
def test_conflicting_spatial_fields_stop(times, codes):
    with pytest.raises(ValueError):
        aggregate(
            "test",
            np.array([1, 1]),
            np.array(times),
            np.array(["A", "B"]),
            np.array(codes),
            np.array(["first_dys"]),
            np.array([0, 0]),
        )


def test_no_substitution_for_unfetched_metadata():
    s = RangeFile(8, {0: b"ab", 2: b"cd", 6: b"gh"})
    assert s.read(4) == b"abcd"
    with pytest.raises(ValueError, match="Unverified"):
        s.read(2)
    assert s.seek(-2, io.SEEK_END) == 6
    assert s.read(4) == b"gh"


def test_changed_sources_require_review(tmp_path):
    file = tmp_path / "snapshot.xml"
    file.write_bytes(b"edited")
    with pytest.raises(ValueError, match="Checksum"):
        followup.checked_file(file, "unknown", "https://example.org/", False)


def test_private_review_export(monkeypatch, tmp_path):
    monkeypatch.setattr(followup, "OUT", tmp_path)
    followup.private_table("sample.csv", [{"review_only": True}])
    path = tmp_path / "sample.csv"
    assert not path.stat().st_mode & 0o077
    with path.open() as f:
        assert list(csv.DictReader(f)) == [{"review_only": "True"}]
