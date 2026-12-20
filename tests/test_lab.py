"""The simulation explorer accepts only predeclared aggregate tables."""

from copy import deepcopy

import pytest

from oncopredict.lab import ALLOWED, IDENTIFIERS, keys, validate


def fake(table):
    numeric = {name: 0.55 for name in ALLOWED[table] - set(IDENTIFIERS[table])}
    if table == "contrasts":
        numeric["verdict"] = "unclear"
    return [dict(zip(IDENTIFIERS[table], row, strict=True)) | numeric for row in keys(table)]


@pytest.mark.parametrize(
    "table,n",
    [("curves", 247), ("paired", 390), ("groups", 133), ("contrasts", 9), ("changes", 39)],
)
def test_aggregate_only(table, n):
    rows = fake(table)
    assert len(rows) == n
    validate(table, rows)
    with pytest.raises(ValueError, match="Incomplete"):
        validate(table, rows[:-1])
    with pytest.raises(ValueError, match="duplicate"):
        validate(table, rows + rows[:1])
    with pytest.raises(ValueError, match="column"):
        validate(table, [dict(rows[0], participant_id="example"), *rows[1:]])


@pytest.mark.parametrize("value", ["sample-key", float("nan"), float("inf"), False, None])
def test_forbid_text_and_nonfinite_statistics(value):
    rows = deepcopy(fake("paired"))
    rows[0]["mean"] = value
    with pytest.raises(ValueError, match="number"):
        validate("paired", rows)


def test_block_unknown_conditions():
    rows = fake("paired")
    rows[-1]["condition"] = "extra"
    with pytest.raises(ValueError, match="Unknown"):
        validate("paired", rows)
