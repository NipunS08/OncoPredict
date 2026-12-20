"""Export the four paired Step 4 contrasts only after checking the local study inputs."""

import argparse
import json
from pathlib import Path

import numpy as np

from .budget import OUT, PLAN, POLICIES, REFS
from .budget_summary import assemble
from .cohort import ROOT, require
from .readiness import check
from .report import export, read
from .shared_genes import sha

WEB = ROOT / "web"
DEST = WEB / "review-data.js"


def release(study, original):
    """Closed schema. No free-form text, identifiers, scores or gene lists are copied."""
    require(
        study["supported"] == 1000 and original["n"] == 62 and original["events"] == 21,
        "Wrong study size",
    )
    require(original["budgets"] == [5, 10, 20, 40, 60, 80, 100], "Budget mismatch")
    expected = {"coverage": 1000, "random": 1000, "diversity": 1000, "order": 250}
    out = {"version": 1}
    for ref in REFS:
        estimates = study["results"][ref]
        require(not study["support"][ref]["feasibility_only"], "Insufficient study support")
        full = float(estimates["full"])
        require(0 <= full <= 1, "Invalid reference C")
        values = {}
        for p in POLICIES:
            result = estimates["policies"][p]
            c = float(result["c60"])
            lo, hi = map(float, result["intervals"]["vs_full"])
            require(0 <= c <= 1 and -1 <= lo <= hi <= 1, "Invalid endpoint")
            require(result["draws"] == expected[p], "Wrong resampling count")
            require(abs(c - full - result["estimates"]["vs_full"]) < 1e-12, "Invalid difference")
            curve = study["audit"]["curves"][ref][p]
            require(
                len(curve) == 7 and abs(curve[4] - c) < 1e-12 and abs(curve[6] - full) < 1e-12,
                "Recount disagrees",
            )
            if ref == "original" and p != "diversity":
                require(
                    np.allclose(curve, original["curves"][p], rtol=0, atol=1e-12),
                    "Inconsistent earlier result",
                )
            values[p] = {"c": c, "low": lo, "high": hi, "draws": expected[p]}
        out[ref] = {"full": full, "methods": values}
    # The display uses a fixed scale to keep the two gene lists comparable.
    require(
        all(
            -0.08 <= min(v["low"], v["c"] - out[ref]["full"])
            and max(v["high"], v["c"] - out[ref]["full"]) <= 0.06
            for ref in REFS
            for v in out[ref]["methods"].values()
        ),
        "Expand chart domain first",
    )
    return out


def build():
    status = check()
    require(
        status["external_groups"] == 13
        and status["eligible"] == 0
        and PLAN["external_scoring"] is False
        and PLAN["review_percent"] == 60
        and PLAN["reference_percent"] == 100
        and PLAN["tolerances"] == [0.01, 0.02, 0.03],
        "Review scope changed",
    )
    study, _, _ = assemble()
    study["report_code"] = sha(Path(__file__).with_name("budget_report.py").read_bytes())
    require(study == json.loads((OUT / "study.json").read_text()), "Verify the Step 4 report first")
    original = export(read("primary"), read("adaptive"), read("uncertainty"))
    require(
        (WEB / "results.js").read_text()
        == "window.ONCO_RESULTS = " + json.dumps(original, allow_nan=False, indent=2) + ";\n",
        "Refresh the original study export",
    )
    result = release(study, original)
    return "window.ONCO_REVIEW = " + json.dumps(result, indent=2, allow_nan=False) + ";\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    verify = parser.parse_args().verify
    content = build()
    if verify:
        require(DEST.read_text() == content, "Stale review export")
        print("Verified all eight comparisons against paired source replays.")
    else:
        DEST.write_text(content)
        print("Exported 8 source-study summaries. No patient records or external model scores.")
