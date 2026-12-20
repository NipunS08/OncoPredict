"""Paired Step 4 summaries, ledger checks and held-out uncertainty estimates."""

import json
from collections import Counter

import numpy as np

from . import budget_committee, budget_simulation
from .benchmark import AREA, SPEC, fingerprint
from .budget import OUT, PLAN, POLICIES, REFS, hashes, inputs
from .budget_audit import audit
from .budget_resampling import draw, sample_ids
from .cohort import ROOT, require
from .shared_genes import sha


def crossing(mid, full, margin=PLAN["provisional_tolerance"], guard=PLAN["full_guard"]):
    """Earliest main checkpoint *and all later ones* within absolute tolerance."""
    require(len(mid) == 3 and np.isfinite([*mid, full]).all(), "Incomplete crossing curve")
    if full <= guard:
        return "weak"
    for j, budget in enumerate(("40", "60", "80")):
        if max(abs(x - full) for x in mid[j:]) <= margin + 1e-12:
            return budget
    return "100"


def bounds(values):
    require(len(values) and np.isfinite(values).all(), "No supported interval")
    return np.percentile(values, [2.5, 97.5]).tolist()


def loss_checks(values):
    lo = bounds(values)[0]
    return {f"{m:.3f}": bool(lo > -m) for m in PLAN["tolerances"]}


def within_draw(scores, policy):
    partial = scores["order"] if policy == "order" else scores[policy][1]
    return {
        "vs_full": partial - scores["full"],
        "vs_random": partial - scores["random"][1],
        "vs_coverage": partial - scores["coverage"][1],
    }


def validate_rows(rows, d, prior=None):
    n = PLAN["bootstraps"]
    require(len(rows) == n, "Incomplete bootstrap")
    if prior is not None:
        require(len(prior) == n, "Prior draw count mismatch")
    good = []
    trajectories = len(SPEC["partitions"]) * len(SPEC["starts"]) * SPEC["folds"]
    for i, row in enumerate(rows):
        ids, _ = sample_ids(len(d), i)
        require(
            (row["draw"], row["distinct"], row["events"]) == (i, len(ids), int(d[ids].sum())),
            "Unpaired draw identities",
        )
        if row.get("unsupported"):
            require(all(name not in row for name in REFS), "Partial matched draw")
            continue
        with_order = i < PLAN["adaptive_bootstraps"]
        for ref in REFS:
            r = row[ref]
            require(("order" in r) == with_order, "Adaptive run mismatch")
            require(0 <= r["full"] <= 1, "Full score outside bounds")
            for p in POLICIES[:3]:
                require(len(r[p]) == 3 and all(0 <= v <= 1 for v in r[p]), "Invalid learning curve")
            require(
                len(r["fit_fallbacks"]) == 10 + int(with_order)
                and all(0 <= v <= trajectories for v in r["fit_fallbacks"]),
                "Invalid fit count",
            )
            if with_order:
                require(
                    0 <= r["order"] <= 1 and 0 <= r["order_reverted"] <= r["order_eligible"],
                    "Invalid adaptive result",
                )
            if prior is not None and prior[i] is not None:
                delta = AREA[3:6] @ (np.asarray(r["coverage"]) - r["random"])
                require(
                    abs(prior[i][ref + "_full"] - r["full"]) < 1e-12
                    and abs(prior[i][ref + "_gain"] - delta) < 1e-12,
                    "Step 3 draw mismatch",
                )
        good.append(row)
    require(len(good) > 0, "All draws missing")
    return good


def study_effects(info, good):
    results = {}
    for ref in REFS:
        curves = info["curves"][ref]
        full = curves["coverage"][-1]
        estimates = {p: curves[p][3:6] for p in POLICIES[:3]}
        estimates.update(full=full, order=curves["order"][4])
        samples = [r[ref] for r in good]
        base = np.array([r["full"] for r in samples])
        results[ref] = {
            "full": full,
            "interval": bounds(base),
            "weak": int(np.sum(base <= PLAN["full_guard"])),
            "policies": {},
        }
        for j, p in enumerate(POLICIES):
            data = [s for s in samples if p in s]
            differences = [within_draw(s, p) for s in data]
            current = within_draw(estimates, p)
            loss = np.array([d["vs_full"] for d in differences])
            effect = {
                "c60": curves[p][4],
                "estimates": current,
                "draws": len(data),
                "intervals": {k: bounds([d[k] for d in differences]) for k in current},
                "stability": {
                    str(n): bounds(loss[:n]) for n in (100, 500, len(data)) if n <= len(data)
                },
                "loss_checks": loss_checks(loss),
                "point_crossing": crossing(curves[p][3:6], full),
                "bootstrap_fit_failure_rate": float(
                    np.mean([s["fit_fallbacks"][2 + 3 * j if j < 3 else 10] for s in data])
                    / info["trajectories"]
                ),
            }
            if p != "order":
                effect["crossing_counts"] = dict(Counter(crossing(s[p], s["full"]) for s in data))
            else:
                effect["reverted_rate"] = sum(s["order_reverted"] for s in data) / sum(
                    s["order_eligible"] for s in data
                )
            results[ref]["policies"][p] = effect
    shifts = {}
    for p in POLICIES:
        paired = [
            within_draw(r["common"], p)["vs_full"] - within_draw(r["original"], p)["vs_full"]
            for r in good
            if p in r["common"]
        ]
        a, b = (results[ref]["policies"][p]["estimates"]["vs_full"] for ref in REFS)
        shifts[p] = {"change": b - a, "interval": bounds(paired)}
    return results, shifts


def check_points(points, info):
    require(
        points["hashes"] == hashes()
        and points["source_n"] == 62
        and points["source_events"] == 21
        and points["external_scores"] == 0,
        "Invalid study provenance",
    )
    for ref in REFS:
        require(
            points["ledgers"][ref] == sha((OUT / f"{ref}.jsonl").read_bytes()), "Ledger changed"
        )
        for p in POLICIES:
            expected = points["results"][ref]["policies"][p]
            for key, field in (
                ("curves", "curve"),
                ("failed", "fit_failure_rate"),
                ("events", "events"),
            ):
                values = np.array(info[key][ref][p]) / (
                    1 if key == "curves" else info["trajectories"]
                )
                require(
                    np.allclose(values, expected[field], atol=1e-12, rtol=0), "Checkpoint mismatch"
                )


def read_committee(info):
    study = json.loads((OUT / "committee.json").read_text())
    digests = fingerprint()
    for path in (
        ROOT / "docs/budget_protocol.md",
        ROOT / "src/oncopredict/budget_committee.py",
        OUT / "original.jsonl",
    ):
        digests[str(path.relative_to(ROOT))] = sha(path.read_bytes())
    require(
        study["hashes"] == digests
        and study["trajectories"] == info["trajectories"]
        and abs(info["curves"]["original"]["order"][4] - study["original"]["c60"]) < 1e-12
        and info["fallback60"]["original"] == study["original"]["fallback_reviews"]
        and abs(study["strict"]["c60"] - study["original"]["c60"] - study["strict_minus_original"])
        < 1e-12,
        "Committee drift",
    )
    require(
        budget_committee.summary(study) == (ROOT / "reports/BUDGET_COMMITTEE.md").read_text(),
        "Committee report drift",
    )
    return study


def assemble(verify=False):
    data, features = inputs()
    points = json.loads((OUT / "points.json").read_text())
    info = audit(OUT, data)
    check_points(points, info)
    bootstrap = json.loads((OUT / "bootstrap.json").read_text())
    require(bootstrap["hashes"] == hashes("budget_resampling"), "Stale bootstrap")
    prior = ROOT / "runs/compatibility/bootstrap.json"
    good = validate_rows(
        bootstrap["rows"], data.event, json.loads(prior.read_text()) if prior.is_file() else None
    )
    if verify:
        for i in (0, PLAN["adaptive_bootstraps"] - 1, PLAN["bootstraps"] - 1):
            require(
                draw((i, features, data.time, data.event)) == bootstrap["rows"][i],
                f"Bootstrap refit {i} mismatch",
            )
        budget_simulation.verify()
    effects, shifts = study_effects(info, good)
    committee = read_committee(info)
    _, simulation = budget_simulation.summary_from_csv(OUT / "simulation.csv")
    require(simulation == json.loads((OUT / "simulation.json").read_text()), "Simulation drift")
    descriptive = {}
    for ref in REFS:
        base = points["results"][ref]
        failures = max(max(info["failed"][ref][p][3:6]) for p in POLICIES)
        missing = base["unsupported_folds"]
        descriptive[ref] = {
            "max_failures": failures,
            "missing": missing,
            "feasibility_only": failures / info["trajectories"] > PLAN["max_fit_failure"]
            or missing / (base["partitions"] * SPEC["folds"]) > PLAN["max_unscorable"],
        }
    checks = {
        f: sha((OUT / f).read_bytes())
        for f in (
            "points.json",
            "bootstrap.json",
            "simulation.json",
            "committee.json",
            "precision.json",
        )
    }
    return (
        {
            "version": PLAN["version"],
            "hashes": hashes("budget_resampling", "budget_audit", "budget_summary"),
            "artifacts": checks,
            "supported": len(good),
            "distinct_mean": float(np.mean([r["distinct"] for r in good])),
            "events_mean": float(np.mean([r["events"] for r in good])),
            "audit": info,
            "results": effects,
            "changes": shifts,
            "support": descriptive,
        },
        committee,
        simulation,
    )
