"""Audit blinded run ledgers, then write an aggregate report and static demo input."""

import hashlib
import json
from pathlib import Path

import numpy as np

from . import resampling
from .benchmark import AREA, BUDGET, SPEC, fingerprint, permutation, sizes, split_indices
from .cohort import ROOT, load, require
from .survival import concordance_counts, strict_pairs


def read(name):
    result = json.loads((ROOT / "runs" / f"{name}.json").read_text())
    require(result["hashes"] == fingerprint(), f"Stale {name}. Repeat the study.")
    if name == "uncertainty":
        key = hashlib.sha256(Path(resampling.__file__).read_bytes()).hexdigest()
        require(key == result["module_sha256"], "Rebuild uncertainty estimates")
    return result


def export(primary, adaptive, uncertainty):
    """Strict allowlist. No free-form text or participant fields."""
    names = ["random", "coverage", "order"]
    policies = adaptive["policies"]
    counts = np.array(primary["review_counts"])
    lo, hi = counts.min(axis=0), counts.max(axis=0)
    reviews = [str(a) if a == b else f"{a}–{b}" for a, b in zip(lo, hi)]
    result = {
        "budgets": BUDGET.tolist(),
        "reviews": reviews,
        "n": int(primary["audit"]["baseline"]),
        "events": int(primary["audit"]["baseline_events"]),
        "delta": float(uncertainty["estimate"]),
        "interval": list(map(float, uncertainty["interval"])),
        "bootstrapCount": int(uncertainty["bootstrap_valid"]),
    }
    for key, field in [
        ("curves", "curve"),
        ("eventsByPolicy", "events"),
        ("failuresByPolicy", "fit_failure_rate"),
    ]:
        values = {p: list(map(float, policies[p][field])) for p in names}
        for v in values.values():
            require(len(v) == len(BUDGET), "Budget mismatch in aggregate")
            limit = hi if key == "eventsByPolicy" else np.ones_like(hi)
            require(np.all((np.array(v) >= 0) & (np.array(v) <= limit)), "Out of range")
        result[key] = values
    return result


def ledger_audit(data, primary, adaptive):
    """Recount held-out pairs directly from saved predictions, independently of fit."""
    records = {}
    for name in ["primary", "adaptive"]:
        seen = set()
        with (ROOT / "runs" / f"{name}.jsonl").open() as f:
            for line in f:
                row = json.loads(line)
                key = tuple(row[k] for k in ("partition", "start", "fold", "policy"))
                require(key not in seen, "Duplicate trajectory")
                if key in records:
                    require(row == records[key], "Separate runs disagree")
                seen.add(key)
                records[key] = row
        summary = primary if name == "primary" else adaptive
        require(
            len(seen)
            == len(SPEC["partitions"])
            * len(SPEC["starts"])
            * SPEC["folds"]
            * len(summary["policies"]),
            "Missing trajectories",
        )
    policies = adaptive["policies"]
    curves = {k: [] for k in policies}
    valid_curves = []
    valid_n = np.zeros(len(BUDGET), int)
    changed, changed_set = [], []
    for seed in SPEC["partitions"]:
        folds = list(split_indices(data.event, seed))
        for start in SPEC["starts"]:
            counts = {k: np.zeros((len(BUDGET), 2)) for k in policies}
            valid = np.zeros((2, len(BUDGET), 2))
            for fold, (tr, te) in enumerate(folds):
                ns = sizes(len(tr))
                common = tr[permutation(len(tr), seed, start, fold)][: ns[2]]
                pairs = strict_pairs(data.time[te], data.event[te])
                rows = {p: records[seed, start, fold, p] for p in policies}
                for p, r in rows.items():
                    order = np.asarray(r["order"])
                    require(np.array_equal(te, r["test"]), "Holdout mismatch")
                    require(np.array_equal(tr, np.sort(order)), "Patient reuse or leakage")
                    require(np.array_equal(order[: ns[2]], common), "Different initial reviews")
                    require(len(r["scores"]) == len(r["ledger"]) == len(ns), "Missing budget")
                    for i, n in enumerate(ns):
                        log = r["ledger"][i]
                        require(log["budget"] == BUDGET[i] and n == log["paid"], "Cost mismatch")
                        require(data.event[order[:n]].sum() == log["events"], "Event mismatch")
                        y = np.asarray(r["scores"][i])
                        require(y.shape == te.shape and np.isfinite(y).all(), "Invalid prediction")
                        if log["fit_failure"]:
                            require(np.all(y == 0), "Failure not scored at constant risk")
                        c = concordance_counts(y, pairs)
                        counts[p][i] += c
                        if p in ("random", "coverage"):
                            ok = all(
                                not rows[k]["ledger"][i]["fit_failure"]
                                for k in ("random", "coverage")
                            )
                            if ok and c[1]:
                                valid[int(p == "coverage"), i] += c
                                valid_n[i] += int(p == "random")
                order = rows["order"]["order"]
                cov = rows["coverage"]["order"]
                changed.append([order[:n] != cov[:n] for n in ns])
                changed_set.append([set(order[:n]) != set(cov[:n]) for n in ns])
            for p, a in counts.items():
                curves[p].append(a[:, 0] / a[:, 1])
            idx = AREA > 0
            if np.all(valid[:, idx, 1] > 0):
                valid_curves.append(
                    float(AREA[idx] @ np.diff(valid[:, idx, 0] / valid[:, idx, 1], axis=0)[0])
                )
    for p, series in curves.items():
        require(
            np.allclose(np.mean(series, axis=0), policies[p]["curve"], rtol=0, atol=1e-12),
            f"Inconsistent scores for {p}",
        )
    require(len(valid_curves) > 0, "No paired valid-fit datasets")
    paired_effects = (np.array(curves["coverage"]) - np.array(curves["random"])) @ AREA
    return {
        "changed": np.sum(changed, axis=0),
        "changed_set": np.sum(changed_set, axis=0),
        "n": len(changed),
        "valid_n": valid_n,
        "valid_repeats": len(valid_curves),
        "valid_gain": np.mean(valid_curves),
        "gains": paired_effects,
    }


def bounds(a):
    return f"[{a[0]:+.4f}, {a[1]:+.4f}]"


def report(primary, adaptive, sensitivity, u, info, public):
    # Narrative below belongs to the locked study. Fail closed on smoke-test outputs.
    require(u["bootstrap_valid"] == 1000 and u["permutations"] == 999, "Full resampling required")
    require(info["n"] == 150, "Incomplete study")
    max_failure = max(max(p["fit_failure_rate"][3:6]) for p in primary["policies"].values())
    ok = primary["unsupported_folds"] / (primary["partitions"] * SPEC["folds"]) <= 0.1
    support = (
        "The failure and missing-pair limits in Section 8.2 were satisfied for the primary budgets."
        if ok and max_failure <= 0.25
        else "A support threshold failed. Treat this study as feasibility only."
    )
    lower, upper = u["interval"]
    if lower <= 0 <= upper:
        interpretation = (
            "The interval includes zero. Both a disadvantage and a benefit remain plausible."
        )
    elif upper < 0:
        interpretation = "The exploratory interval favours random review in this cohort."
    else:
        interpretation = "The exploratory interval favours coverage in this cohort."
    target = "reached" if u["estimate"] >= 0.02 else "fell short of"
    order_result = (
        "The added complexity showed no clear advantage."
        if adaptive["policies"]["order"]["area"] <= primary["policies"]["coverage"]["area"]
        else "The exploratory improvement requires independent testing."
    )
    random, cov = [primary["policies"][name] for name in ("random", "coverage")]
    delta = u["estimate"]
    pairs = primary["comparable_pairs"]
    repeats = np.array(primary["partition_effects"])
    rows = []
    for i, b in enumerate(BUDGET):
        r, c = random["curve"][i], cov["curve"][i]
        rows.append(
            f"| {b}% | {public['reviews'][i]} | {r:.4f} | {c:.4f} | {c - r:+.4f} | "
            f"{random['events'][i]:.2f} / {cov['events'][i]:.2f} | "
            f"{random['fit_failure_rate'][i]:.1%} / {cov['fit_failure_rate'][i]:.1%} | "
            f"{info['valid_n'][i]} |"
        )
    names = {
        "random": "Random",
        "coverage": "Coverage",
        "diversity": "Farthest first",
        "grade_coverage": "Grade-weighted coverage",
        "order": "Order disagreement + coverage",
        "filter": "Entropy filter + coverage",
        "entropy": "Three-year entropy",
        "yield": "Comparable yield + coverage",
        "undiscounted": "Undiscounted disagreement + coverage",
        "utility": "Order disagreement alone",
    }
    policies = adaptive["policies"]
    extra = []
    for p, desc in names.items():
        a = policies[p]
        extra.append(
            f"| {desc} | {a['area']:.4f} | {a['gain']:+.4f} | "
            f"{a['area'] - cov['area']:+.4f} | {a['policy_fallback_reviews']:.2f} |"
        )
    variants = []
    for p, label in [
        ("lower_penalty", "Ridge 0.1"),
        ("higher_penalty", "Ridge 10"),
        ("unstratified", "No event stratification"),
        ("landmark", f"Six-month landmark, n = {sensitivity['landmark_n']}"),
    ]:
        rule = sensitivity[p]["policies"]
        variants.append(
            f"| {label} | {rule['random']['area']:.4f} | "
            f"{rule['coverage']['area']:.4f} | {rule['coverage']['gain']:+.4f} |"
        )
    stability = " · ".join(f"{n} draws {bounds(ci)}" for n, ci in u["stability"].items())
    return f"""# Does choosing whose follow-up to review improve prediction?

**Local study · {SPEC["study_date"]} · [Protocol](../docs/protocol.md) · [Data audit](reproduction.md) · [Model comparisons](comparators.md) · [Simulations](simulation.md)**

## Finding

Coverage reached **{cov["area"]:.4f}** versus **{random["area"]:.4f}** for random review on the prespecified 40–80% learning-curve measure. The paired difference was **{delta:+.4f}** with an exploratory 95% bootstrap interval of **{bounds(u["interval"])}**. {interpretation} The point estimate {target} the proposed +0.020 target. An equal-cost gain in ranking alone cannot establish a specific number of labels saved.

The experiment used existing gene expression from 62 baseline biopsies with 21 recorded oral cancers and 41 censored follow-ups in [GSE26549](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26549). We simulated paying for a follow-up record, including when it was censored. Every baseline expression profile was already available in its training pool. These results cannot quantify savings on assays or prospective follow-up.

## What the numbers mean

With only two molecular inputs, the ridge Cox model gives each held-out person a ranking score. For every comparable pair in the same test fold, the earlier observed cancer should have the larger score. A score tie earns half credit. We exclude ties in time. A concordance of 0.70 means correct ordering of roughly seven in ten comparable pairs. It gives no individual probability of developing cancer.

Random review follows a shuffled list. Coverage starts with that same list through 20%, then chooses profiles that most improve representation of the training pool, measured by proximity to the nearest reviewed profile. Both refit the same model. At each checkpoint we divide the sum of correctly ordered pairs by the sum of comparable pairs across the three held-out folds. We then average across 10 partitions and five initial lists. The primary measure is ¼ C₄₀ + ½ C₆₀ + ¼ C₈₀. The unit is a person, even though each person participates repeatedly.

| Budget | Reviews | Random C | Coverage C | Gain | Reviewed events R / C | Failed fits R / C | Both usable / {info["n"]} |
|---|---:|---:|---:|---:|---:|---:|---:|
{chr(10).join(rows)}

R and C denote random and coverage. Reviewed event counts are means. A failed fit receives a constant score and remains in the primary curve. The 5%, 10% and 20% rows are feasibility diagnostics only. Three or five reviews rarely produced a usable fit. All orders converge at full review. There were {min(pairs)}–{max(pairs)} comparable held-out pairs per partition and {primary["unsupported_folds"]} folds without pairs. {support}

Recounting from the private ledgers reproduced all ten policy curves and confirmed that each of random and coverage reproduced its own orders and scores in a separate run. Restricting comparisons to folds with two usable fits gave {info["valid_gain"]:+.4f} ({info["valid_repeats"]}/50 complete partition–start combinations). That restriction selects on training outcomes, so the primary analysis keeps failures.

## How stable is the difference?

- Averaging the five starts within each partition gave {int((repeats > 0).sum())}/{len(repeats)} positive effects and a range of {bounds([repeats.min(), repeats.max()])}. Across all 50 partition–start combinations the SD was {info["gains"].std():.4f}. These quantities describe algorithm variability. Split repetitions share patients.
- Each paired bootstrap draw resampled 62 people, grouped duplicate copies, repartitioned, scaled the features, selected records and refitted at all three primary budgets. Multiplicities weight the pool coverage, scaling, model and test pairs. Each distinct individual costs one review. The kernel uses distances between distinct profiles. **{u["bootstrap_valid"]} of {u["attempts"]}** draws were scorable. They averaged {u["distinct_n"]:.1f} distinct people (range {u["range_n"][0]}–{u["range_n"][1]}) and {u["distinct_events"]:.1f} distinct events. Smaller pools change the selection problem. Percentile intervals may have poor coverage.
- Interval stability by prefix of the same draws was {stability}. The resampled mean difference was {u["bootstrap_mean"]:+.4f}. See the separate [null simulation](interval_check.md) for a limited coverage check.
- Deleting one person and rebuilding the entire primary contrast yielded {u["positive_deletions"]}/{u["deletions"]} positive estimates, range {bounds(u["deletion_range"])}. Deletion also changes partitions and review orders. It cannot isolate causal influence.
- In a **separate signal check** the full-budget C was {u["full_signal"]:.4f}. Of {u["permutations"]} random reassignments of paired times and event indicators, {u["null_ge"]} met or exceeded that score (null mean {u["null_mean"]:.4f}). Each reassignment rebuilt the event-balanced splits. This diagnostic assumes exchangeability across the selected sample, which clinical and processing strata may violate. It does not test whether a selection policy helps. A [second check](strata.md) restricts reassignment to people with the same baseline grade and treatment arm.

## Exploratory selection methods

| Selection rule | Mean area | Δ vs random | Δ vs coverage | Mean reviews reverting to coverage |
|---|---:|---:|---:|---:|
{chr(10).join(extra)}

For the proposed method, each two-person batch uses a bootstrap committee on already reviewed records. It asks whether fitted models disagree about ordering each candidate against observed event times, discounted by estimated probability that the order will be observable. It adds that utility to coverage at a fixed 25% weight. A final single-person batch is allowed. When event support or committee convergence is insufficient, it reverts to coverage. The fallback column counts these substitutions after the initial nine reviews, through full review. This is distinct from a failed risk fit.

At 40%, 60% and 80% respectively, the proposed method changed the set of reviewed patients relative to coverage in **{" / ".join(str(v) for v in info["changed_set"][3:6])}** of {info["n"]} trajectories. The order method's difference from plain coverage was **{policies["order"]["area"] - cov["area"]:+.4f}**. {order_result} The real-data comparison ran before the simulation study finished. Treat this as exploratory. Committee members count event rows with replacement in the three-event fit check. The outer gate requires six distinct reviewed event patients. Every primary fit uses the distinct-person rule. The other comparisons are descriptive. Picking the largest row on these same patients would bias the performance estimate.

The [review-cost analysis](costs.md) compares selected grades, censoring, training-pair yield, overlap and illustrative unequal review costs. The [simulation study](simulation.md) tests the policies under controlled distributions.

## Sensitivity analyses

| Variation | Random area | Coverage area | Gain |
|---|---:|---:|---:|
{chr(10).join(variants)}

The landmark requires observation beyond six months without an earlier recorded event, then subtracts six months from follow-up. It changes the population. The penalty and split variants were analysed separately. No variant replaces the original estimate.

## Interpretation and next decision

The leading limitation is the selected, outcome-enriched cohort. Joint preprocessing of the source arrays may carry information across splits. The public study supports one specimen per participant, though we lack a separate patient crosswalk. Censoring and clinical follow-up can affect which pairs are comparable. No independently validated absolute risks, treatment recommendations or single-cell predictions follow from this study.

Retain random review as the default comparison. Before testing a stronger claim, seek a separate cohort with compatible baseline assays and dated cancer outcomes. Compare simple geometry against the proposed method there without retuning on validation data. The [reproduction and transport audit](reproduction.md) records why the candidate spatial panel was insufficient. See the [model card](../docs/model_card.md) for use limits.

Rebuild with `make report` after the study runs. The local [analysis specification](../docs/protocol.md) and [configuration](../configs/protocol.json) define the computation. Hashes and timing are in `runs/` alongside private fold records. Only the aggregate fields required for the demo enter `web/results.js`.
"""


def main():
    primary, adaptive, sensitivity, uncertainty = [
        read(n) for n in ["primary", "adaptive", "sensitivity", "uncertainty"]
    ]
    data = load()
    require(
        data.audit == primary["audit"] == adaptive["audit"] == sensitivity["audit"],
        "Audit mismatch",
    )
    require(
        all(adaptive["policies"][p] == v for p, v in primary["policies"].items()),
        "Paired run disagreement",
    )
    require(
        abs(uncertainty["estimate"] - primary["policies"]["coverage"]["gain"]) < 1e-10,
        "Incorrect contrast",
    )
    info = ledger_audit(data, primary, adaptive)
    public = export(primary, adaptive, uncertainty)
    page = report(primary, adaptive, sensitivity, uncertainty, info, public)
    (ROOT / "reports").mkdir(exist_ok=True)
    (ROOT / "reports/RESULTS.md").write_text(page)
    (ROOT / "web/results.js").write_text(
        "window.ONCO_RESULTS = " + json.dumps(public, allow_nan=False, indent=2) + ";\n"
    )
    print("Verified paired ledgers. Wrote reports/RESULTS.md and web/results.js.")


if __name__ == "__main__":
    main()
