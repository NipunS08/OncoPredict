"""Controlled section 8.4 survival study. No real specimens or outcomes are loaded."""

import argparse
import csv
import math
from dataclasses import dataclass
from itertools import groupby

import numpy as np
from threadpoolctl import threadpool_limits

from .acquisition import Vault, kernel
from .benchmark import AREA, BUDGET, SPEC, replay, sizes
from .cohort import ROOT, require
from .survival import concordance, standardize

SEED = SPEC["simulation_seed"]
ACTIVE = AREA > 0
TARGET_SE = 0.005
TEST_SIZE = 2000
REPS = 150
ORDER_REPS = 100


@dataclass(frozen=True)
class Scenario:
    name: str
    censor: float = 0.5
    strength: float = 1.0


SCENARIOS = (
    Scenario("null", strength=0),
    Scenario("linear"),
    Scenario("strong", strength=2),
    Scenario("interaction"),
    Scenario("selective"),
    Scenario("enrichment", 0.70),
    Scenario("light", 0.20),
    Scenario("heavy", 0.70),
    Scenario("rare"),
    Scenario("crossing"),
)


def clocks(rng, n, scenario):
    """Return baseline features, event time and a unit-rate censoring clock."""
    a, b = rng.standard_normal((2, n))
    x = np.column_stack((a, 0.7 * a + np.sqrt(0.51) * b))
    censor = rng.exponential(size=n)
    risk = scenario.strength * (0.9 * a - 0.4 * x[:, 1])
    if scenario.name == "rare":
        group = rng.random(n) < 0.05
        x[group, 1] += 3
        risk[group] += 2
    if scenario.name == "interaction":
        risk = a * x[:, 1] - 0.7
    if scenario.name == "selective":
        latent = rng.standard_normal(n)
        risk += 0.6 * latent
        censor *= np.exp(-0.6 * latent - 0.8 * a)
    hazard = np.exp(risk)
    u = rng.exponential(size=n)
    time = u / hazard
    if scenario.name == "crossing":
        late = time > 0.5
        time[late] = 0.5 + (u[late] - 0.5 * hazard[late]) * hazard[late]
    return x, time, censor


def calibrate(scenario):
    """Estimate one fixed censoring rate on a separate synthetic calibration draw."""
    rng = np.random.default_rng([SEED, 0, SCENARIOS.index(scenario)])
    _, t, c = clocks(rng, 100_000, scenario)
    return float(np.quantile(c / t, scenario.censor))


def sample(rng, n, scenario, rate, enriched=False):
    """Draw until n eligible rows, retaining all events and 51/106 of censors in expectation."""
    chunks = []
    need = n
    while need:
        m = 2 * need if enriched else need
        x, t, c = clocks(rng, m, scenario)
        c /= rate
        d = t <= c
        keep = np.flatnonzero(d | (rng.random(m) < 51 / 106))[:need] if enriched else slice(None)
        chunks.append((x[keep], np.minimum(t, c)[keep], d[keep]))
        need -= len(d[keep])
    return tuple(np.concatenate(parts) for parts in zip(*chunks))


def strict_c(t, d, scores):
    """Exact C for many continuous risk scores without forming all test pairs.

    After sorting by time, each later patient gets credit for earlier events
    with strictly higher risk. Count across blocks by prefix sums over rank,
    and within each block by direct comparison. Fall back on the benchmark's
    strict pair evaluator for tied times or tied nonconstant scores.
    """
    idx = np.argsort(t)
    d = d[idx]
    scores = scores[:, idx]
    n = len(t)
    total = d @ np.arange(n - 1, -1, -1)
    if np.any(np.diff(t[idx]) == 0) or not total:
        return np.array([concordance(t[idx], d, s) for s in scores])
    c = np.full(len(scores), 0.5)
    order = np.argsort(-scores, axis=1)
    tied = np.any(np.diff(np.take_along_axis(scores, order, axis=1), axis=1) == 0, axis=1)
    for j in np.flatnonzero(tied & (np.ptp(scores, axis=1) > 0)):
        c[j] = concordance(t[idx], d, scores[j])
    if tied.all():
        return c
    ranks = np.argsort(order[~tied], axis=1)
    width = 64
    blocks = np.arange(n) // width
    m = blocks[-1] + 1
    rows = np.arange(len(ranks))[:, None]
    prefix = np.zeros((len(rows), m + 1, n + 1), dtype=np.int32)
    prefix[rows, blocks + 1, ranks + 1] = d
    for axis in (1, 2):
        np.cumsum(prefix, axis=axis, dtype=np.int32, out=prefix)
    cross = prefix[rows, blocks, ranks].sum(axis=1)
    i, j = np.triu_indices(width, k=1)
    offsets = np.arange(m)[:, None] * width
    i, j = i + offsets, j + offsets
    mask = (j < n) & d[np.minimum(i, n - 1)]
    within = (ranks[:, i[mask]] < ranks[:, j[mask]]).sum(axis=1)
    c[~tied] = (cross + within) / total
    return c


def trial(scenario, rate, n, rep, test_size=TEST_SIZE, order=False):
    """Generate one independent dataset, pairing policy arms on every input."""

    def rng(stream):
        return np.random.default_rng([SEED, 1, SCENARIOS.index(scenario), n, rep, stream])

    populations = ("source", "selected") if scenario.name == "enrichment" else ("source",)
    tests = [
        sample(rng(10 + j), test_size, scenario, rate, j == 1) for j in range(len(populations))
    ]
    test_x = np.vstack([x for x, _, _ in tests])
    perm = rng(2).permutation(n)
    policies = ["random", "coverage"] + (["order"] if order else [])
    for h, training in enumerate(populations):
        x, t, d = sample(rng(20 + h), n, scenario, rate, h == 1)
        x, xt = standardize(x, test_x)
        k = kernel(x)
        info = {
            "scenario": scenario.name,
            "n": n,
            "rep": rep,
            "train": training,
            "rate": rate,
            "train_censor": 1 - d.mean(),
        }
        all_scores = []
        paid = {}
        for policy in policies:
            scores, ledger, ids = replay(
                policy, x, xt, k, None, Vault(t, d), perm, rng(3), SPEC["ridge"]
            )
            require(sorted(ids) == list(range(n)), "Non-unique review IDs")
            require(np.array_equal(ids[: sizes(n)[2]], perm[: sizes(n)[2]]), "Different prefix")
            paid[policy] = ids
            info[f"{policy}_fit_failures"] = sum(
                bool(item["fit_failure"]) for item, use in zip(ledger, ACTIVE) if use
            )
            if policy == "order":
                info["fallback_reviews"] = sum(
                    item["policy_fallback"] for item in ledger if 20 < item["budget"] <= 80
                )
                info["different_reviews"] = len(
                    set(ids[: sizes(n)[4]]) - set(paid["coverage"][: sizes(n)[4]])
                )
            all_scores.append(scores)
        pred = np.array(all_scores)
        require(
            np.allclose(pred[:, ~ACTIVE], pred[:1, ~ACTIVE], atol=1e-12, rtol=0),
            "Shared budget mismatch",
        )
        for j, (_, ty, dy) in enumerate(tests):
            test_scores = pred[:, ACTIVE, j * test_size : (j + 1) * test_size].reshape(
                -1, test_size
            )
            curve = strict_c(ty, dy, test_scores).reshape(len(policies), -1)
            require(np.isfinite(curve).all(), "Unscorable test cohort")
            areas = curve @ AREA[ACTIVE]
            result = dict(info, test=populations[j], test_censor=1 - dy.mean())
            for i, policy in enumerate(policies):
                result[policy] = areas[i]
                for level, value in zip(BUDGET[ACTIVE], curve[i]):
                    result[f"{policy}_{level}"] = value
            result["difference"] = areas[1] - areas[0]
            if order:
                result["order_increment"] = areas[2] - areas[1]
            yield result


def summaries(rows):
    def key(r):
        return r["scenario"], r["n"], r["train"], r["test"]

    for group, entries in groupby(sorted(rows, key=key), key=key):
        items = list(entries)
        values = np.array([i["difference"] for i in items])
        se = values.std(ddof=1) / np.sqrt(len(items))
        yield group, items, values.mean(), se


def run(reps=REPS, order_reps=ORDER_REPS, test_size=TEST_SIZE):
    require(0 <= order_reps <= reps and order_reps != 1 and reps >= 2, "Invalid replicate count")
    rows = []
    with threadpool_limits(limits=1):
        for scenario in SCENARIOS:
            rate = calibrate(scenario)
            for n in (60, 200):
                for i in range(reps):
                    rows.extend(trial(scenario, rate, n, i, test_size, n == 60 and i < order_reps))
                print(f"{scenario.name} n={n} completed {reps}", flush=True)
    return rows


def save(rows, out):
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as f:
        columns = list(dict.fromkeys(k for row in rows for k in row))
        writer = csv.DictWriter(f, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


def _mean(rows, field):
    return np.mean([r[field] for r in rows])


def _paired(values):
    return f"{np.mean(values):+.4f} ± {np.std(values, ddof=1) / math.sqrt(len(values)):.4f}"


def report(rows, test_size=TEST_SIZE, smoke=False):
    """Describe data-generating choices and paired Monte Carlo variation."""
    groups = list(summaries(rows))
    reps = len(groups[0][1])
    require(all(len(g[1]) == reps for g in groups), "Incomplete scenario grid")
    extra = [r for r in rows if "order" in r]
    n_order = len([r for r in extra if r["scenario"] == "null"])
    max_se = max(g[3] for g in groups)
    misses = sum(g[3] > TARGET_SE for g in groups)
    diffs = [g[2] for g in groups]
    suffix = "_smoke" if smoke else ""
    flag = " --smoke" if smoke else ""
    lines = [
        "# Synthetic stress tests of follow-up review",
        "",
        (
            "**Synthetic data only.** No clinical records enter this experiment. These results "
            "describe the specified probability models. They cannot validate patient predictions."
        ),
        "",
    ]
    if smoke:
        lines += ["**Smoke test only.** Use the default run for Monte Carlo estimates.", ""]
    primary = {(k[0], k[1]): delta for k, _, delta, _ in groups if k[2:] == ("source", "source")}
    lines += [
        (
            f"Coverage minus random ranged from {min(diffs):+.4f} to {max(diffs):+.4f} "
            f"across {len(groups)} train/test settings. "
            f"The largest Monte Carlo standard error (MCSE) was {max_se:.5f}. "
            f"{misses} of {len(groups)} settings exceeded the planned {TARGET_SE} MCSE. "
            "A precise simulation mean need not imply a reliable gain in a single small study."
        ),
        "",
        (
            f"In the moderate linear setting, the average difference was "
            f"{primary['linear', 60]:+.4f} with 60 candidates and "
            f"{primary['linear', 200]:+.4f} with 200. With a rare high-risk subgroup, "
            f"the corresponding differences were {primary['rare', 60]:+.4f} "
            f"and {primary['rare', 200]:+.4f}. "
            f"{sum(d >= 0.02 for d in diffs)} of {len(diffs)} point estimates reached "
            "the [project plan’s provisional 0.02 margin](../PROJECT_PLAN.md). "
            "This comparison does not establish equivalence or clinical relevance."
        ),
        "",
        "## Main comparison",
        "",
        (
            f"Each row uses {reps} independent draws of a training pool and a fresh test "
            f"population of {test_size:,} people per draw. Each policy sees identical features, "
            "the same initial random 20% of records and the same test cases. A review includes "
            "the full observed record and costs one even if censored. Each arm uses the same "
            f"ridge Cox model (penalty {SPEC['ridge']}) and training-pool standardization. "
            "Coverage greedily increases the average best Gaussian similarity to reviewed profiles."
        ),
        "",
        (
            "The score averages strict-pair concordance at 40%, 60% and 80% of training reviews "
            "with weights ¼, ½ and ¼. A constant fallback gets half credit. Failure counts sum "
            "over these three fits in each draw. MCSE is the sample SD of the within-draw "
            "differences divided by the square root of the number of draws. Intervals quantify "
            "Monte Carlo error in the estimated mean (±1.96 MCSE). They omit model uncertainty "
            "about the real data-generating process. Rows share scenarios and some test samples."
        ),
        "",
        "| Setting | Pool size | Train → test | Censored train / test | Random | Coverage | Δ | MCSE | Approx. 95% MC interval | Failed fits R / C |",
        "|---|---:|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for (name, n, train, test), items, delta, se in groups:
        fr = sum(i["random_fit_failures"] for i in items)
        fc = sum(i["coverage_fit_failures"] for i in items)
        lines.append(
            f"| {name} | {n} | {train} → {test} | "
            f"{_mean(items, 'train_censor'):.1%} / {_mean(items, 'test_censor'):.1%} | "
            f"{_mean(items, 'random'):.4f} | {_mean(items, 'coverage'):.4f} | "
            f"{delta:+.4f} | {se:.5f} | [{delta - 1.96 * se:+.4f}, {delta + 1.96 * se:+.4f}] | {fr} / {fc} |"
        )
    lines += [
        "",
        "## Does the setting change the advantage of coverage?",
        "",
        (
            "Each entry subtracts Δ in the 50% censoring linear setting from Δ in the "
            "indicated setting. Positive values favor coverage more strongly there. The "
            "two simulation streams are independent, so the MCSE of each contrast is the "
            "square root of the sum of the squared MCSEs. The selective setting changes "
            "both censoring and event risk. These exploratory comparisons share a reference."
        ),
        "",
        "| Alternative setting | Change ± MCSE, n = 60 | Change ± MCSE, n = 200 |",
        "|---|---:|---:|",
    ]
    estimates = {
        (key[0], key[1]): (delta, se)
        for key, _, delta, se in groups
        if key[2:] == ("source", "source")
    }
    for name in ("light", "heavy", "selective", "rare", "crossing"):
        contrasts = []
        for n in (60, 200):
            base, base_se = estimates["linear", n]
            delta, se = estimates[name, n]
            contrasts.append(f"{delta - base:+.4f} ± {math.hypot(base_se, se):.4f}")
        lines.append(f"| {name} | " + " | ".join(contrasts) + " |")
    lines += [
        "",
        "## What changes under outcome enrichment?",
        "",
        (
            "The source follows the same linear model and 70% censoring target as the heavy "
            "setting. The selected sample retains each observed event and independently retains "
            "each censored record with probability 51/106, inspired by the "
            "[original study](https://pmc.ncbi.nlm.nih.gov/articles/PMC3074595/). "
            "Sampling continues until the required size. This deliberately simplified design "
            "does not reproduce the original trial or adjust its results."
        ),
        "",
        (
            "For each draw, two independent training pools share a random permutation of row "
            "positions and are tested on the same two independent test cohorts. Changing the "
            "test population keeps fitted models fixed. Changing the training population keeps "
            "test individuals fixed. Entries give mean change ± one MCSE. Δ denotes coverage "
            "minus random. A shift in absolute concordance can occur even if Δ hardly changes."
        ),
        "",
        "| n | Change | Random | Coverage | Δ |",
        "|---:|---|---:|---:|---:|",
    ]
    for n in (60, 200):
        grid = {(k[2], k[3]): records for k, records, _, _ in groups if k[:2] == ("enrichment", n)}
        base = grid["source", "source"]
        for label, changed in [
            ("Test only", grid["source", "selected"]),
            ("Training only", grid["selected", "source"]),
            ("Both", grid["selected", "selected"]),
        ]:
            require(
                [r["rep"] for r in base] == [r["rep"] for r in changed],
                "Unpaired enrichment contrast",
            )
            contrasts = [
                _paired([b[key] - a[key] for a, b in zip(base, changed)])
                for key in ("random", "coverage", "difference")
            ]
            lines.append(f"| {n} | {label} | " + " | ".join(contrasts) + " |")
    if n_order:
        lines += [
            "",
            "## Exploratory order-disagreement rule",
            "",
            (
                f"First {n_order} draws per setting with 60 candidates. The comparison uses "
                f"the same draws for both policies, {SPEC['committee']} bootstrap models and "
                f"mixing weight {SPEC['order_alpha']}. Batches of up to two use paid outcomes "
                "only. Fall back to coverage if support is inadequate. The fallback fraction "
                "counts reviews between 20% and 80%. The change in membership counts records "
                "included by order and absent from coverage at 60% of the budget. "
                "A change in membership alone cannot show improved discrimination."
            ),
            "",
            "| Setting | Train → test | Order | Order − coverage ± MCSE | Fallback | Mean changed at 60% | Failed fits |",
            "|---|---|---:|---:|---:|---:|---:|",
        ]
        for (name, _, train, test), items, _, _ in summaries(extra):
            lines.append(
                f"| {name} | {train} → {test} | {_mean(items, 'order'):.4f} | "
                f"{_paired([i['order_increment'] for i in items])} | "
                f"{_mean(items, 'fallback_reviews') / 36:.1%} | "
                f"{_mean(items, 'different_reviews'):.1f} | "
                f"{sum(i['order_fit_failures'] for i in items)} |"
            )
        missed = sum(
            np.std([r["order_increment"] for r in items], ddof=1) / np.sqrt(len(items)) > TARGET_SE
            for _, items, _, _ in summaries(extra)
        )
        changes = [_mean(items, "order_increment") for _, items, _, _ in summaries(extra)]
        lines += [
            "",
            (
                f"Order minus coverage ranged from {min(changes):+.4f} to {max(changes):+.4f}. "
                f"{missed} of {len(changes)} comparisons exceeded an MCSE of {TARGET_SE}. "
                "The rule is exploratory. No utility weights were tuned on these draws."
            ),
        ]
    lines += [
        "",
        "## Generators and limits",
        "",
        (
            "The two observed features are standard Gaussian with correlation 0.7 before "
            "rare-group modification. Let the linear log hazard L = 0.9x₁ − 0.4x₂. Draw "
            "independent unit exponential clocks E and F. Event time is E exp(−L) and "
            "censor time is F/r unless modified below. Observe the earlier clock and whether "
            "the event occurred first. Estimate r once per setting from the desired quantile "
            "of the unit censor clock divided by event time in 100,000 independent pilot rows. "
            "The default censoring target is 50%. The CSV records r and realized fractions."
        ),
        "",
        "| Scenario | Modification |",
        "|---|---|",
        "| null, linear, strong | Use 0, L or 2L as log hazard. Under the null, expected concordance is 0.5. |",
        "| interaction | Use x₁x₂ − 0.7. A linear Cox fit cannot represent this product. |",
        "| selective | Add 0.6U to L and multiply F by exp(−0.6U − 0.8x₁), where U is an unobserved independent standard normal. Both event risk and censoring change. |",
        "| light, heavy | Set the linear model censoring target to 20% or 70%. |",
        "| enrichment | Cross source and selected training and test populations as described above. |",
        "| rare | In a random 5% group add 3 to x₂ and 2 to the original L. Group membership is hidden. |",
        "| crossing | Hazard exp(L) until time 0.5, then exp(−L). Use the remaining cumulative hazard clock after the switch. |",
        "",
        (
            "Rare and crossing are independent stress scenarios held out from rule design. "
            "They provide no external biological validation. The study uses two synthetic "
            "features and simplified observation mechanisms. It evaluates ranking among "
            "comparable observed pairs. Selective censoring can change which pairs count. "
            "This design does not evaluate clinical calibration, causal effects or confidence "
            "interval coverage for a bootstrap on real participants."
        ),
        "",
        "## Reproduction",
        "",
        (
            f"Run `PYTHONPATH=src .venv/bin/python -m oncopredict.simulation{flag}` "
            f"from the project root. [Per-draw results](../runs/simulation{suffix}.csv) "
            "include the three concordances, weighted means, paired differences, failure "
            "counts and order diagnostics. Empty order fields indicate an unevaluated arm."
        ),
        "",
        (
            f"The seed is {SEED} from [the protocol](../configs/protocol.json). "
            "Separate streams index scenario, pool size, replicate and draw purpose. "
            "The runner caps numerical thread pools at one. "
            "Use `--smoke` for a smaller check with separate output filenames."
        ),
        "",
    ]
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--smoke", action="store_true", help="Short diagnostic with separate outputs"
    )
    args = parser.parse_args()
    suffix = "_smoke" if args.smoke else ""
    test_size = 200 if args.smoke else TEST_SIZE
    rows = run(3, 2, test_size) if args.smoke else run()
    out = ROOT / f"runs/simulation{suffix}.csv"
    save(rows, out)
    path = ROOT / f"reports/simulation{suffix}.md"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(report(rows, test_size, args.smoke), encoding="utf-8")
    print(path)


if __name__ == "__main__":
    main()
