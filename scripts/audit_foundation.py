"""Recount the transfer evidence from published aggregates using the standard library."""

import csv
import hashlib
import json
from collections import defaultdict
from itertools import product
from math import isclose, sqrt
from pathlib import Path
from statistics import fmean, median, stdev

ROOT = Path(__file__).resolve().parents[1]
REPORTS = ROOT / "reports"
CONDITIONS = ("rav_signal", "pathway_signal", "null")
ACTIONS = ("random", "coverage")
MODELS = ("hallmark", "rav", "pca", "gaussian", "shuffled")
BUDGET = (5, 10, 20, 40, 60, 80, 100)
PAID = dict(zip(BUDGET, (9, 15, 27, 51, 76, 100, 124), strict=True))
POST = ("rav", "shuffled", "centered_rav", "centered_shuffled", "mean")
START = range(8101, 8106)


def check(condition, key):
    if not condition:
        raise ValueError(f"Step 20 aggregate mismatch for {key}")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rows(stem):
    with (REPORTS / f"foundation_{stem}.csv").open() as stream:
        yield from csv.reader(stream)


def provenance():
    original = json.loads((REPORTS / "foundation_screen.json").read_text())
    data = json.loads((REPORTS / "foundation_checks.json").read_text())
    model = json.loads((REPORTS / "foundation_geometry.json").read_text())
    check(
        model["first_run_sha256"] == sha(REPORTS / "foundation_counts.csv")
        and model["protocol_sha256"] == sha(ROOT / "docs/foundation_offset.md")
        and not model["patient_scoring"]
        and model["post_hoc"],
        "diagnostic scope",
    )
    check(
        all(sha(ROOT / name) == value for name, value in data["design_hashes"].items()),
        "design hashes",
    )
    check(
        set(data["additional_links"]) | set(data["unresolved"]) == set(original["unresolved"])
        and data["mapped"] == original["mapped"] + 2 == 535
        and data["unresolved"] == ["ERP023082"]
        and data["training_ids_matched"] == 536
        and data["direct_matches"] == []
        and not data["patient_scoring"]
        and not data["external_scoring"]
        and data["patient_models_fitted"] == 0,
        "study accounting",
    )
    unit = data["example"]
    check(
        data["example_columns_matched"] == 20
        and data["direct_error_below_1e_8"]
        and data["held_out_invariance"]
        and unit["upstream_default"] == -0.7251
        and unit["upstream_alternate"] == -30.822
        and len(unit["axis_rmse"]) == 20
        and median(unit["axis_rmse"].values()) <= 0.6,
        "package and projection tests",
    )
    items = rows("loading_loss")
    check(
        next(items) == ["axis", "source_missing", "common_missing", "source_pass", "common_pass"],
        "loading columns",
    )
    missing = [[], []]
    for i in range(1, 4765):
        name, a, b, c, d = next(items)
        x, y = float(a), float(b)
        check(
            name == f"RAV{i}" and 0 <= x <= y <= 1 and (int(c), int(d)) == (x <= 0.30, y <= 0.30),
            name,
        )
        missing[0].append(x)
        missing[1].append(y)
    check(next(items, None) is None, "extra loading")
    for j, key in enumerate(("source", "common_symbols_only")):
        stats = data[key]
        check(
            stats["axes_pass"] == sum(v <= 0.3 for v in missing[j])
            and abs(median(missing[j]) - stats["missing_energy_quantiles"]["median"]) < 1e-8
            and abs(stats["fraction"] - stats["matched"] / 13934) < 1e-8,
            key,
        )
    check(
        data["source"]["fraction"] < 0.70
        and data["source"]["axes_pass"] < 2382
        and data["gates"] == {"gene_coverage": False, "axis_coverage": False},
        "stop decision",
    )


def counts(data, expected, percent):
    check(data[:-5] == list(map(str, expected)), expected)
    twice, pairs, paid, events, failed = map(int, data[-5:])
    check(
        0 < pairs <= 610
        and 0 <= twice <= 2 * pairs
        and paid == PAID[percent]
        and 0 <= events <= paid
        and 0 <= failed <= 3
        and (failed != 3 or twice == pairs)
        and events >= 3 * (3 - failed),
        expected,
    )
    return twice / (2 * pairs), pairs, paid, events, failed


def first_run():
    trial_scores = defaultdict(list)
    pooled = defaultdict(list)
    source = rows("counts")
    check(
        next(source)
        == [
            "simulation",
            "setting",
            "partition",
            "start",
            "policy",
            "model",
            "budget",
            "twice_concordant",
            "comparable",
            "paid",
            "events",
            "failures",
        ],
        "header",
    )
    for i, setting in product(range(50), CONDITIONS):
        denominators = set()
        complete = {}
        for s in START:
            seed = {}
            for p in ACTIONS:
                paid = {}
                for m in MODELS:
                    last = 0
                    for b in BUDGET:
                        k = (i, setting, 3101 + i % 10, s, p, m, b)
                        rec = counts(next(source), k, b)
                        c, n, _, e, _ = rec
                        denominators.add(n)
                        check(paid.setdefault(b, rec[2:]) == rec[2:] and e >= last, k)
                        last = e
                        if b <= 20:
                            check(seed.setdefault((m, b), rec) == rec, k)
                        if b == 100:
                            check(complete.setdefault(m, rec) == rec and e % 2 == 0, k)
                        pooled[setting, p, m, b].append(rec)
                        if p == "random" and b == 60:
                            trial_scores["initial", setting, m, i].append(c)
        check(len(denominators) == 1, "changed pairs")
    check(next(source, None) is None, "extra first run")
    return trial_scores, pooled


def post_run(trials):
    source = rows("offset")
    check(
        next(source)
        == [
            "simulation",
            "partition",
            "start",
            "model",
            "twice_concordant",
            "comparable",
            "paid",
            "events",
            "failures",
        ],
        "diagnostic header",
    )
    for i in range(50, 150):
        pairs = set()
        for s in START:
            paid = set()
            for m in POST:
                rec = counts(next(source), (i, 3101 + i % 10, s, m), 60)
                trials["offset", "rav_signal", m, i].append(rec[0])
                pairs.add(rec[1])
                paid.add(rec[2:])
            check(len(paid) == 1, (i, s))
        check(len(pairs) == 1, i)
    check(next(source, None) is None, "extra diagnostic")


def match(row, key, expected):
    check(row[: len(key)] == list(map(str, key)) and len(row) == len(key) + len(expected), key)
    for obs, target in zip(row[len(key) :], expected, strict=True):
        check(isclose(float(obs), target, abs_tol=6e-10, rel_tol=0), (key, obs, target))


def curves(pooled):
    output = rows("curves")
    summary = rows("summary")
    check(len(next(output)) == 9 and len(next(summary)) == 7, "curve columns")
    for w, p, m in product(CONDITIONS, ACTIONS, MODELS):
        scores, diffs = {}, {}
        for b in BUDGET:
            k = (w, p, m, b)
            check(len(pooled[k]) == 250, k)
            c, _, paid, event, fail = map(fmean, zip(*pooled[k], strict=True))
            ref = fmean(row[0] for row in pooled[w, p, "hallmark", b])
            scores[b], diffs[b] = c, c - ref
            match(next(output), k, [c, c - ref, paid / 3, event / 3, fail / 3])
        weighted = [(d[40] + 2 * d[60] + d[80]) / 4 for d in (scores, diffs)]
        match(next(summary), (w, p, m), [*weighted, scores[60], scores[100]])
    check(next(output, None) is None and next(summary, None) is None, "extra curve")


def contrasts(trials):
    output = rows("contrasts")
    check(
        next(output)
        == [
            "stage",
            "setting",
            "model_a",
            "model_b",
            "cohorts",
            "c_a",
            "c_b",
            "delta",
            "mc_se",
            "low",
            "high",
        ],
        "contrasts",
    )
    initial = [("initial", w, "rav", m) for w, m in product(CONDITIONS, MODELS) if m != "rav"]
    followup = [
        ("offset", "rav_signal", a, b)
        for a, b in [
            ("shuffled", "centered_shuffled"),
            ("rav", "centered_rav"),
            ("rav", "shuffled"),
            ("centered_rav", "centered_shuffled"),
            ("mean", "rav"),
        ]
    ]
    for stage, w, a, b in initial + followup:
        ids = range(50) if stage == "initial" else range(50, 150)
        pair = [[fmean(trials[stage, w, m, i]) for i in ids] for m in (a, b)]
        delta = [x - y for x, y in zip(*pair, strict=True)]
        avg = fmean(delta)
        se = stdev(delta) / sqrt(len(delta))
        # 97.5th percentiles of Student t with 49 and 99 degrees of freedom.
        half = se * (2.009575237129 if stage == "initial" else 1.984216951509)
        match(
            next(output),
            (stage, w, a, b),
            [len(ids), *map(fmean, pair), avg, se, avg - half, avg + half],
        )
    check(next(output, None) is None, "extra contrast")


def main():
    provenance()
    trials, totals = first_run()
    post_run(trials)
    curves(totals)
    contrasts(trials)
    print(
        "Recounted 4,764 loading columns, 55,000 aggregate rows, 210 curve points and 17 contrasts."
    )


if __name__ == "__main__":
    main()
