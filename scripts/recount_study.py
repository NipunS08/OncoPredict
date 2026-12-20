"""Offline arithmetic cross-check of fixed GSE26549 study outputs. Only the standard library."""

import csv
import gzip
import hashlib
import json
import math
import sys
from itertools import combinations, product
from pathlib import Path
from statistics import fmean

ROOT = Path(__file__).resolve().parents[1]
SOURCE_SHA256 = "fe5ae24aafc2a2c479d08b5f7ec795c2b0c544189fd8c410e31d767493928388"
REFERENCES = ("original", "common")
POLICIES = ("random", "coverage", "diversity", "order")
PERCENT = (5, 10, 20, 40, 60, 80, 100)
PARTITIONS = range(3101, 3111)
STARTS = range(8101, 8106)
FOLDS = range(3)


class Mismatch(ValueError):
    """An aggregate or fixed input failed a consistency check."""


def check(ok, what):
    if not ok:
        raise Mismatch(what)


def same(a, b, what):
    if isinstance(a, (list, tuple)):
        check(isinstance(b, (list, tuple)) and len(a) == len(b), what)
        for x, y in zip(a, b):
            same(x, y, what)
    else:
        check(math.isfinite(a) and math.isclose(a, b, abs_tol=1e-12, rel_tol=0), what)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def baseline(path):
    """Read metadata directly in source sample order, without sorting identifiers."""
    stage = "time of biopsy"
    duration = "oral cancer-free survival time (years)"
    status = "outcome"
    fields = {}
    ids = []
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        reader = csv.reader(stream, delimiter="\t")
        for row in reader:
            if not row:
                continue
            if row[0] == "!Sample_geo_accession":
                check(not ids, "Repeated accession header")
                ids = row[1:]
            if row[0] == "!Sample_characteristics_ch1":
                key = row[1].partition(": ")[0]
                if key in {stage, duration, status}:
                    prefix = key + ": "
                    check(
                        key not in fields and all(x.startswith(prefix) for x in row[1:]),
                        "Repeated or inconsistent GEO field",
                    )
                    fields[key] = [x.removeprefix(prefix) for x in row[1:]]
            if row[0] == "!series_matrix_table_begin":
                header = next(reader, [])
                check(
                    header
                    and header[0] == "ID_REF"
                    and len(set(ids)) == len(ids)
                    and len(header) == len(ids) + 1
                    and set(header[1:]) == set(ids),
                    "Unmatched sample columns",
                )
                break
        else:
            raise Mismatch("Missing series table")
    check(
        ids and len(fields) == 3 and all(len(v) == len(ids) for v in fields.values()),
        "Incomplete follow-up fields",
    )
    labels = []
    all_events = 0
    for timing, years, outcome in zip(fields[stage], fields[duration], fields[status]):
        check(
            timing in {"biopsy at baseline", "biopsy at 3 months after inclusion"},
            "Unknown biopsy timing",
        )
        check(
            outcome in {"oral cancer development", "no oral cancer development"},
            "Unknown follow-up status",
        )
        observed = outcome == "oral cancer development"
        t = float(years)
        check(math.isfinite(t) and t > 0, "Invalid duration")
        all_events += observed
        if timing == "biopsy at baseline":
            labels.append((t, observed))
    return labels, len(ids), all_events


def count_pairs(labels, test, scores):
    """Integer twice-credit by budget, with no comparisons across test folds."""
    credits = [0] * len(scores)
    pairs = 0
    for a, b in combinations(range(len(test)), 2):
        if labels[test[a]][0] > labels[test[b]][0]:
            a, b = b, a
        t, observed = labels[test[a]]
        if not observed or t == labels[test[b]][0]:
            continue
        pairs += 1
        for i, s in enumerate(scores):
            credits[i] += 2 if s[a] > s[b] else int(s[a] == s[b])
    return credits, pairs


def ledger(path):
    rows = {}
    with path.open() as stream:
        for line in stream:
            row = json.loads(line)
            key = tuple(row[k] for k in ("partition", "start", "fold", "policy"))
            check(key not in rows, "Duplicate ledger entry")
            rows[key] = row
    return rows


def recount(rows, labels, splits):
    keys = set(product(PARTITIONS, STARTS, FOLDS, POLICIES))
    check(set(rows) == keys, "Missing or unexpected ledger entries")
    universe = set(range(len(labels)))
    curves = {p: [] for p in POLICIES}
    pair_totals = {}
    full_scores = {}
    for partition, start, policy in product(PARTITIONS, STARTS, POLICIES):
        credits = [0] * len(PERCENT)
        pairs = 0
        held = []
        for fold in FOLDS:
            r = rows[partition, start, fold, policy]
            test, order, scores = r["test"], r["order"], r["scores"]
            check(
                all(type(i) is int for i in test + order)
                and sorted(test + order) == sorted(universe),
                "Repeated patient or training/test overlap",
            )
            check(
                len(test) in {len(labels) // len(FOLDS), math.ceil(len(labels) / len(FOLDS))}
                and sum(labels[i][1] for i in test) * len(FOLDS) == sum(d for _, d in labels),
                "Unbalanced held-out fold",
            )
            check(splits.setdefault((partition, fold), test) == test, "Different held-out folds")
            held.extend(test)
            check(len(scores) == len(r["ledger"]) == len(PERCENT), "Missing checkpoint")
            for p, score, record in zip(PERCENT, scores, r["ledger"]):
                check(
                    len(score) == len(test) and all(map(math.isfinite, score)),
                    "Invalid risk scores",
                )
                n = math.ceil(p * len(order) / 100)
                n_events = sum(labels[idx][1] for idx in order[:n])
                check(
                    record["budget"] == p and record["paid"] == n and record["events"] == n_events,
                    "Review counts disagree with GEO",
                )
                reason = record["fit_failure"]
                if n_events < 3:
                    check(reason == "under_three_events", "Missing sparse-event fallback")
                elif count_pairs(labels, order[:n], [])[1] == 0:
                    check(reason == "no_pair", "Missing pair fallback")
                else:
                    check(reason in {"", "numerical_failure"}, "Incorrect fallback")
                if reason:
                    check(all(v == 0 for v in score), "Failed fit has nonconstant risk")
            ref = rows[partition, start, fold, "random"]
            prefix = math.ceil(len(order) / 5)
            check(order[:prefix] == ref["order"][:prefix], "Different initial reviews")
            if policy == "random":
                check(
                    splits.setdefault((partition, start, fold), order) == order,
                    "Different random controls",
                )
            same(scores[:3], ref["scores"][:3], "Initial risk mismatch")
            same(
                scores[-1],
                full_scores.setdefault((partition, fold), scores[-1]),
                "Full-review risk mismatch",
            )
            wins, total = count_pairs(labels, test, scores)
            credits = [a + b for a, b in zip(credits, wins)]
            pairs += total
        check(sorted(held) == sorted(universe), "Incomplete held-out partition")
        check(
            pairs > 0 and pair_totals.setdefault(partition, pairs) == pairs,
            "Inconsistent or unsupported pair count",
        )
        curves[policy].append([v / (2 * pairs) for v in credits])
    return {p: list(map(fmean, zip(*values))) for p, values in curves.items()}, list(
        pair_totals.values()
    )


def area(triple):
    a, b, c = triple
    return (a + 2 * b + c) / 4


def bounds(values):
    """Empirical 2.5th and 97.5th percentiles by linear order-statistic interpolation."""
    x = sorted(values)
    check(x and all(map(math.isfinite, x)), "Invalid bootstrap values")
    limits = []
    for numerator in (1, 39):
        lo, rest = divmod(numerator * (len(x) - 1), 40)
        limits.append(x[lo] + (x[lo + 1] - x[lo]) * rest / 40 if rest else x[lo])
    return limits


def verify_point(curves, pairs, summary, policies):
    check(summary["comparable_pairs"] == pairs, "Partition pair denominators disagree")
    for p in policies:
        saved = summary["policies"][p]
        same(curves[p], saved["curve"], "Concordance curve mismatch")
        value = area(curves[p][3:6])
        same(value, saved["area"], "Integrated concordance mismatch")
        same(value - area(curves["random"][3:6]), saved["gain"], "Integrated contrast mismatch")


def paired(rows, policy, ref):
    """Rebuild contrasts within each draw. Order exists only for the first 250."""
    values = {"vs_full": [], "vs_random": [], "vs_coverage": []}
    for i, row in enumerate(rows):
        item = row[ref]
        check(
            row["draw"] == i and ("order" in item) == (i < 250),
            "Incorrect paired draw index or order scope",
        )
        if policy == "order" and i >= 250:
            continue
        estimate = item["order"] if policy == "order" else item[policy][1]
        values["vs_full"].append(estimate - item["full"])
        for comparator in ("random", "coverage"):
            values["vs_" + comparator].append(estimate - item[comparator][1])
    return values


def check_resamples(rows, original, shared, uncertainty, compatibility, study):
    check(
        len(rows)
        == len(original)
        == len(shared)
        == 1000
        == study["supported"]
        == uncertainty["attempts"]
        == uncertainty["bootstrap_valid"]
        == compatibility["bootstrap"]["attempts"]
        == compatibility["bootstrap"]["valid"],
        "Draw count mismatch",
    )
    primary = []
    for i, (row, prior, previous) in enumerate(zip(rows, original, shared)):
        check(
            row["draw"] == previous["draw"] == i
            and row["distinct"] == previous["distinct"] == prior[0]
            and row["events"] == previous["events"] == prior[1],
            "Unmatched draw",
        )
        for ref in REFERENCES:
            item = row[ref]
            check(
                all(len(item[p]) == 3 for p in POLICIES[:3])
                and all(0 <= v <= 1 for p in POLICIES[:3] for v in item[p])
                and 0 <= item["full"] <= 1
                and ("order" not in item or 0 <= item["order"] <= 1),
                "Bootstrap concordance outside range",
            )
            gain = area(item["coverage"]) - area(item["random"])
            same(gain, previous[ref + "_gain"], "Shared-study draw differs")
            same(item["full"], previous[ref + "_full"], "Full-review draw differs")
            if ref == "original":
                same(gain, prior[2], "Primary draw differs")
                primary.append(gain)
    same(bounds(primary), uncertainty["interval"], "Primary interval differs")
    for ref in REFERENCES:
        gains = [area(r[ref]["coverage"]) - area(r[ref]["random"]) for r in rows]
        same(
            bounds(gains),
            compatibility["bootstrap"]["intervals"][ref + "_gain"],
            "Integrated interval differs",
        )
        same(
            bounds(r[ref]["full"] for r in rows),
            study["results"][ref]["interval"],
            "Full-review interval differs",
        )
    return bounds(primary)


def run(root=ROOT):
    source = root / "data/raw/GSE26549_series_matrix.txt.gz"
    check(digest(source) == SOURCE_SHA256, "Pinned GSE26549 digest mismatch")
    labels, n, events = baseline(source)
    check(
        (n, events, len(labels), sum(d for _, d in labels)) == (86, 35, 62, 21),
        "Unexpected source population",
    )
    runs = root / "runs"
    folder = runs / "budget"

    def read(relative):
        with (runs / relative).open() as f:
            return json.load(f)

    points = read("budget/points.json")
    study = read("budget/study.json")
    for name in ("points.json", "bootstrap.json"):
        check(digest(folder / name) == study["artifacts"][name], "Step 4 input digest mismatch")
    compatibility = read("compatibility/study.json")
    uncertainty = read("uncertainty.json")
    draws = read("budget/bootstrap.json")["rows"]
    primary_ci = check_resamples(
        draws,
        read("draws.json")["bootstrap"],
        read("compatibility/bootstrap.json"),
        uncertainty,
        compatibility,
        study,
    )
    lines = ["GSE26549 baseline with 62 people and 21 events. All checked comparisons agreed."]
    splits = {}
    changes = {}
    for ref in REFERENCES:
        path = folder / f"{ref}.jsonl"
        check(digest(path) == points["ledgers"][ref], "Ledger digest mismatch")
        rows = ledger(path)
        prior = ledger(
            runs / ("primary.jsonl" if ref == "original" else "compatibility/common.jsonl")
        )
        check(
            prior == {k: v for k, v in rows.items() if k[-1] in POLICIES[:2]},
            "Prior ledger mismatch",
        )
        curves, pairs = recount(rows, labels, splits)
        verify_point(curves, pairs, points["results"][ref], POLICIES)
        verify_point(curves, pairs, compatibility["results"][ref], POLICIES[:2])
        saved = study["results"][ref]
        full = curves["random"][-1]
        gain = area(curves["coverage"][3:6]) - area(curves["random"][3:6])
        same(full, saved["full"], "Full-review point mismatch")
        ci = bounds(area(row[ref]["coverage"]) - area(row[ref]["random"]) for row in draws)
        if ref == "original":
            previous = ledger(runs / "adaptive.jsonl")
            check(
                rows == {k: v for k, v in previous.items() if k[-1] in POLICIES},
                "Prior four-policy ledger mismatch",
            )
            verify_point(curves, pairs, read("primary.json"), POLICIES[:2])
            verify_point(curves, pairs, read("adaptive.json"), POLICIES)
            same(full, uncertainty["full_signal"], "Full signal mismatch")
            same(gain, uncertainty["estimate"], "Primary estimate mismatch")
            same(ci, primary_ci, "Primary interval mismatch")
        lines.append(
            f"{ref} full {full:.6f}, integrated coverage - random {gain:+.6f} "
            f"[{ci[0]:+.6f}, {ci[1]:+.6f}], pairs per partition {min(pairs)}-{max(pairs)}"
        )
        for p in POLICIES:
            same(curves[p], study["audit"]["curves"][ref][p], "Audited curve mismatch")
            result = saved["policies"][p]
            estimate = curves[p][4]
            same(estimate, result["c60"], "60% point mismatch")
            diff = paired(draws, p, ref)
            check(result["draws"] == len(diff["vs_full"]), "Wrong interval denominator")
            for key, base in [
                ("vs_full", full),
                ("vs_random", curves["random"][4]),
                ("vs_coverage", curves["coverage"][4]),
            ]:
                same(estimate - base, result["estimates"][key], "60% contrast mismatch")
                same(bounds(diff[key]), result["intervals"][key], "Paired percentile mismatch")
            delta = estimate - full
            if ref == "original":
                changes[p] = delta, diff["vs_full"]
            else:
                prior_delta, prior_draws = changes[p]
                same(delta - prior_delta, study["changes"][p]["change"], "Reference shift mismatch")
                same(
                    bounds(b - a for a, b in zip(prior_draws, diff["vs_full"], strict=True)),
                    study["changes"][p]["interval"],
                    "Paired shift interval mismatch",
                )
            lo, hi = bounds(diff["vs_full"])
            lines.append(
                f"  {p} C60 {estimate:.6f}, C60 - full {delta:+.6f} "
                f"[{lo:+.6f}, {hi:+.6f}] ({len(diff['vs_full'])} draws)"
            )
            if p == "coverage":
                low, high = bounds(diff["vs_random"])
                lines.append(
                    f"  C60 coverage - random {estimate - curves['random'][4]:+.6f} "
                    f"[{low:+.6f}, {high:+.6f}]"
                )
    return lines


if __name__ == "__main__":
    try:
        print("\n".join(run()))
    except Mismatch as error:
        sys.exit(f"Recount failed. {error}")
    except (OSError, ValueError, TypeError, KeyError, IndexError, csv.Error, EOFError):
        sys.exit("Recount failed. A required local artifact is missing or malformed.")
