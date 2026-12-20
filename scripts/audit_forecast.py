"""Independently replay Step 14 blend arithmetic and paired decisions from CSV."""

import csv
import math
from pathlib import Path
from statistics import fmean, stdev

ROOT = Path(__file__).resolve().parents[1]
CASES = ("base", "independent", "selective")
STAGES = {
    "oracle": (800, 991700, ("static", "pooled", "individual", "oracle", "latent")),
    "pilot": (200, 1001700, ("static", "pooled", "individual", "blend")),
}
CONTRASTS = {
    "oracle": ("oracle-pooled", "oracle-individual", "latent-pooled"),
    "pilot": ("blend-pooled", "blend-individual", "blend-static"),
}
CRITICAL = {
    "oracle": 2.7804792601100368,  # Student t, df 799, quantile 1 - 0.05 / (2 * 9)
    "pilot": 1.9719565442517535,  # Student t, df 199, quantile 0.975
}


def check(ok, detail):
    if not ok:
        raise ValueError(f"Step 14 audit failed for {detail}")


def close(a, b, detail):
    check(math.isclose(a, b, rel_tol=0, abs_tol=1e-10), f"{detail} ({a} vs {b})")


def paired_row(rows, key, field, expected):
    row = next(rows, None)
    check(
        row
        and (int(row["rep"]), int(row["seed"]), row["condition"]) == key
        and row[field] == str(expected),
        f"{key} {field} {expected}",
    )
    return row


def scores(rows, key, policies):
    truth, observed, events, overlaps = {}, {}, {}, {}
    for p in policies:
        r = paired_row(rows, key, "policy", p)
        check(int(r["budget"]) == 38 and 0 <= int(r["fallback"]) <= 25, f"{key} {p} counts")
        events[p] = int(r["events"])
        check(0 <= events[p] <= 38 and int(r["failed"]) == int(events[p] < 3), f"{key} {p} support")
        truth[p], observed[p] = float(r["truth"]), float(r["observed"])
        check(0 <= truth[p] <= 1 and 0 <= observed[p] <= 1, f"{key} {p} concordance")
        if events[p] < 3:
            check(truth[p] == observed[p] == 0.5, f"{key} {p} constant prediction")
        overlaps[p] = int(r["overlap_pooled"]), int(r["overlap_individual"])
    common = overlaps["pooled"][1]
    check(
        overlaps["pooled"] == (25, common) and overlaps["individual"] == (common, 25),
        f"{key} reference overlaps",
    )
    # All methods add 25 of 49 records. Shared purchases have the same event flags.
    for p, (a, b) in overlaps.items():
        check(
            1 <= a <= 25 and 1 <= b <= 25 and abs(a - b) <= 25 - common <= 50 - a - b,
            f"{key} {p} overlaps",
        )
        for other, k in (("pooled", a), ("individual", b)):
            check(abs(events[p] - events[other]) <= 25 - k, f"{key} {p} shared events")
            if k == 25:
                for values in (truth, observed):
                    close(values[p], values[other], f"{key} {p} identical selections")
    return truth, events


def replay(rows, key, totals):
    """Recover the prefix from the final count, then refit from earlier purchases only."""
    path = [paired_row(rows, key, "review", i) for i in range(14, 39)]
    ids = {int(row["id"]) for row in path}
    check(len(ids) == 25 and ids <= set(range(62)), f"{key} purchased IDs")
    prefix = totals["blend"] - sum(int(row["event"]) for row in path)
    check(
        0 <= prefix <= 13 and all(0 <= x - prefix <= 25 for x in totals.values()), f"{key} prefix"
    )
    hits = prefix
    products, squares = [], []
    for j, row in enumerate(path, 14):
        label = f"{key} review {j}"
        event = int(row["event"])
        check(event in (0, 1), f"{label} flag")
        p, r, a, w = (float(row[f]) for f in ("pooled", "individual", "alpha", "weight"))
        check(all(0 <= x <= 1 for x in (p, r, a, w)), f"{label} probabilities")
        close(p, (hits + 0.5) / j, f"{label} pooled")
        slope = math.fsum(products) / (1 + math.fsum(squares))
        close(a, max(0, min(1, slope)), f"{label} alpha")
        close(w, p + a * (r - p), f"{label} weight")
        hits += event
        products.append((r - p) * (event - p))
        squares.append((r - p) ** 2)
    return prefix


def contrast(row, key, differences):
    mean, sd = fmean(differences), stdev(differences)
    se = sd / math.sqrt(len(differences))
    width = CRITICAL[key[0]] * se
    low, high = mean - width, mean + width
    for field, value in zip(
        ("mean", "sd", "se", "low", "high"), (mean, sd, se, low, high), strict=True
    ):
        close(float(row[field]), value, f"{key} {field}")
    verdict = "positive" if low > 0 else "negative" if high < 0 else "unclear"
    check(row["verdict"] == verdict, f"{key} verdict")


def audit(root=ROOT):
    folder = root / "reports"
    pending = {}
    with (folder / "forecast_trace.csv").open(newline="") as f:
        trace = csv.DictReader(f)
        for stage, (n, offset, policies) in STAGES.items():
            with (folder / f"forecast_{stage}.csv").open(newline="") as g:
                rows = csv.DictReader(g)
                for i in range(1, n + 1):
                    for case in CASES:
                        key = i, offset + i, case
                        values, events = scores(rows, key, policies)
                        if stage == "pilot":
                            prefix = replay(trace, key, events)
                            if case == "base":
                                base = prefix
                            else:
                                check(prefix <= base, f"{key} shorter follow-up")
                        for name in CONTRASTS[stage]:
                            left, right = name.split("-")
                            pending.setdefault((stage, case, name), []).append(
                                values[left] - values[right]
                            )
                check(next(rows, None) is None, f"extra {stage} rows")
        check(next(trace, None) is None, "extra trace rows")
    with (folder / "forecast_contrasts.csv").open(newline="") as f:
        for row in csv.DictReader(f):
            key = row["stage"], row["condition"], row["contrast"]
            check(key in pending, f"unexpected or repeated contrast {key}")
            contrast(row, key, pending.pop(key))
    check(not pending, f"missing contrasts {list(pending)}")


if __name__ == "__main__":
    audit()
    print("Checked 14,400 scores, 15,000 blend decisions and 18 paired contrasts.")
