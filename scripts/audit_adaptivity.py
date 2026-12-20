"""Independent standard-library recount of the Step 12 synthetic stress experiment."""

import csv
import math
from itertools import product
from pathlib import Path
from statistics import fmean, stdev

ROOT = Path(__file__).resolve().parents[1]
N = 800
CASES = tuple(f"{i:03b}" for i in range(8))
POLICIES = ("random", "static", "proposed", "full")
FACTORS = ("noise", "selective", "rare")
CRITICAL = 2.8456549279428094  # Student t, df 799, quantile 1 - 0.05 / (2 * 11)


def check(ok, name):
    if not ok:
        raise ValueError(f"Step 12 audit failed for {name}")


def close(a, b, name):
    check(math.isclose(a, b, rel_tol=0, abs_tol=1e-10), f"{name} ({a} vs {b})")


def check_row(r, i, s, p):
    key = i, s, p
    check(r and (int(r["rep"]), r["scenario"], r["policy"]) == key, key)
    n = 62 if p == "full" else 38
    check(int(r["seed"]) == 961700 + i and int(r["budget"]) == n, f"{key} pairing")
    events, failed = int(r["events"]), int(r["failed"])
    check(0 <= events <= n and failed in (0, 1) and (failed or events >= 3), f"{key} support")
    truth, obs = float(r["truth"]), float(r["observed"])
    check(
        0 <= truth <= 1 and 0 <= obs <= 1 and (not failed or truth == obs == 0.5), f"{key} scores"
    )
    pool, paid, k = (int(r[f"rare_{a}"]) for a in ("pool", "paid", "test"))
    parts = [r[a] for a in ("rare_within", "common_within", "cross")]
    if s[-1] == "0":
        check(pool == paid == k == 0 and parts == [""] * 3, f"{key} subgroup off")
    else:
        check(
            0 <= paid <= n and 0 <= pool - paid <= 62 - n and 2 <= k <= 1998,
            f"{key} subgroup sizes",
        )
        a, b, c = map(float, parts)
        check(
            all(0 <= v <= 1 and (not failed or v == 0.5) for v in (a, b, c)),
            f"{key} subgroup scores",
        )
        other = 2000 - k
        wins = a * math.comb(k, 2) + b * math.comb(other, 2) + c * k * other
        close(wins / math.comb(2000, 2), truth, f"{key} pair partition")
    return truth, events, pool, paid, k


def draw(rows, i):
    # Read one complete matched factorial experiment at a time.
    values = {(s, p): check_row(next(rows, None), i, s, p) for s, p in product(CASES, POLICIES)}
    for (s, p), (_, e, pool, paid, k) in values.items():
        check(0 <= values[s, "full"][1] - e <= 24, f"{i} paid events")
        if s[-1] == "1":
            ref = values["001", "full"]
            check((pool, k) == (ref[2], ref[4]), f"{i} shared subgroup")
        if p in ("random", "static", "full"):
            ref = values[s[0] + "0" + s[2], p]
            check(paid == ref[3] and e <= ref[1], f"{i} selective follow-up")
        if p in ("random", "full"):
            check((e, paid) == (values["0" + s[1:], p][1], values["0" + s[1:], p][3]), f"{i} noise")
    diff = {s: values[s, "proposed"][0] - values[s, "static"][0] for s in CASES}
    for j, name in enumerate(FACTORS):
        # Match on the other two switches before averaging the four changes.
        diff[name] = fmean(diff[s[:j] + "1" + s[j + 1 :]] - diff[s] for s in CASES if s[j] == "0")
    return diff


def audit_followup(folder):
    """Recount the separately motivated control without pooling it with the first 11."""
    changes = []
    with (folder / "adaptivity_followup.csv").open(newline="") as f:
        rows = csv.DictReader(f)
        for rep in range(1, N + 1):
            effects = {}
            for name in ("base", "independent", "selective"):
                r = next(rows, None)
                check(
                    r
                    and (int(r["rep"]), int(r["seed"]), r["condition"])
                    == (rep, 971700 + rep, name),
                    "follow-up pairing",
                )
                clock, events = float(r["censor_mean"]), int(r["events"])
                check(0 < clock < math.inf and 0 <= events <= 62, "follow-up clock")
                if name == "base":
                    limit, observed = clock, events
                else:
                    check(clock < limit and events <= observed, "shorter follow-up")
                for p in POLICIES:
                    c, failed = float(r[p]), int(r[p + "_failed"])
                    check(
                        0 <= c <= 1 and failed in (0, 1) and (not failed or c == 0.5),
                        "control score",
                    )
                effects[name] = float(r["proposed"]) - float(r["static"])
            changes.append(effects["selective"] - effects["independent"])
        check(next(rows, None) is None, "extra follow-up rows")
    mean, sd = fmean(changes), stdev(changes)
    margin = 1.9629374611056076 * sd / math.sqrt(N)
    with (folder / "adaptivity_followup_contrast.csv").open(newline="") as f:
        controls = list(csv.DictReader(f))
    check(len(controls) == 1, "one supplementary comparison")
    for field, value in zip(
        ("mean", "sd", "low", "high"), (mean, sd, mean - margin, mean + margin), strict=True
    ):
        close(float(controls[0][field]), value, f"follow-up {field}")


def audit(root=ROOT):
    folder = root / "reports"
    with (folder / "adaptivity_results.csv").open(newline="") as f:
        rows = csv.DictReader(f)
        draws = [draw(rows, i) for i in range(1, N + 1)]
        check(next(rows, None) is None, "extra rows")
    pending = set(CASES + FACTORS)
    with (folder / "adaptivity_contrasts.csv").open(newline="") as f:
        for r in csv.DictReader(f):
            name = r["contrast"]
            check(name in pending, f"unexpected or repeated contrast {name}")
            pending.remove(name)
            x = [sample[name] for sample in draws]
            mean, sd = fmean(x), stdev(x)
            se = sd / math.sqrt(N)
            lo, hi = mean - CRITICAL * se, mean + CRITICAL * se
            for field, val in zip(
                ("mean", "sd", "se", "low", "high"), (mean, sd, se, lo, hi), strict=True
            ):
                close(float(r[field]), val, f"{name} {field}")
            cutoff = 0.005 if name in CASES else 0
            verdict = "above" if lo > cutoff else "below" if hi < cutoff else "unclear"
            check(r["verdict"] == verdict, f"{name} verdict")
    check(not pending, f"missing contrasts {pending}")
    audit_followup(folder)


if __name__ == "__main__":
    audit()
    print(
        "Matched 25,600 scores, 12,800 subgroup partitions, 11 simultaneous comparisons "
        "and the separate 800-draw control."
    )
