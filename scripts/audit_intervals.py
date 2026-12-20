"""Recount Step 7 from synthetic ledgers without importing the study package.

Use standard-library order statistics and cluster summaries. NumPy reads the
numeric blocks. No compiler or biological inputs are needed for this recount.
"""

import hashlib
import json
import math
import statistics as st
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "runs" / "intervals"


def ensure(ok, name):
    if not ok:
        raise ValueError(f"Step 7 audit failed for {name}")


def near(a, b):
    ensure(math.isclose(a, b, rel_tol=0, abs_tol=1e-12), f"{a} vs {b}")


def quantile(ordered, probability):
    position = (len(ordered) - 1) * probability
    index = int(position)
    return ordered[index] + (position - index) * (ordered[math.ceil(position)] - ordered[index])


def recount_development():
    run = json.loads((OUT / "manifest.json").read_text())
    summary = json.loads((OUT / "summary.json").read_text())["settings"]
    ensure(run["meta"]["real_records"] == 0, "simulated inputs")
    ensure(len(run["files"]) == 648, "block count")
    counts = 0
    for j, label in enumerate(("null", "independent", "selective", "enriched")):
        groups = {(1, 62): [], (3, 124): [], (3, 248): [], (2, 62): []}
        targets = []
        cohorts = []
        for key, digest in run["files"].items():
            source, setting, n, start, end = map(int, Path(key).stem.split("-"))
            if setting != j:
                continue
            path = OUT / key
            ensure(hashlib.sha256(path.read_bytes()).hexdigest() == digest, key)
            with np.load(path, allow_pickle=False) as payload:
                ensure(len(payload["points"]) == end - start, "block length")
                rows = payload["points"].tolist()
                groups[source, n].append((start, end))
                if source == 2:
                    ensure(payload["draws"].shape == (end - start, 1000, 8), "inner draws")
                    cohorts.extend(zip(rows, payload["draws"].tolist()))
                else:
                    targets.extend(x for x in rows if math.isfinite(x[2]))
        for group, spans in groups.items():
            expected = {1: 4096, 2: 160, 3: 400}[group[0]]
            ids = [i for a, b in sorted(spans) for i in range(a, b)]
            ensure(ids == list(range(expected)), "replicate indices")
        case = summary[label]
        for i, n in enumerate((62, 124, 248)):
            actual = [x for x in targets if x[0] == n]
            expected = case["training"][i]
            ensure(len(actual) == expected["supported"], "training cohorts")
            for name, col in (("G", 4), ("D", 5)):
                values = [x[col] if col == 4 else x[3] - x[2] for x in actual]
                near(st.fmean(values), expected[name]["mean"])
                near(st.stdev(values), expected[name]["sd"])
            near(st.fmean(x[3] - x[2] < -0.020 for x in actual), expected["loss"])
        for name, col in (("G", 4), ("D", 5)):
            target = st.fmean(x[col] for x in targets if x[0] == 62) if j else 0.0
            near(target, case[name]["target"])
            for limit, minimum, method in ((199, 190, "early"), (1000, 950, "all")):
                hits, reflected, widths, deviations = [], [], [], []
                for point, draws in cohorts:
                    values = sorted(
                        row[col] if col == 4 else row[3] - row[2]
                        for row in draws[:limit]
                        if math.isfinite(row[2])
                    )
                    if len(values) < minimum or not math.isfinite(point[col]):
                        continue
                    low, high = (quantile(values, p) for p in (0.025, 0.975))
                    hits.append(low <= target <= high)
                    reflected.append(low <= 2 * point[col] - target <= high)
                    deviations.append(st.stdev(values))
                    widths.append(high - low)
                check = case[name][method]
                ensure(len(hits) == check["experiments"], "evaluable samples")
                ensure(sum(hits) == check["percentile"]["hits"], "percentile inclusion")
                ensure(sum(reflected) == check["basic"]["hits"], "reflected inclusion")
                near(st.fmean(widths), check["width"]["mean"])
                near(st.fmean(deviations), check["mean_boot_sd"])
                if method == "all":
                    counts += len(hits)
    print(f"Recounted {counts:,} paired contrast intervals and 12 cohort-size cells.")


def recount_sizing():
    data = json.loads((ROOT / "runs/validation_size/ledger.json").read_text())
    ensure(data["real_records"] == 0 and len(data["rows"]) == 21504, "test grid")
    expected = {(p, r) for p in range(48) for r in range(32)}
    for arm in ["matched", "shorter"]:
        study = data["summary"][arm]
        good = {goal: [] for goal in ("0.010", "0.020", "0.030")}
        for index, n in enumerate((60, 120, 240, 480, 960, 1920, 3840)):
            rows = [row for row in data["rows"] if row["arm"] == arm and row["n"] == n]
            ensure({(r["pool"], r["rep"]) for r in rows} == expected, "test pair indices")
            check = study["grid"][index]
            ensure(n == check["n"], "test size sequence")
            near(st.fmean(r["events"] for r in rows), check["mean_events"])
            for goal, passed in good.items():
                by_pool = [0] * 48
                for row in rows:
                    pool = row["pool"]
                    truth = data["sources"][pool]["reference"][arm]
                    fit = row["estimates"]
                    if fit is None:
                        continue
                    difference = fit["partial"] - fit["full"]
                    if abs(fit["full"] - truth["full"]) <= 0.05 and abs(
                        difference - truth["delta"]
                    ) <= float(goal):
                        by_pool[pool] += 1
                rates = [c / 32 for c in by_pool]
                near(st.fmean(rates), check["success"][goal]["fraction"])
                near(st.stdev(rates) / math.sqrt(48), check["success"][goal]["mcse"])
                passed.append((n, st.fmean(rates) >= 0.95))
        for goal, grid in good.items():
            result = None
            for n, passed in reversed(grid):
                if not passed:
                    break
                result = n
            ensure(result == study["thresholds"][goal]["n"], "sustained goal")
    print("Recounted all 21,504 test evaluations and 6 sustained size thresholds.")


if __name__ == "__main__":
    recount_development()
    recount_sizing()
