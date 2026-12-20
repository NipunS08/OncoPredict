"""Independently recount Step 21 from aggregate exports, without model or patient data."""

import csv
import hashlib
import json
import math
import re
from itertools import product
from pathlib import Path
from statistics import fmean, stdev
from typing import NamedTuple

ROOT = Path(__file__).resolve().parents[1]
CONFIG = "configs/centered.json"
CHECKS = "reports/foundation_checks.json"
LOSSES = "reports/foundation_loading_loss.csv"
N = 200
CRITICAL = 2.763779103642886  # Student t, df 199, quantile 1 - 0.05 / (2 * 8)
WORLDS = ("reserved", "pathway", "unrelated", "no_gene")
POLICIES = ("random", "coverage")
PAID = {5: 4, 10: 7, 20: 13, 40: 25, 60: 38, 80: 50, 100: 62}
SHIFTS = ((0, 0), (0.4, 0.4), (0.4, 0), (0.4, -0.4), (0.8, 0.8), (0.8, 0), (0.8, -0.8))
SHUFFLES = tuple(f"shuffle{i}" for i in range(1, 6))
RAW = ("rav", *SHUFFLES, "mean")
MODELS = ("rav", *SHUFFLES, "pca", "hallmark", "gaussian", "mean")


def check(ok, detail):
    if not ok:
        raise ValueError(f"Step 21 audit failed for {detail}")


def provenance(root):
    plan = json.loads((root / CONFIG).read_text())
    design = json.loads((root / "reports/centered_design.json").read_text())
    locks = {
        CONFIG: "fd49174e3e9f31e5cfac70e800b3df1f6f85c1bef0379d24dae434af8161fb0b",
        "docs/centered_protocol.md": "0347ff67e90356ae9585eea97569505f83b2b103d7d80b844a871fe11eb7c59d",
        CHECKS: plan["foundation_checks_sha256"],
        LOSSES: plan["foundation_loss_sha256"],
    }
    check(design["locked_files"] == locks, "declared design hashes")
    for name, digest in locks.items():
        check(hashlib.sha256((root / name).read_bytes()).hexdigest() == digest, name)
    prior = json.loads((root / CHECKS).read_text())
    check(
        design["scope"] == "synthetic_survival_only"
        and design["patient_scoring"] is design["external_scoring"] is False
        and prior["patient_scoring"] is prior["external_scoring"] is False
        and prior["patient_models_fitted"] == 0
        and not any(prior["gates"].values())
        and design["checkpoint"] == prior["checkpoint"] == "1.1.1"
        and design["matched_genes"] == prior["source"]["matched"] == 9683
        and design["max_squared_cosine_with_mean_below_1e_16"] is True,
        "simulation scope and geometry",
    )
    with (root / LOSSES).open(newline="") as stream:
        eligible = {row["axis"] for row in csv.DictReader(stream) if row["source_pass"] == "1"}
    generator, encoder = design["generator_axes"], design["encoder_axes"]
    check(
        len(generator) == 287
        and len(encoder) == 574
        and len(eligible) == 861
        and set(generator + encoder) == eligible,
        "disjoint exhaustive axis split",
    )
    hashes = design["permutation_hashes"]
    identity = hashlib.sha256(b"".join(i.to_bytes(8, "little") for i in range(9683))).hexdigest()
    check(
        len(hashes) == len(set(hashes)) == 5
        and identity not in hashes
        and all(re.fullmatch("[0-9a-f]{64}", h) for h in hashes),
        "permutation digests",
    )
    sizes = design["pathway_sizes"]
    check(len(sizes) == 2 and all(0 < n < 9683 for n in sizes), "pathway sizes")
    return plan["margins"]


def table(folder, name, keys, columns):
    """Index by typed identifiers so missing, duplicate and reordered rows are distinct."""
    path = folder / f"centered_{name}.csv"
    header = [*keys, *columns]
    records = {}
    with path.open(newline="", encoding="utf-8") as stream:
        rows = csv.reader(stream, strict=True)
        check(next(rows, None) == header, f"{path.name} header")
        for line, row in enumerate(rows, 2):
            check(len(row) == len(header), f"{path.name} line {line}")
            key = tuple(parse(row[i]) for i, parse in enumerate(keys.values()))
            check(key not in records, f"{path.name} repeated {key}")
            records[key] = row[len(keys) :]
    return records


class Record(NamedTuple):
    events: int
    constant: int
    pairs: int
    scores: dict[str, float]


def counts(folder, shift):
    keys = {"replicate": int, "world": str}
    if shift:
        keys.update(train_rho=float, test_rho=float)
        name, models, cells = "shift_counts", RAW, SHIFTS
    else:
        keys.update(policy=str, budget=int)
        name, models, cells = "counts", MODELS, product(POLICIES, PAID)
    rows = table(folder, name, keys, ["paid", "events", "constant", "pairs", *models])
    result = {}
    for i, world, cell in product(range(N), WORLDS, cells):
        key = (i, world, *cell)
        check(key in rows, f"{name} missing {key}")
        paid, events, constant, pairs, *twice = map(int, rows.pop(key))
        check(
            paid == PAID[60 if shift else cell[1]]
            and 0 <= events <= paid
            and 0 < pairs <= math.comb(256, 2)
            and all(0 <= x <= 2 * pairs for x in twice),
            f"{name} count bounds {key}",
        )
        # With distinct simulated times, at most one event has no later record.
        check(
            constant == int(events < 3) and (not constant or all(x == pairs for x in twice)),
            f"{name} constant rule {key}",
        )
        scores = {m: x / (2 * pairs) for m, x in zip(models, twice, strict=True)}
        scores["shuffle"] = fmean(scores[m] for m in SHUFFLES)
        result[key] = Record(events, constant, pairs, scores)
    check(not rows, f"unexpected {name} keys")
    return result


def pairing(curves, shifts):
    for i, world in product(range(N), WORLDS):
        # Test outcomes and random purchases are shared across expression settings.
        for policy in POLICIES:
            prev = events = 0
            for budget, paid in PAID.items():
                key = (i, world, policy, budget)
                row = curves[key]
                random = curves[i, world, "random", budget]
                base = curves[i, WORLDS[0], "random", budget]
                check(0 <= row.events - events <= paid - prev, f"nested reviews {key}")
                prev, events = paid, row.events
                check(row.pairs == curves[i, WORLDS[0], "random", 60].pairs, f"test pairs {key}")
                if policy == "random":
                    check(
                        row.events == base.events and row.scores["mean"] == base.scores["mean"],
                        f"shared random outcomes and shift {key}",
                    )
                if budget <= 20 or budget == 100:
                    check(row == random, f"shared prefix or full review {key}")
        ref = curves[i, world, "random", 60]
        for train, test in SHIFTS:
            key = (i, world, train, test)
            row = shifts[key]
            check(row[:3] == ref[:3], f"shift support {key}")
            expected = shifts[i, WORLDS[0], train, test].scores["mean"]
            check(row.scores["mean"] == expected, f"shared mean shift {key}")
            if train == 0:
                check(row.scores["mean"] == ref.scores["mean"], f"zero shift {key}")


def estimate(values):
    check(len(values) == N, "number of paired draws")
    return fmean(values), stdev(values) / math.sqrt(N)


def compare(rows, key, expected):
    check(key in rows, f"missing summary {key}")
    for raw, value in zip(rows.pop(key), expected, strict=True):
        check(math.isclose(float(raw), value, rel_tol=0, abs_tol=1e-9), (key, raw, value))


def check_curves(folder, curves):
    rows = table(
        folder,
        "curves",
        {"world": str, "policy": str, "model": str, "budget": int},
        ["paid", "mean_events", "constant_rate", "mean_c", "mc_se", "weighted_c"],
    )
    for world, policy, model in product(WORLDS, POLICIES, (*MODELS, "shuffle")):
        summary = {}
        for budget, paid in PAID.items():
            draws = [curves[i, world, policy, budget] for i in range(N)]
            events = fmean(d.events for d in draws)
            rate = fmean(d.constant for d in draws)
            avg, se = estimate([d.scores[model] for d in draws])
            summary[budget] = (paid, events, rate, avg, se)
        weighted = (summary[40][3] + 2 * summary[60][3] + summary[80][3]) / 4
        for budget, values in summary.items():
            compare(rows, (world, policy, model, budget), (*values, weighted))
    check(not rows, "extra curve points")


def check_shifts(folder, curves, shifts):
    rows = table(
        folder,
        "shifts",
        {"world": str, "train_rho": float, "test_rho": float, "model": str},
        ["mean_c", "mc_se"],
    )
    for world, (train, test) in product(WORLDS, SHIFTS):
        for model in (*RAW, "shuffle", "centered_rav", "centered_shuffle"):
            if model.startswith("centered_"):
                name = model.removeprefix("centered_")
                values = [curves[i, world, "random", 60].scores[name] for i in range(N)]
            else:
                values = [shifts[i, world, train, test].scores[model] for i in range(N)]
            compare(rows, (world, train, test, model), estimate(values))
    check(not rows, "extra shift points")


def check_contrasts(folder, curves, margins):
    rows = table(
        folder,
        "contrasts",
        {"world": str, "control": str},
        ["margin", "delta", "mc_se", "low", "high", "passed"],
    )
    qualified = []
    for world in ("reserved", "pathway"):
        decisions = []
        for control, margin in margins.items():
            key = (world, control)
            diffs = []
            for i in range(N):
                scores = curves[i, world, "random", 60].scores
                ref = (
                    curves[i, world, "random", 100].scores["rav"]
                    if control == "full"
                    else scores[control]
                )
                diffs.append(scores["rav"] - ref)
            delta, se = estimate(diffs)
            low, high = delta - CRITICAL * se, delta + CRITICAL * se
            passed = int(low > margin)
            check(key in rows and rows[key][-1] == str(passed), f"decision {key}")
            compare(rows, key, (margin, delta, se, low, high, passed))
            decisions.append(passed)
        if all(decisions):
            qualified.append(world)
    check(not rows, "extra contrasts")
    return qualified


def audit(root=ROOT):
    folder = root / "reports"
    margins = provenance(root)
    curves = counts(folder, shift=False)
    shifts = counts(folder, shift=True)
    pairing(curves, shifts)
    check_curves(folder, curves)
    check_shifts(folder, curves, shifts)
    return check_contrasts(folder, curves, margins)


if __name__ == "__main__":
    passed = audit()
    print(
        "Checked 16,800 aggregate records, 616 curve points, 280 shift points and "
        f"8 simultaneous contrasts. Settings passing all margins: {len(passed)}/2."
    )
