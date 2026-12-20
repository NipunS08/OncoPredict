"""Score the frozen OncoPredict model on a cohort held by its data custodian.

Requires only Python 3.10+ and NumPy. Reads a frozen model file, an expression table
and, optionally, an outcome table. Prints aggregate results only. Per-person scores are
written solely when --scores names a file.

Expression table: tab-separated. First header cell is any label, then sample IDs. Each
following row is a gene symbol and one value per sample. Values may be on any monotone
scale per profile (log or linear). For RNA sequencing use length-normalized values such
as TPM, not raw counts.

Outcome table: tab-separated with header sample, time, event. One baseline specimen per
person. Time runs from that specimen to first invasive oral cancer (event 1) or last
cancer-free observation (event 0).

Example:
    python frozen_score.py --model frozen_model.json --expression expr.tsv \
        --outcomes outcomes.tsv --out summary.json
"""

import argparse
import csv
import hashlib
import json
import sys

import numpy as np

SCHEMA = "oncopredict.frozen.full_review.v1"


class ScoringError(ValueError):
    pass


def require(ok, message):
    if not ok:
        raise ScoringError(message)


def checksum(model):
    body = {k: v for k, v in model.items() if k != "sha256"}
    raw = json.dumps(body, allow_nan=False, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(raw.encode("utf-8")).hexdigest()


def load_model(path):
    with open(path, encoding="utf-8") as f:
        model = json.load(f)
    require(model.get("schema") == SCHEMA, "Not a frozen OncoPredict model file")
    require(model.get("sha256") == checksum(model), "Model file was altered")
    return model


def read_expression(path):
    """Return sample IDs, sorted symbols and a samples x genes matrix. Duplicates -> median."""
    rows = {}
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader, None)
        require(header is not None and len(header) > 1, "Empty expression table")
        samples = [s.strip() for s in header[1:]]
        require(len(set(samples)) == len(samples) and all(samples), "Duplicate or blank sample")
        for line, row in enumerate(reader, 2):
            require(len(row) == len(header), f"Expression line {line} has the wrong width")
            symbol = row[0].strip()
            if not symbol:
                continue
            try:
                values = np.array([float(x) for x in row[1:]])
            except ValueError as error:
                raise ScoringError(f"Non-numeric expression on line {line}") from error
            require(np.isfinite(values).all(), f"Missing or infinite expression on line {line}")
            rows.setdefault(symbol, []).append(values)
    require(rows, "No genes in expression table")
    genes = sorted(rows)
    matrix = np.column_stack([np.median(np.vstack(rows[g]), axis=0) for g in genes])
    return samples, genes, matrix


def average_ranks(row):
    order = np.argsort(row, kind="stable")
    sorted_row = row[order]
    ranks = np.empty(len(row))
    start = 0
    for end in np.r_[np.flatnonzero(np.diff(sorted_row)) + 1, len(row)]:
        ranks[order[start:end]] = (start + end - 1) / 2
        start = end
    return ranks


def features(genes, matrix, model):
    """Rank within each profile over the shared universe, then average each gene set."""
    universe = set(model["universe"])
    keep = [j for j, g in enumerate(genes) if g in universe]
    fraction = len(keep) / len(universe)
    require(
        fraction >= model["minimum_universe_fraction"],
        f"Only {fraction:.1%} of the source gene universe is present",
    )
    names = [genes[j] for j in keep]
    x = matrix[:, keep]
    require(len(names) > 1, "Need a gene universe")
    ranks = np.vstack([average_ranks(r) for r in x]) / (len(names) - 1) - 0.5
    position = {g: j for j, g in enumerate(names)}
    columns, coverage = [], {}
    for name in model["gene_set_order"]:
        members = model["gene_sets"][name]
        present = [position[g] for g in members if g in position]
        share = len(present) / len(members)
        coverage[name] = {"present": len(present), "frozen": len(members)}
        require(
            len(present) >= model["minimum_set_genes"] and share >= model["minimum_set_fraction"],
            f"{name}: {len(present)} of {len(members)} frozen genes present",
        )
        columns.append(ranks[:, present].mean(axis=1))
    stats = {"universe_present": len(names), "universe_frozen": len(universe), "sets": coverage}
    return np.column_stack(columns), stats


def score(f, model):
    return f @ np.asarray(model["weights"], dtype=float)


def read_outcomes(path, samples):
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        require(
            reader.fieldnames and {"sample", "time", "event"} <= set(reader.fieldnames),
            "Outcome table needs columns sample, time, event",
        )
        found = {}
        for line, row in enumerate(reader, 2):
            key = row["sample"].strip()
            require(key not in found, f"Repeated outcome for {key}")
            try:
                t = float(row["time"])
            except ValueError as error:
                raise ScoringError(f"Invalid time on outcome line {line}") from error
            require(np.isfinite(t) and t > 0, f"Nonpositive or missing time on line {line}")
            require(row["event"].strip() in {"0", "1"}, f"Event must be 0 or 1 on line {line}")
            found[key] = (t, row["event"].strip() == "1")
    require(set(found) == set(samples), "Outcome and expression samples do not match exactly")
    time = np.array([found[s][0] for s in samples])
    event = np.array([found[s][1] for s in samples])
    return time, event


def concordance_counts(time, event, risk):
    """Twice the concordant pairs (ties count half) and the number of comparable pairs."""
    i, j = np.nonzero(event[:, None] & (time[:, None] < time[None, :]))
    delta = risk[i] - risk[j]
    return int(2 * (delta > 0).sum() + (delta == 0).sum()), len(i)


def bootstrap(time, event, risk, draws, seed):
    rng = np.random.default_rng(seed)
    n = len(time)
    values = []
    for _ in range(draws):
        ix = rng.integers(0, n, n)
        twice, pairs = concordance_counts(time[ix], event[ix], risk[ix])
        if pairs:
            values.append(twice / (2 * pairs))
    require(len(values) >= 0.99 * draws, "Too many bootstrap draws without comparable pairs")
    return [float(np.percentile(values, 2.5)), float(np.percentile(values, 97.5))], len(values)


def summarize(model, samples, genes, matrix, time=None, event=None):
    f, stats = features(genes, matrix, model)
    risk = score(f, model)
    result = {
        "model_sha256": model["sha256"],
        "participants": len(samples),
        "coverage": stats,
        "outcomes_supplied": time is not None,
    }
    if time is None:
        return result, risk
    twice, pairs = concordance_counts(time, event, risk)
    require(pairs > 0, "No comparable pairs")
    events = int(event.sum())
    result.update(
        events=events,
        comparable_pairs=pairs,
        concordant_pairs_times_two=twice,
        concordance=twice / (2 * pairs),
        meets_minimum_events=events >= model["minimum_events"],
    )
    interval, used = bootstrap(time, event, risk, model["bootstrap_draws"], model["bootstrap_seed"])
    result.update(bootstrap_95=interval, bootstrap_draws_used=used)
    if not result["meets_minimum_events"]:
        result["note"] = "Fewer events than the prespecified minimum. Report descriptively only."
    return result, risk


def main(argv=None):
    cli = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    cli.add_argument("--model", required=True)
    cli.add_argument("--expression", required=True)
    cli.add_argument("--outcomes")
    cli.add_argument("--out", help="write the aggregate summary here instead of stdout")
    cli.add_argument("--scores", help="optional file for per-person scores, kept by you")
    args = cli.parse_args(argv)
    model = load_model(args.model)
    samples, genes, matrix = read_expression(args.expression)
    time = event = None
    if args.outcomes:
        time, event = read_outcomes(args.outcomes, samples)
    result, risk = summarize(model, samples, genes, matrix, time, event)
    text = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.out:
        with open(args.out, "w", encoding="utf-8") as f:
            f.write(text)
    else:
        sys.stdout.write(text)
    if args.scores:
        with open(args.scores, "w", newline="", encoding="utf-8") as f:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow(["sample", "frozen_score"])
            writer.writerows((s, f"{r:.10f}") for s, r in zip(samples, risk, strict=True))


if __name__ == "__main__":
    try:
        main()
    except ScoringError as error:
        sys.exit(f"Stopped: {error}")
