"""Read the pinned R objects as data and check projection before any outcome replay."""

import csv
import gzip
import io
import json
from dataclasses import dataclass
from importlib.metadata import version

import numpy as np

from . import cohort
from . import foundation_metadata as screen
from .budget import FROZEN
from .budget import PLAN as BUDGET_PLAN
from .cohort import ROOT, require
from .comparators import project
from .foundation_sources import DATA, PINNED, PLAN, provenance
from .shared_genes import Reference
from .survival import standardize

REPORTS = ROOT / "reports"


def attrs(obj):
    fields = {}
    pair = obj.attributes
    while pair and pair.tag is not None:
        tag = pair.tag
        while tag.referenced_object:
            tag = tag.referenced_object
        key = tag.value.value.decode()
        require(key not in fields, "Duplicate R attribute")
        fields[key], pair = pair.value
    return fields


def strings(obj):
    return tuple(item.value.decode() for item in obj.value)


def assay(obj, kind):
    fields = attrs(obj)
    genes = strings(fields["NAMES"])
    entries = attrs(attrs(fields["assays"])["data"])["listData"]
    require(strings(attrs(entries)["names"]) == (kind,), "Unexpected assay name")
    raw = entries.value[0]
    shape = tuple(attrs(raw)["dim"].value)
    weights = raw.value.reshape(shape, order="F")
    require(len(genes) == len(set(genes)) == len(weights) and all(genes), "Ambiguous gene names")
    require(np.isfinite(weights).all(), "Incomplete assay")
    if kind == "RAVindex":
        require(
            strings(fields["class"]) == ("PCAGenomicSignatures",)
            and strings(attrs(raw)["dimnames"].value[0]) == genes,
            "Inconsistent loading rows",
        )
        axes = strings(attrs(fields["colData"])["rownames"])
        require(len(axes) == len(set(axes)) == shape[1], "Ambiguous axes")
        return genes, weights, axes
    return genes, weights.T


def read_checkpoint():
    # The pinned parser normally decompresses a complete file into several byte buffers.
    # Feed its XDR reader a sequential gzip stream to avoid redundant half-GB copies.
    from rdata.parser import DEFAULT_ALTREP_MAP
    from rdata.parser._xdr import ParserXDR

    with gzip.open(DATA / PLAN["checkpoint"]) as stream:
        require(stream.read(2) == b"X\n", "Expected XDR")
        reader = ParserXDR(
            memoryview(b""), expand_altrep=True, altrep_constructor_dict=DEFAULT_ALTREP_MAP
        )
        reader.file = stream
        obj = reader.parse_all().object
        reader.check_complete()
    fields = attrs(obj)
    metadata = fields["metadata"]
    md = dict(zip(strings(attrs(metadata)["names"]), metadata.value, strict=True))
    require(
        strings(md["version"]) == (PLAN["version"],)
        and strings(md["geneSets"]) == ("MSigDB C2 version 7.1",),
        "Wrong model release",
    )
    studies = strings(attrs(fields["trainingData"])["rownames"])
    require(
        len(studies) == 536 and set(studies) == set(screen.training(screen.TABLE)),
        "Pretraining study mismatch",
    )
    genes, weights, axes = assay(obj, "RAVindex")
    require(
        weights.shape == (PLAN["genes"], PLAN["axes"])
        and axes == tuple(f"RAV{i + 1}" for i in range(len(axes))),
        "Unexpected checkpoint dimensions or axis order",
    )
    return genes, weights, axes


def align(observed, model):
    """Exact symbol matching, preserving model order on both sides."""
    table = {g: i for i, g in enumerate(observed)}
    require(len(table) == len(observed) and len(set(model)) == len(model), "Duplicate symbol")
    both = [(table[g], j) for j, g in enumerate(model) if g in table]
    require(len(both) > 0, "No measured model genes")
    return np.array(both, dtype=int).T


def example_scores(x, weights):
    """Recreate calculateScore for a complete standalone example only."""
    centered = x - x.mean(axis=0)
    raw = centered @ weights
    sd = raw.std(axis=0, ddof=1)
    norm = np.linalg.norm(weights, axis=0)
    require(np.all(sd > PLAN["min_sd"]) and np.all(norm > 0), "Constant example axis")
    return raw / sd, centered @ (weights / norm)


def fixture(source):
    from rdata.parser import parse_file

    mini = parse_file(DATA / "miniRAVmodel.RData").object.value[0]
    tcga = parse_file(DATA / "miniTCGA.rda").object.value[0].value[0]
    genes, weights, axes = assay(mini, "RAVindex")
    seen, profiles = assay(tcga, "exprs")
    require(profiles.shape == (8, 12009) and weights.shape == (13934, 20), "Wrong examples")
    i, j = align(seen, genes)
    default, alternate = example_scores(profiles[:, i], weights[j])
    first = [round(float(a[0, 0]), 4) for a in (default, alternate)]
    require(first == [-0.7251, -30.822], f"Package unit test mismatch {first}")
    common = set(source)
    keep = np.array([genes[k] in common for k in j])
    masked, _ = example_scores(profiles[:, i[keep]], weights[j[keep]])
    rmse = np.sqrt(np.mean((masked - default) ** 2, axis=0))
    checks = {
        "upstream_default": first[0],
        "upstream_alternate": first[1],
        "original_genes": len(i),
        "source_masked_genes": int(keep.sum()),
        "median_masked_rmse": round(float(np.median(rmse)), 9),
        "max_masked_rmse": round(float(rmse.max()), 9),
        "axis_rmse": {a: round(float(v), 9) for a, v in zip(axes, rmse)},
    }
    require(np.median(rmse) <= PLAN["max_median_masked_rmse"], f"Mask distortion {checks}")
    return genes, weights, axes, checks


def platform_symbols():
    """Read the probe ID column only. Do not materialize outcomes or expression."""
    paths = cohort.sources()
    probes = []
    with gzip.open(paths["GSE26549_series_matrix.txt.gz"], "rb") as f:
        for line in f:
            if line.startswith(b"!series_matrix_table_begin"):
                break
        require(next(f).split(b"\t")[0].strip(b'"') == b"ID_REF", "Missing probe header")
        for line in f:
            if line.startswith(b"!series_matrix_table_end"):
                break
            probes.append(int(line.partition(b"\t")[0]))
    require(len(probes) == len(set(probes)) == 29096, "Probe list changed")
    genes, _, _ = cohort.map_genes(paths["GPL6244.annot.gz"], probes, np.empty((0, len(probes))))
    shared = Reference.decode(FROZEN.read_text(), BUDGET_PLAN["reference_sha256"]).genes
    require(
        len(genes) == 19036 and len(shared) == 11879 and set(shared) <= set(genes),
        "Source alignment changed",
    )
    return genes, shared


def coverage(observed, model, weights):
    left, right = align(observed, model)
    full = np.einsum("ij,ij->j", weights, weights)
    require(np.all(full > 0), "Empty loading column")
    available = np.zeros(len(model), dtype=float)
    available[right] = 1
    retained = np.einsum("ij,ij,i->j", weights, weights, available) / full
    require(np.all((0 <= retained) & (retained <= 1 + 1e-10)), "Invalid loading fraction")
    loss = 1 - np.minimum(retained, 1)
    keep = retained >= PLAN["min_axis_energy"]
    stats = {
        "assayed": len(observed),
        "matched": len(right),
        "fraction": round(len(right) / len(model), 9),
        "axes_pass": int(keep.sum()),
        "missing_energy_quantiles": dict(
            zip(
                ("min", "q25", "median", "q75", "max"),
                np.quantile(loss, [0, 0.25, 0.5, 0.75, 1]).round(9).tolist(),
                strict=True,
            )
        ),
    }
    return left, right, loss, keep, stats


def scaled_axes(train, test):
    center = train.mean(axis=0)
    sd = train.std(axis=0, ddof=1)
    keep = sd > PLAN["min_sd"]
    require(np.all(np.isfinite(sd)) and keep.sum() >= 2, "Too few finite variable axes")
    return tuple((a[:, keep] - center[keep]) / sd[keep] for a in (train, test))


def compress(train, test, kind):
    if kind in ("shuffled", "rav"):
        train, test = scaled_axes(train, test)
    if kind in ("shuffled", "rav", "pca"):
        train, test = project(train, test)
    require(train.shape[1] == test.shape[1] == 2, "Expected two features")
    return standardize(train, test)


def projection_checks(x, w, raw):
    """A deterministic partition independent of outcomes for verification only."""
    n = 41
    center = x[:n].mean(axis=0)
    direct = (x - center) @ w
    direct /= direct[:n].std(axis=0, ddof=1)
    equivalent = np.vstack(scaled_axes(raw[:n], raw[n:]))
    error = float(np.max(np.abs(direct - equivalent)))
    require(error <= PLAN["max_numerical_error"], "Projection reconstruction failed")
    train, test = compress(raw[:n], raw[n:], "rav")
    changed = x[n:].copy()
    changed[0] += np.linspace(-10, 10, changed.shape[1])
    train2, test2 = compress(raw[:n], changed @ w, "rav")
    delta = max(abs(train - train2).max(), abs(test[1:] - test2[1:]).max())
    require(
        delta <= PLAN["max_numerical_error"] and np.linalg.norm(test[0] - test2[0]) > 1e-6,
        "Unexpected held-out dependence or ineffective perturbation",
    )
    return {"direct_error_below_1e_8": True, "held_out_invariance": True}


@dataclass
class Design:
    symbols: list
    indices: np.ndarray
    weights: np.ndarray
    checks: dict
    losses: str


def prepare():
    checks = provenance()
    require(version("rdata") == "1.0.0", "Use make foundation-env for the pinned R data parser")
    observed, shared = platform_symbols()
    mini_genes, mini_weights, mini_axes, check = fixture(observed)
    checks["example"] = check
    genes, weights, axes = read_checkpoint()
    require(
        mini_genes == genes
        and np.allclose(
            weights[:, [axes.index(a) for a in mini_axes]],
            mini_weights,
            rtol=0,
            atol=PLAN["max_numerical_error"],
        ),
        "Miniature and release loadings differ",
    )
    left, right, loss, keep, stats = coverage(observed, genes, weights)
    _, _, common_loss, common_keep, common_stats = coverage(shared, genes, weights)
    checks["gates"] = {
        "gene_coverage": bool(len(right) / len(genes) >= PLAN["min_model_gene_fraction"]),
        "axis_coverage": bool(keep.mean() >= PLAN["min_axis_fraction"]),
    }
    checks["patient_scoring"] = False
    checks["patient_models_fitted"] = 0
    require(not all(checks["gates"].values()), "Unexpected eligibility. Review the fallback.")
    checks.update(
        checkpoint=PLAN["version"],
        training_ids_matched=536,
        model_genes=len(genes),
        model_axes=len(axes),
        example_columns_matched=len(mini_axes),
        source=stats,
        common_symbols_only=common_stats,
        design_hashes={str(k.relative_to(ROOT)): v for k, v in PINNED.items()},
    )
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(["axis", "source_missing", "common_missing", "source_pass", "common_pass"])
    for a, s, c, ok, other in zip(axes, loss, common_loss, keep, common_keep, strict=True):
        writer.writerow([a, f"{s:.10f}", f"{c:.10f}", int(ok), int(other)])
    w = weights[np.ix_(right, keep)]
    del weights
    # The original platform fails coverage. Exercise the transformation on noise only.
    noise = np.random.default_rng(206200).normal(size=(62, len(left)))
    checks.update(projection_checks(noise, w, noise @ w))
    return Design(observed, left, w, checks, out.getvalue())


if __name__ == "__main__":
    print(json.dumps(prepare().checks, indent=2))
