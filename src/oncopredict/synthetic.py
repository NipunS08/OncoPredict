"""Make fictional, correlated profiles for small-sample survival experiments.

All quantities are invented for the experiment. No clinical or assay data enter
the generator. The output includes no hidden event time or latent coefficients.
"""

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data/synthetic"
SEED = 931701
SPLITS = {"source_train": 10_000, "source_valid": 1_000, "target_train": 62, "target_test": 2_000}
WORLDS = ("linear", "nonlinear", "null")
FEATURES = [f"sim_{i:02d}" for i in range(1, 65)]


def generate(split, seed=SEED):
    """Return features and three alternative outcomes for exactly the same profiles."""
    if split not in SPLITS:
        raise ValueError("Unknown synthetic split")
    if type(seed) is not int or not 0 <= seed < 2**32:
        raise ValueError("Seed must be an unsigned 32-bit integer")
    n = SPLITS[split]
    index = list(SPLITS).index(split)

    def stream(k):
        return np.random.default_rng([seed, index, k])

    latent = stream(0).normal(size=(n, 8))
    noise = stream(1).normal(size=(n, 64))
    target = split.startswith("target_")
    loading = 0.7 if target else 0.8
    x = loading * np.repeat(latent, 8, axis=1) + np.sqrt(1 - loading**2) * noise
    a, b, c, d = latent[:, :4].T
    linear = 0.7 * a - 0.4 * b
    # An interaction is useful in one world only. Its strength changes by domain.
    nonlinear = linear + (0.8 if target else 1.0) * np.tanh(c) * np.tanh(d)
    labels = {}
    for j, (world, eta) in enumerate(zip(WORLDS, (linear, nonlinear, np.zeros(n)), strict=True)):
        event_time = stream(2 + 2 * j).exponential(size=n) * np.exp(-eta)
        censor_time = stream(3 + 2 * j).exponential(scale=0.45, size=n)
        labels[world] = np.minimum(event_time, censor_time), event_time <= censor_time
    return x, labels


def _ids(split, seed):
    return [f"SYN-{seed}-{split}-{i:05d}" for i in range(1, SPLITS[split] + 1)]


def _csv(header, rows):
    buf = io.StringIO()
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(["synthetic_id", *header])
    writer.writerows(rows)
    return buf.getvalue().encode("ascii")


def _files(seed):
    """The same 64 features are reused across worlds, never across splits."""
    files = {}
    for split in SPLITS:
        x, labels = generate(split, seed)
        ids = _ids(split, seed)
        files[f"{split}/features.csv"] = _csv(
            FEATURES,
            ([key, *map(str, row)] for key, row in zip(ids, x.round(7).tolist(), strict=True)),
        )
        for world, (time, event) in labels.items():
            files[f"{split}/{world}.csv"] = _csv(
                ["observed_time", "event"],
                ((key, float(t), int(e)) for key, t, e in zip(ids, time, event, strict=True)),
            )
    manifest = {
        "version": 1,
        "seed": seed,
        "real_participants": 0,
        "description": "Entirely synthetic. Arbitrary time units. Each split has three alternative outcomes per profile.",
        "features": FEATURES,
        "splits": SPLITS,
        "worlds": WORLDS,
        "sha256": {k: hashlib.sha256(v).hexdigest() for k, v in files.items()},
    }
    files["manifest.json"] = (json.dumps(manifest, indent=2, sort_keys=True) + "\n").encode()
    return files


def load_split(split, world, *, folder=None):
    """Load just one split and one outcome. IDs and time are excluded from X."""
    if split not in SPLITS or world not in WORLDS:
        raise ValueError("Unknown synthetic split or outcome")
    folder = Path(folder) if folder is not None else OUT / "v1"
    manifest = json.loads((folder / "manifest.json").read_text())
    ids = _ids(split, manifest["seed"])

    def read(name, columns):
        key = f"{split}/{name}.csv"
        raw = (folder / key).read_bytes()
        if hashlib.sha256(raw).hexdigest() != manifest["sha256"][key]:
            raise ValueError(f"Changed synthetic file {key}")
        reader = csv.reader(io.StringIO(raw.decode("ascii")))
        if next(reader, None) != ["synthetic_id", *columns]:
            raise ValueError(f"Unexpected columns in {key}")
        rows = []
        for expected, row in zip(ids, reader, strict=True):
            if len(row) != 1 + len(columns) or row[0] != expected:
                raise ValueError(f"Misaligned synthetic profiles in {key}")
            rows.append(row[1:])
        values = np.array(rows, dtype=float)
        if not np.isfinite(values).all():
            raise ValueError("Nonfinite synthetic data")
        return values

    x = read("features", FEATURES)
    time, event = read(world, ["observed_time", "event"]).T
    if (time <= 0).any() or not np.isin(event, [0, 1]).all():
        raise ValueError("Invalid follow-up")
    return x, time, event.astype(bool)


def build(*, seed=SEED, verify=False, output=OUT):
    """Export one versioned, reproducible set. Refuse to replace unexpected bytes."""
    folder = Path(output) / ("v1" if seed == SEED else f"v1-seed-{seed}")
    archive = folder.with_suffix(".zip")
    files = _files(seed)
    files["README.md"] = (ROOT / "docs/synthetic.md").read_bytes()
    if not verify:
        folder.mkdir(parents=True, exist_ok=True)
        for key, raw in files.items():
            path = folder / key
            path.parent.mkdir(exist_ok=True)
            if path.exists():
                if path.read_bytes() != raw:
                    raise ValueError(f"Existing file differs from generated data at {path}")
            else:
                path.write_bytes(raw)
        if not archive.exists():
            with ZipFile(archive, "x") as bundle:
                for key, raw in files.items():
                    bundle.writestr(ZipInfo(key), raw, compress_type=ZIP_DEFLATED)
    with ZipFile(archive) as bundle:
        if sorted(bundle.namelist()) != sorted(files):
            raise ValueError("Unexpected synthetic archive contents")
        for key, raw in files.items():
            if (folder / key).read_bytes() != raw or bundle.read(key) != raw:
                raise ValueError(f"Synthetic replay failed for {key}")
    return folder, archive


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=SEED)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    directory, zip_path = build(seed=args.seed, verify=args.verify)
    print(
        f"Verified {sum(SPLITS.values()):,} synthetic profiles, {len(FEATURES)} features and {len(WORLDS)} alternative survival outcomes."
    )
    print(directory)
    print(zip_path)
