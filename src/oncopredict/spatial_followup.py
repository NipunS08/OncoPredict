"""Read only pinned H5AD ranges for GSE351967. Never interpret group codes as survival data."""

import argparse
import csv
import io
import json
from bisect import bisect_right
from collections import Counter

import numpy as np

from .cohort import SETS, map_genes, read_matrix, require, sources
from .followup import DATA, OUT, RANGES, checked_file, digest, private_table

URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE351nnn/GSE351967/suppl/GSE351967_{}_cohort_pub.h5ad"
)


class RangeFile(io.RawIOBase):
    """Present a virtual file backed by the verified metadata bytes only."""

    def __init__(self, size, blocks):
        super().__init__()
        self.length = size
        self.start = sorted(blocks)
        self.position = 0
        self.blocks = blocks

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.position

    def seek(self, offset, whence=0):
        pos = (0, self.position, self.length)[whence] + offset
        require(0 <= pos <= self.length, "Out of range")
        self.position = pos
        return pos

    def readinto(self, buffer):
        n = min(len(buffer), self.length - self.position)
        offset = 0
        while offset < n:
            i = bisect_right(self.start, self.position) - 1
            require(i >= 0, "Unverified offset")
            key = self.start[i]
            lo = self.position - key
            part = self.blocks[key][lo : lo + n - offset]
            require(part, "Unverified metadata range requested")
            buffer[offset : offset + len(part)] = part
            offset += len(part)
            self.position += len(part)
        return offset


def metadata_ranges(cohort, fetch):
    blocks = {}
    sizes = set()
    with RANGES.open() as f:
        for item in csv.DictReader(f, delimiter="\t"):
            if item["cohort"] != cohort:
                continue
            lo, n, size = (int(item[k]) for k in ("start", "length", "size"))
            require(
                0 <= lo < lo + n <= size and n <= 2097152 and lo not in blocks, "Bad byte range"
            )
            p = DATA / cohort / f"{lo}.bin"
            checked_file(p, item["sha256"], URL.format(cohort), fetch, (lo, n, size))
            blocks[lo] = p.read_bytes()
            require(len(blocks[lo]) == n, "Wrong range size")
            sizes.add(size)
    require(len(sizes) == 1 and 0 in blocks, "Invalid H5AD size")
    return RangeFile(sizes.pop(), blocks)


def extract(cohort, fetch):
    import h5py

    remote = metadata_ranges(cohort, fetch)
    with h5py.File(remote, "r") as file:
        features = file["var/_index/values"].asstr()[:]
        obs = file["obs"]
        ids = obs["patient_id"][:]
        times = obs["years_until_event_update"][:]

        def categorical(key):
            values = obs[key + "/categories"].asstr()[:]
            codes = obs[key + "/codes"][:]
            require(codes.min() >= -1 and codes.max() < len(values), "Bad categorical codes")
            return values, codes

        groups, g = categorical("P_LP_NP")
        roles, z = categorical("first_last_dys_cancer")
    require(len(set(features)) == len(features), "Duplicate panel entries")
    require(g.min() >= 0, "Unknown donor group")
    return set(features), ids, times, groups, g, roles, z


def aggregate(cohort, ids, times, groups, g, roles, z):
    require(len(ids) == len(times) == len(g) == len(z), "Cell metadata not aligned")
    (first,) = np.flatnonzero(roles == "first_dys")
    # Exclude rows with missing role, later biopsies and cancers, even if an earlier role is absent.
    missing = Counter()
    rows = []
    for donor in np.unique(ids):
        mask = ids == donor
        levels = np.unique(g[mask])
        require(len(levels) == 1 and levels[0] >= 0, "Unresolved donor group")
        raw_group = str(groups[levels[0]])
        index = mask & (z == first)
        if not index.any():
            missing[raw_group] += 1
            continue
        time = np.unique(times[index])
        require(
            len(time) == 1 and np.isfinite(time[0]) and time[0] > 0,
            "Ambiguous first dysplasia time",
        )
        # Keep the release-native fields. No conversion to (duration, event) is justified yet.
        rows.append(
            {
                "release": cohort,
                "review_key": digest(f"{cohort}|{donor}".encode())[:16],
                "P_LP_NP": raw_group,
                "years_until_event_update": float(time[0]),
                "first_dys_cells": int(index.sum()),
                "survival_eligible": False,
            }
        )
    return sorted(rows, key=lambda item: item["review_key"]), dict(missing)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    src = sources()
    _, probes, x = read_matrix(src["GSE26549_series_matrix.txt.gz"])
    source = set(map_genes(src["GPL6244.annot.gz"], probes, x[:1])[0])
    with src["h.all.v2025.1.Hs.symbols.gmt"].open() as f:
        ref = {name: set(g) for name, _, *g in csv.reader(f, delimiter="\t") if name in SETS}
    people = {}
    all_rows = []
    results = {"fields": list(SETS), "range_manifest_sha256": digest(RANGES.read_bytes())}
    for release in ("discovery", "validation"):
        features, ids, *observed = extract(release, args.fetch)
        rows, missing = aggregate(release, ids, *observed)
        people[release] = set(ids)
        all_rows.extend(rows)
        results[release] = {
            "cell_records": len(ids),
            "patient_keys": len(people[release]),
            "patients_with_first_dys": len(rows),
            "first_dys_groups": dict(Counter(r["P_LP_NP"] for r in rows)),
            "no_first_dys": missing,
            "features": len(features),
            "panel_overlap": [len(features & ref[k]) for k in SETS],
            "shared_with_source": [len(features & source & ref[k]) for k in SETS],
        }
    results["overlapping_numeric_keys"] = len(people["discovery"] & people["validation"])
    results["verified_survival_labels"] = 0
    private_table("spatial_fields_unadjudicated.csv", all_rows)
    (OUT / "spatial.json").write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
    print(len(all_rows), "first-dysplasia records isolated for review. Survival coding withheld.")


if __name__ == "__main__":
    main()
