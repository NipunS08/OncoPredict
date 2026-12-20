"""Distribution and isolation checks for generated profiles and survival outcomes."""

import hashlib
import json
from zipfile import ZipFile

import numpy as np
import pytest

from oncopredict.synthetic import SEED, SPLITS, WORLDS, build, generate, load_split


def test_splits_have_distinct_profiles_and_valid_observations():
    assert SPLITS == {
        "source_train": 10_000,
        "source_valid": 1_000,
        "target_train": 62,
        "target_test": 2_000,
    }
    assert set(WORLDS) == {"linear", "nonlinear", "null"}
    profiles = []
    for split, n in SPLITS.items():
        x, labels = generate(split)
        assert x.shape == (n, 64) and x.dtype.kind == "f" and np.isfinite(x).all()
        profiles.append(x)
        assert set(labels) == set(WORLDS)
        for time, event in labels.values():
            assert time.shape == event.shape == (n,)
            assert np.isfinite(time).all() and (time > 0).all()
            assert event.dtype == np.bool_ and 0 < event.sum() < n
    assert len(np.unique(np.vstack(profiles), axis=0)) == sum(SPLITS.values())


def test_seed_controls_features_and_follow_up():
    x, labels = generate("target_train")
    other, changed = generate("target_train", seed=SEED + 1)
    replay, repeated = generate("target_train", seed=SEED)
    np.testing.assert_array_equal(x, replay)
    assert not np.array_equal(x, other)
    for world in WORLDS:
        for j in range(2):
            np.testing.assert_array_equal(labels[world][j], repeated[world][j])
            assert not np.array_equal(labels[world][j], changed[world][j])
    with pytest.raises(ValueError):
        generate("unknown_split")


def test_source_blocks_and_outcome_signals():
    # Check the generator's assumptions on the large source training split alone.
    x, labels = generate("source_train")
    i, j = np.triu_indices(64, 1)
    corr = np.corrcoef(x, rowvar=False)[i, j]
    same_block = i // 8 == j // 8
    assert corr[same_block].min() > 0.2
    assert np.abs(corr[~same_block]).max() < 0.07

    first = x[:, :8].mean(axis=1)
    for world, (time, event) in labels.items():
        duration, observed = np.corrcoef([first, np.log(time), event])[0, 1:]
        if world == "null":
            assert max(abs(duration), abs(observed)) < 0.05
        else:
            assert duration < -0.05 and observed > 0.05
    # Only the nonlinear task should carry this interaction.
    pair = x[:, 16:24].mean(axis=1) * x[:, 24:32].mean(axis=1)
    for world, (_, event) in labels.items():
        corr = np.corrcoef(pair, event)[0, 1]
        assert corr > 0.05 if world == "nonlinear" else abs(corr) < 0.05


def test_portable_files_and_reader(tmp_path, monkeypatch):
    for key in SPLITS:
        monkeypatch.setitem(SPLITS, key, 31)
    folder, archive = build(output=tmp_path)
    build(output=tmp_path, verify=True)
    with ZipFile(archive) as bundle:
        assert set(bundle.namelist()) == {"manifest.json", "README.md"} | {
            f"{key}/{name}.csv" for key in SPLITS for name in ("features", *WORLDS)
        }
    # The training loader should work in the absence of any evaluation outcomes.
    (folder / "target_test/null.csv").rename(folder / "unused.csv")
    features, outcomes = generate("target_train")
    for world in WORLDS:
        x, t, d = load_split("target_train", world, folder=folder)
        np.testing.assert_array_equal(x, features.round(7))
        np.testing.assert_array_equal(t, outcomes[world][0])
        np.testing.assert_array_equal(d, outcomes[world][1])
    with pytest.raises(ValueError, match="Unknown synthetic"):
        load_split("target_train", "features", folder=folder)


def test_wrong_profile_and_digest_fail_closed(tmp_path, monkeypatch):
    for key in SPLITS:
        monkeypatch.setitem(SPLITS, key, 20)
    folder, _ = build(seed=15, output=tmp_path)
    outcome = "target_train/nonlinear.csv"
    path = folder / outcome
    lines = path.read_bytes().splitlines(keepends=True)
    lines[1], lines[2] = lines[2], lines[1]
    path.write_bytes(b"".join(lines))
    with pytest.raises(ValueError, match="Changed synthetic file"):
        load_split("target_train", "nonlinear", folder=folder)
    with pytest.raises(ValueError, match="replay failed"):
        build(seed=15, output=tmp_path, verify=True)
    manifest = folder / "manifest.json"
    content = json.loads(manifest.read_text())
    content["sha256"][outcome] = hashlib.sha256(path.read_bytes()).hexdigest()
    manifest.write_text(json.dumps(content))
    with pytest.raises(ValueError, match="Misaligned"):
        load_split("target_train", "nonlinear", folder=folder)
