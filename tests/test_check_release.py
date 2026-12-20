"""The release gate must catch private files, leaks in text and leaks left in git history."""

import importlib.util
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("check_release", ROOT / "scripts/check_release.py")
release = importlib.util.module_from_spec(spec)
spec.loader.exec_module(release)


def git(root, *args):
    subprocess.run(["git", "-C", str(root), *args], check=True, capture_output=True)


def repo(tmp_path, files):
    git(tmp_path, "init", "-q", "-b", "main")
    git(tmp_path, "config", "user.name", "Test")
    git(tmp_path, "config", "user.email", "test@example.org")
    for name, text in files.items():
        (tmp_path / name).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / name).write_text(text)
    git(tmp_path, "add", "-A")
    git(tmp_path, "commit", "-q", "-m", "fixture")
    return tmp_path


CLEAN = {
    "README.md": "A study.\n",
    "CITATION.cff": "authors:\n  - name: Real Person\n",
    "docs/data_statement.md": "Data.\n",
    "docs/release_checklist.md": "Checklist.\n",
    "LICENSE": "MIT\n",
    "runs/pretraining/results.csv": "synthetic\n",
}


def run(monkeypatch, root, *argv):
    monkeypatch.setattr(release, "ROOT", root)
    return release.main(list(argv))


def test_clean_release_passes(tmp_path, monkeypatch, capsys):
    root = repo(tmp_path, CLEAN)
    assert run(monkeypatch, root, "--release") == 0
    assert "0 privacy problems, 0 owner decisions pending" in capsys.readouterr().out


@pytest.mark.parametrize(
    ("name", "text", "label"),
    [
        ("runs/ordering/source.json", "{}", "private location"),
        ("runs/primary.json", "{}", "outside the synthetic allowlist"),
        ("data/raw/matrix.txt", "x", "private location"),
        (".env", "X=1", "credential-like file name"),
        ("notes.md", "see /Users/someone/project", "home-directory path"),
        ("notes.md", "sample GSM123456 scored", "GEO sample identifier"),
        ("notes.md", "contact person@university.edu", "email address"),
    ],
)
def test_privacy_problem_fails(tmp_path, monkeypatch, capsys, name, text, label):
    root = repo(tmp_path, {**CLEAN, name: text})
    assert run(monkeypatch, root) == 1
    assert label in capsys.readouterr().err


def test_file_removed_but_left_in_history_fails(tmp_path, monkeypatch, capsys):
    root = repo(tmp_path, {**CLEAN, "runs/ordering/source.json": "{}"})
    git(root, "rm", "-q", "runs/ordering/source.json")
    git(root, "commit", "-q", "-m", "remove")
    assert run(monkeypatch, root) == 1
    assert "runs/ordering/source.json (history)" in capsys.readouterr().err


def test_open_owner_decisions_fail_only_with_release(tmp_path, monkeypatch, capsys):
    files = {k: v for k, v in CLEAN.items() if k != "LICENSE"}
    files["CITATION.cff"] = 'authors:\n  - name: "[Authors to be added]"\n'
    root = repo(tmp_path, files)
    assert run(monkeypatch, root) == 0
    assert run(monkeypatch, root, "--release") == 1
    out = capsys.readouterr().out
    assert "No LICENSE file" in out and "author details are placeholders" in out
