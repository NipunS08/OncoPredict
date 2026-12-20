"""The claims check must catch a changed number and skip absent local ledgers."""

import importlib.util
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("check_claims", ROOT / "scripts/check_claims.py")
claims = importlib.util.module_from_spec(spec)
spec.loader.exec_module(claims)

NEEDED = (
    "README.md",
    "reports/SUMMARY.md",
    "docs/status.md",
    "manuscript/manuscript.md",
    "reports/frozen_model.json",
    "runs/ordering/summary.json",
    *(
        f"reports/{n}_contrasts.csv"
        for n in ("blend", "ranking", "hybrid", "foundation", "centered")
    ),
    "reports/decomposition_decomposition.csv",
    "reports/ranking_curves.csv",
    "reports/hybrid_curves.csv",
    "reports/foundation_checks.json",
    "reports/centered_curves.csv",
    "reports/frozen_precision.csv",
)


def copy(tmp_path):
    for name in NEEDED:
        (tmp_path / name).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(ROOT / name, tmp_path / name)
    return tmp_path


def test_signed_format_uses_typographic_minus():
    assert claims.s(-0.02367, 4) == "−0.0237"
    assert claims.s(0.0, 4) == "+0.0000"


def test_committed_documents_pass_and_local_ledgers_skip(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(claims, "ROOT", copy(tmp_path))
    assert claims.main() == 0
    out = capsys.readouterr().out
    assert "0 mismatches" in out and "6 skipped" in out


def test_changed_number_is_caught(tmp_path, monkeypatch, capsys):
    root = copy(tmp_path)
    path = root / "README.md"
    text = path.read_text()
    assert "861 of 4,764 axes passed" in text
    path.write_text(text.replace("861 of 4,764 axes passed", "862 of 4,764 axes passed"))
    monkeypatch.setattr(claims, "ROOT", root)
    assert claims.main() == 1
    assert "README.md: expected '861 of 4,764 axes passed'" in capsys.readouterr().err
