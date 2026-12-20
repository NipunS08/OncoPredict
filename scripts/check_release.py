"""Check that the tracked files are safe to publish, and list the owner's open decisions.

Standard library only. Reads the file list from git. Every privacy rule must pass. Owner
decisions (license, authors, public archive) are reported as pending. With --release they
fail the check, because a public release must not go out with them open.
"""

import argparse
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

# Synthetic run records the offline audits read. Real-data ledgers live elsewhere under runs/.
ALLOWED_RUNS = (
    "runs/intervals/",
    "runs/ordering/generated/",
    "runs/ordering/summary.json",
    "runs/ordering/simulation.json",
    "runs/pretraining/results.csv",
    "runs/pretraining/summary.json",
    "runs/active/results.csv",
    "runs/active/summary.json",
    "runs/validation_size/",
)
# The same synthetic records under the folder names used before the 2026-12-20 rename.
# They appear only in git history.
FORMER_RUNS = (
    "runs/step7/",
    "runs/step8/generated/",
    "runs/step8/summary.json",
    "runs/step8/simulation.json",
    "runs/step9/results.csv",
    "runs/step9/summary.json",
    "runs/step11/results.csv",
    "runs/step11/summary.json",
)
FORBIDDEN = (
    "data/raw/",
    "data/cache/",
    ".cache/",
    ".venv/",
    "runs/ordering/source.json",
    "runs/step8/source.json",
)
SECRET_NAMES = re.compile(r"(^|/)(\.env(\..*)?|.*\.pem|.*\.key|id_rsa.*|credentials\.json)$")
MAX_BYTES = 50 * 1024 * 1024
TEXT = re.compile(r"\.(md|py|txt|tsv|csv|json|toml|yml|yaml|cff|html|js|css|svg|cfg|ini)$|Makefile")
EMAIL = re.compile(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9-]+(\.[A-Za-z0-9-]+)*\.[A-Za-z]{2,}")
EMAIL_OK = re.compile(r"noreply@|@example\.(org|com)$")
LOCAL_PATH = re.compile(r"/Users/[^/\s]+/|/home/[^/\s]+/|[A-Z]:\\Users\\")
SAMPLE_ID = re.compile(r"\bGSM\d{5,}\b")
SECRET_TEXT = re.compile(
    r"(-----BEGIN [A-Z ]*PRIVATE KEY-----|ghp_[A-Za-z0-9]{30,}|sk-[A-Za-z0-9_-]{30,}|AKIA[0-9A-Z]{16})"
)
# The checker and its test contain the patterns themselves.
SELF = ("scripts/check_release.py", "tests/test_check_release.py")
REQUIRED = ("CITATION.cff", "docs/data_statement.md", "docs/release_checklist.md")
PLACEHOLDER = re.compile(r"\[(Authors?|Author names)[^\]]*to be added[^\]]*\]", re.IGNORECASE)


def tracked(root):
    out = subprocess.run(
        ["git", "-C", str(root), "ls-files", "-z"], capture_output=True, check=True
    ).stdout
    return [p for p in out.decode().split("\0") if p]


def history(root):
    """Every path ever committed on any branch: a public repository publishes its history."""
    out = subprocess.run(
        ["git", "-C", str(root), "log", "--all", "--name-only", "--format=", "-z"],
        capture_output=True,
        check=True,
    ).stdout
    return sorted({p.strip() for p in out.decode().split("\0") if p.strip()})


def location(name):
    if name.startswith(FORBIDDEN):
        return "private location"
    if name.startswith("runs/") and not name.startswith(ALLOWED_RUNS + FORMER_RUNS):
        return "run record outside the synthetic allowlist"
    if SECRET_NAMES.search(name):
        return "credential-like file name"
    return None


def privacy(root, files):
    problems = []
    for name in files:
        path = root / name
        reason = location(name)
        if reason:
            problems.append(f"{name}: {reason}")
        if not path.is_file():
            continue
        if path.stat().st_size > MAX_BYTES:
            problems.append(f"{name}: larger than 50 MB")
        if not TEXT.search(name) or name == "uv.lock" or name in SELF:
            continue
        text = path.read_text(errors="replace")
        for pattern, label in (
            (LOCAL_PATH, "local home-directory path"),
            (SAMPLE_ID, "GEO sample identifier"),
            (SECRET_TEXT, "credential-like string"),
        ):
            hit = pattern.search(text)
            if hit:
                problems.append(f"{name}: {label} {hit.group(0)[:24]!r}")
        for hit in EMAIL.finditer(text):
            if not EMAIL_OK.search(hit.group(0)):
                problems.append(f"{name}: email address")
                break
    return problems


def pending(root, files):
    open_items = []
    for name in REQUIRED:
        if name not in files:
            open_items.append(f"{name} is missing")
    if not any(f in files for f in ("LICENSE", "LICENSE.md", "LICENSE.txt")):
        open_items.append("No LICENSE file: the owner has not chosen a license")
    for name in ("CITATION.cff",):
        path = root / name
        if path.is_file() and PLACEHOLDER.search(path.read_text()):
            open_items.append(f"{name}: author details are placeholders")
    return open_items


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--release", action="store_true", help="fail on open owner decisions")
    args = parser.parse_args(argv)
    files = tracked(ROOT)
    problems = privacy(ROOT, files)
    past = [n for n in history(ROOT) if n not in files]
    problems += [f"{n} (history): {location(n)}" for n in past if location(n)]
    open_items = pending(ROOT, files)
    for problem in problems:
        print(f"PRIVACY  {problem}", file=sys.stderr)
    for item in open_items:
        print(f"PENDING  {item}")
    print(
        f"Checked {len(files)} tracked files and {len(past)} paths only in history: "
        f"{len(problems)} privacy problems, "
        f"{len(open_items)} owner decisions pending"
    )
    if problems or (args.release and open_items):
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
