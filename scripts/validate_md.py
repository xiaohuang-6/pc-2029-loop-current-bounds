"""Strict markdown hygiene, math-delimiter, header-template, and leak validator for PC-2029."""
from __future__ import annotations

import re
import sys
from pathlib import Path

import _guard  # noqa: F401

REPO = Path(__file__).resolve().parent.parent

REQUIRED_HEADERS = [
    "### Problem",
    "### Which open part does this address?",
    "### Earlier submissions this builds on",
    "### Result",
    "### Claim",
    "### Checker verdict",
    "### Materials",
    "### AI trajectory",
    "### Sources used",
    "### Tools used",
    "### AI models and settings",
    "### Harness",
    "### Approximate AI working time",
    "### Tokens or cost",
    "### Contributors",
    "### Notes",
    "### Confirmation",
    "### Credit consent",
]

LEAK_PATTERNS = [
    re.compile(r"/pscratch/"),
    re.compile(r"/global/homes/"),
    re.compile(r"answer_keys"),
    re.compile(r"ghp_[A-Za-z0-9]{20,}"),
    re.compile(r"github_pat_[A-Za-z0-9_]{20,}"),
    re.compile(r"sk-[A-Za-z0-9]{20,}"),
    re.compile(r"OPENAI_API_KEY|ANTHROPIC_API_KEY|GEMINI_API_KEY"),
    re.compile(r"[a-zA-Z0-9_.+-]+@duke\.edu", re.I),
]


def check_balanced_math(text: str, label: str) -> None:
    # Remove fenced code blocks before counting $ delimiters
    stripped = re.sub(r"```.*?```", "", text, flags=re.S)
    # Remove inline code spans
    stripped = re.sub(r"`[^`\n]+`", "", stripped)
    # Check no blockquote math
    if re.search(r"^>\s*```math", text, flags=re.M):
        raise AssertionError(f"{label}: found forbidden '> ```math'")
    # Count $$ first
    dd = len(re.findall(r"\$\$", stripped))
    if dd % 2 != 0:
        raise AssertionError(f"{label}: unbalanced $$ ({dd})")
    # Remove $$ blocks and check single $
    rem = re.sub(r"\$\$.*?\$\$", "", stripped, flags=re.S)
    # Ignore escaped \$
    rem = rem.replace(r"\$", "")
    sd = rem.count("$")
    if sd % 2 != 0:
        raise AssertionError(f"{label}: unbalanced $ ({sd})")


def scan_leaks(path: Path) -> int:
    hits = 0
    try:
        txt = path.read_text(encoding="utf-8", errors="ignore")
    except Exception:
        return 0
    for pat in LEAK_PATTERNS:
        if pat.search(txt):
            print(f"LEAK HIT ({pat.pattern}) in {path}", file=sys.stderr)
            hits += 1
    return hits


def main() -> None:
    issue_body = Path(sys.argv[1]) if len(sys.argv) > 1 else None
    md_files = [REPO / "README.md", REPO / "proof.md", REPO / "log.md"]
    for mf in md_files:
        if not mf.exists():
            raise AssertionError(f"Missing {mf}")
        check_balanced_math(mf.read_text(encoding="utf-8"), mf.name)

    if issue_body is not None:
        txt = issue_body.read_text(encoding="utf-8")
        check_balanced_math(txt, issue_body.name)
        headers = [ln.strip() for ln in txt.splitlines() if ln.startswith("### ")]
        nested = [ln for ln in txt.splitlines() if ln.startswith("#### ")]
        if nested:
            raise AssertionError(f"Nested #### headers found: {nested[:3]}")
        if headers != REQUIRED_HEADERS:
            raise AssertionError(f"Header mismatch!\nGOT ({len(headers)}): {headers}\nEXP ({len(REQUIRED_HEADERS)}): {REQUIRED_HEADERS}")

    # Check PYC_COUNT and LEAK_HITS across repo
    pyc_count = sum(1 for p in REPO.rglob("*.py[co]") if ".git" not in p.parts)
    if pyc_count != 0:
        raise AssertionError(f"PYC_COUNT={pyc_count} != 0")

    leak_hits = 0
    for p in sorted(REPO.rglob("*")):
        if not p.is_file() or ".git" in p.parts:
            continue
        if p.name == "validate_md.py":
            continue
        leak_hits += scan_leaks(p)
    if issue_body is not None:
        leak_hits += scan_leaks(issue_body)
    if leak_hits != 0:
        raise AssertionError(f"LEAK_HITS={leak_hits} != 0")

    print(f"VALIDATE_MD PASS: PYC_COUNT={pyc_count}, LEAK_HITS={leak_hits}, checked={len(md_files) + (1 if issue_body else 0)} md files")


if __name__ == "__main__":
    main()
