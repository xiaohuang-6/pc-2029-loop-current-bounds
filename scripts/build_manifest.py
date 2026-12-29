"""Build deterministic SHA-256 manifest.json for tracked PC-2029 repository files."""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import _guard  # noqa: F401

REPO = Path(__file__).resolve().parent.parent
MANIFEST = REPO / "manifest.json"
EXCLUDE_NAMES = {"manifest.json", ".DS_Store"}
EXCLUDE_PREFIXES = (".git/", "scratch/", "__pycache__/")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def collect_files() -> dict[str, dict[str, object]]:
    entries: dict[str, dict[str, object]] = {}
    for p in sorted(REPO.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(REPO).as_posix()
        if rel in EXCLUDE_NAMES or any(rel.startswith(px) for px in EXCLUDE_PREFIXES) or "/__pycache__/" in rel:
            continue
        if rel.endswith(".pyc") or rel.endswith(".pyo"):
            continue
        if p.name == "hubbard_ed_xc":
            continue
        entries[rel] = {
            "sha256": sha256_file(p),
            "bytes": p.stat().st_size,
        }
    return entries


def main() -> None:
    verify_mode = "--verify" in sys.argv
    entries = collect_files()
    if verify_mode:
        if not MANIFEST.exists():
            print("FAIL: manifest.json missing", file=sys.stderr)
            sys.exit(1)
        stored = json.loads(MANIFEST.read_text(encoding="utf-8"))
        if stored.get("files") != entries:
            s_files = stored.get("files", {})
            diffs = sorted(k for k in set(s_files) | set(entries) if s_files.get(k) != entries.get(k))
            print(f"FAIL: manifest mismatch on {diffs}", file=sys.stderr)
            sys.exit(1)
        print(f"MANIFEST PASS: {len(entries)} files verified")
        return

    payload = {
        "problem": "PC-2029",
        "file_count": len(entries),
        "files": entries,
    }
    MANIFEST.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"MANIFEST WRITTEN: {len(entries)} files -> {MANIFEST}")


if __name__ == "__main__":
    main()
