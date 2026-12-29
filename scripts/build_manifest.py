#!/usr/bin/env python3
"""Deterministic SHA-256 manifest builder and verifier for PC-12441."""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

if not __debug__:
    print("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is refused.", file=sys.stderr)
    sys.exit(2)

ROOT = Path(__file__).resolve().parent.parent
MANIFEST_PATH = ROOT / "manifest.json"
EXCLUDE_DIRS = {".git", "__pycache__"}
EXCLUDE_FILES = {"manifest.json"}


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def collect_files() -> list[Path]:
    out = []
    for p in sorted(ROOT.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(ROOT)
        if any(part in EXCLUDE_DIRS for part in rel.parts):
            continue
        if rel.name in EXCLUDE_FILES:
            continue
        if rel.name == "crosscheck_bin":
            continue
        out.append(p)
    return out


def build() -> None:
    files = {}
    for p in collect_files():
        rel = p.relative_to(ROOT).as_posix()
        files[rel] = {"bytes": p.stat().st_size, "sha256": sha256_file(p)}
    data = {"schema": "pc-12441/manifest-v1", "n_files": len(files), "files": files}
    MANIFEST_PATH.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
    print(f"MANIFEST_BUILT n_files={len(files)}")


def verify() -> None:
    data = json.loads(MANIFEST_PATH.read_text())
    files = data["files"]
    assert len(files) == data["n_files"], "n_files mismatch"
    for rel, meta in sorted(files.items()):
        p = ROOT / rel
        if not p.exists():
            raise SystemExit(f"MANIFEST_FAIL missing: {rel}")
        b = p.stat().st_size
        s = sha256_file(p)
        if b != meta["bytes"] or s != meta["sha256"]:
            raise SystemExit(f"MANIFEST_FAIL mismatch: {rel}")
    # Also reject unexpected untracked files outside exclusions
    present = {p.relative_to(ROOT).as_posix() for p in collect_files()}
    extra = sorted(present - set(files.keys()))
    if extra:
        raise SystemExit(f"MANIFEST_FAIL unexpected files: {extra}")
    print(f"MANIFEST_OK={len(files)}/{len(files)}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    if args.build:
        build()
    elif args.verify:
        verify()
    else:
        raise SystemExit("Specify --build or --verify")


if __name__ == "__main__":
    main()
