#!/usr/bin/env python3
"""Hygiene, secret/path leak, forbidden-file, and Markdown math/header validator for PC-12441."""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

if not __debug__:
    print("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is refused.", file=sys.stderr)
    sys.exit(2)

ROOT = Path(__file__).resolve().parent.parent
FORBIDDEN_EXTS = {".pdf", ".tex", ".aux", ".dvi", ".ps", ".bib", ".pyc", ".pyo"}
# Keep leak patterns strictly generic (no private secrets stored verbatim).
LEAK_PATTERNS = [
    re.compile(r"ghp_[A-Za-z0-9]{20,}"),
    re.compile(r"github_pat_[A-Za-z0-9_]{20,}"),
    re.compile(r"sk-[A-Za-z0-9]{20,}"),
    re.compile(r"AKIA[0-9A-Z]{16}"),
    re.compile(r"/global/homes/"),
    re.compile(r"/pscratch/sd/x/xhuang6/physics-commons/answer_keys"),
    re.compile(r"/pscratch/sd/x/xhuang6/physics-commons/audit"),
]


def check_math_balanced(text: str, name: str) -> None:
    # Strip fenced code blocks and inline code spans before counting $ delimiters
    lines = text.splitlines()
    out_lines = []
    in_fence = False
    for ln in lines:
        if ln.strip().startswith("```"):
            if re.match(r"^\s*>\s*```math", ln):
                raise SystemExit(f"HYGIENE_FAIL {name}: forbidden '> ```math' blockquote")
            in_fence = not in_fence
            continue
        if not in_fence:
            if re.match(r"^\s*>\s*```math", ln):
                raise SystemExit(f"HYGIENE_FAIL {name}: forbidden '> ```math' blockquote")
            out_lines.append(re.sub(r"`[^`]*`", "", ln))
    stripped = "\n".join(out_lines)
    # Count $$ first, remove them, then count remaining unescaped $
    dd = len(re.findall(r"(?<!\\)\$\$", stripped))
    if dd % 2 != 0:
        raise SystemExit(f"HYGIENE_FAIL {name}: unbalanced $$ count={dd}")
    rem = re.sub(r"(?<!\\)\$\$", "", stripped)
    sd = len(re.findall(r"(?<!\\)\$", rem))
    if sd % 2 != 0:
        raise SystemExit(f"HYGIENE_FAIL {name}: unbalanced $ count={sd}")


def check_repo() -> None:
    pyc_count = 0
    forbidden_count = 0
    leak_hits = 0
    for p in ROOT.rglob("*"):
        if ".git" in p.relative_to(ROOT).parts:
            continue
        if not p.is_file():
            continue
        if p.suffix in {".pyc", ".pyo"} or "__pycache__" in p.parts:
            pyc_count += 1
        if p.suffix.lower() in FORBIDDEN_EXTS:
            forbidden_count += 1
        if p.name == "check_hygiene.py":
            continue
        if p.suffix.lower() in {".py", ".sh", ".md", ".json", ".jsonl", ".cpp", ".h", ".txt"}:
            txt = p.read_text(errors="ignore")
            for pat in LEAK_PATTERNS:
                if pat.search(txt):
                    print(f"LEAK_HIT in {p.relative_to(ROOT)}: {pat.pattern}", file=sys.stderr)
                    leak_hits += 1
            if p.suffix.lower() == ".md":
                check_math_balanced(txt, p.relative_to(ROOT).as_posix())
    if pyc_count != 0:
        raise SystemExit(f"HYGIENE_FAIL PYC_COUNT={pyc_count}")
    if forbidden_count != 0:
        raise SystemExit(f"HYGIENE_FAIL FORBIDDEN_THIRD_PARTY_FILES={forbidden_count}")
    if leak_hits != 0:
        raise SystemExit(f"HYGIENE_FAIL LEAK_HITS={leak_hits}")
    print("PYC_COUNT=0")
    print("FORBIDDEN_THIRD_PARTY_FILES=0")
    print("LEAK_HITS=0")
    print("MARKDOWN_MATH_BALANCED=True")


def check_issue_body(path: Path) -> None:
    txt = path.read_text()
    check_math_balanced(txt, path.name)
    h3s = [ln for ln in txt.splitlines() if ln.startswith("### ")]
    h4s = [ln for ln in txt.splitlines() if ln.startswith("#### ")]
    if h4s:
        raise SystemExit(f"ISSUE_FAIL nested #### headers found: {h4s}")
    if len(h3s) != 18:
        raise SystemExit(f"ISSUE_FAIL expected 18 '### ' headers, got {len(h3s)}: {h3s}")
    if "> ```math" in txt:
        raise SystemExit("ISSUE_FAIL forbidden '> ```math'")
    print(f"ISSUE_BODY_OK headers={len(h3s)} h4=0 math_balanced=True")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--issue-body", type=Path, default=None)
    args = ap.parse_args()
    check_repo()
    if args.issue_body is not None:
        check_issue_body(args.issue_body)


if __name__ == "__main__":
    main()
