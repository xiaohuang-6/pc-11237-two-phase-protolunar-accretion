#!/usr/bin/env python3
"""Deterministic SHA-256 manifest builder and verifier (refuses python3 -O)."""

import hashlib
import json
import os
import sys
from pathlib import Path

if not __debug__:
    raise SystemExit("ERROR: python3 -O is refused by build_manifest.py")

ROOT = Path(__file__).resolve().parent.parent
MANIFEST_PATH = ROOT / "manifest.json"
EXCLUDE_NAMES = {"manifest.json", "check_output.txt", "disk_solver"}
EXCLUDE_DIRS = {".git", "__pycache__"}
FORBIDDEN_EXTS = (".pdf", ".tex", ".bib", ".pyc", ".pyo")


def collect_files():
    items = []
    for r, ds, fs in os.walk(ROOT):
        ds[:] = sorted(d for d in ds if d not in EXCLUDE_DIRS)
        rel_dir = Path(r).relative_to(ROOT)
        for f in sorted(fs):
            if f in EXCLUDE_NAMES:
                continue
            if f.endswith(FORBIDDEN_EXTS):
                raise SystemExit(f"ERROR: forbidden file present: {rel_dir / f}")
            p = Path(r) / f
            rel = p.relative_to(ROOT).as_posix()
            raw = p.read_bytes()
            items.append({
                "path": rel,
                "bytes": len(raw),
                "sha256": hashlib.sha256(raw).hexdigest(),
            })
    items.sort(key=lambda x: x["path"])
    return items


def build():
    items = collect_files()
    obj = {
        "schema": "pc-manifest/1",
        "problem": "PC-011237",
        "file_count": len(items),
        "files": items,
    }
    MANIFEST_PATH.write_text(json.dumps(obj, indent=2) + "\n", encoding="utf-8")
    print(f"MANIFEST_BUILT={len(items)}")


def verify():
    if not MANIFEST_PATH.is_file():
        raise SystemExit("ERROR: manifest.json missing")
    obj = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    if obj.get("schema") != "pc-manifest/1" or obj.get("problem") != "PC-011237":
        raise SystemExit("ERROR: manifest header mismatch")
    expected = obj.get("files", [])
    if obj.get("file_count") != len(expected):
        raise SystemExit("ERROR: manifest file_count mismatch")
    actual = collect_files()
    exp_map = {e["path"]: e for e in expected}
    act_map = {a["path"]: a for a in actual}
    if set(exp_map) != set(act_map):
        extra = sorted(set(act_map) - set(exp_map))
        missing = sorted(set(exp_map) - set(act_map))
        raise SystemExit(f"ERROR: manifest path mismatch extra={extra} missing={missing}")
    for k in sorted(exp_map):
        if exp_map[k]["bytes"] != act_map[k]["bytes"] or exp_map[k]["sha256"] != act_map[k]["sha256"]:
            raise SystemExit(f"ERROR: manifest digest mismatch for {k}")
    print(f"MANIFEST_OK={len(actual)}/{len(expected)}")


def main():
    if "--build" in sys.argv:
        build()
    elif "--verify" in sys.argv:
        verify()
    else:
        raise SystemExit("Usage: build_manifest.py --build | --verify")


if __name__ == "__main__":
    main()
