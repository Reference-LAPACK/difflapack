#!/usr/bin/env python3
"""Emit src/*.f90 paths that Makefile references (same set as make all links).

Includes objects named *_d, *_dv, *_b, *_bv when listed as
$(BUILD)/<stem>.o and src/<stem>.f90 exists.
"""
import os
import re
import sys

def main() -> None:
    root = sys.argv[1]
    path = os.path.join(root, "Makefile")
    with open(path, encoding="utf-8") as f:
        mk = f.read()
    pat = re.compile(r"\$\(BUILD\)/((?!test_)[a-z0-9_]+)\.o")
    objs = set(pat.findall(mk))
    paths: list[str] = []
    for o in sorted(objs):
        if o.endswith("_d") or o.endswith("_dv") or o.endswith("_b") or o.endswith("_bv") or o.endswith("_b_core") or o.endswith("_gen_b_core"):
            rel = f"src/{o}.f90"
        elif o == "hadamard":
            # hadamard.f90 was renamed to dhadamard.f90 (routine DHADAMARD).
            # Keep the object name 'hadamard' for compatibility with Makefile parsing.
            rel = "src/dhadamard.f90"
        elif o in ("shadamard", "chadamard", "zhadamard"):
            rel = f"src/{o}.f90"
        else:
            continue
        if os.path.isfile(os.path.join(root, rel)):
            paths.append(rel)
    for p in paths:
        print(p)


if __name__ == "__main__":
    main()
