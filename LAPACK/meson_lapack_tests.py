#!/usr/bin/env python3
"""Emit LAPACK test executables for Meson: one line per test.

Format:  name:rel/path.f90:rel/path.f90:...
Paths are relative to LAPACK/ (this script's directory).

Parsed from Makefile rules $(BUILD)/test_<name>: ... so it stays in sync with make.
"""
from __future__ import annotations

import os
import re
import sys

COMMON_STEMS = (
    "precheck_common",
    "forward_setup_common",
    "ggev_reverse_test_common",
    "lapack_linear_test_helpers",
)


STEM_RENAMES = {
    "hadamard": "dhadamard",
}


def stem_to_source(root: str, stem: str) -> str | None:
    if stem.startswith("test_"):
        rel = f"test/{stem}.f90"
    elif stem in COMMON_STEMS:
        rel = f"test/{stem}.f90"
    else:
        actual = STEM_RENAMES.get(stem, stem)
        rel = f"src/{actual}.f90"
    if os.path.isfile(os.path.join(root, rel)):
        return rel
    return None


def main() -> None:
    root = os.path.dirname(os.path.abspath(__file__))
    mk_path = os.path.join(root, "Makefile")
    with open(mk_path, encoding="utf-8") as f:
        mk = f.read()

    rule_pat = re.compile(
        r"^\$\(BUILD\)/(test_[a-z0-9_]+):\s*(.+)$", re.MULTILINE
    )
    obj_pat = re.compile(r"\$\(BUILD\)/([a-z0-9_]+)\.o")

    common_expand = " ".join(f"$(BUILD)/{s}.o" for s in COMMON_STEMS)

    for m in rule_pat.finditer(mk):
        name = m.group(1)
        rhs = m.group(2).strip()
        rhs = rhs.replace("$(COMMON_TEST_OBJ)", common_expand)
        stems: list[str] = []
        for tok in rhs.split():
            if tok in ("|", "$(BUILD)") or tok.startswith("|"):
                continue
            om = obj_pat.match(tok)
            if om:
                stems.append(om.group(1))
        paths: list[str] = []
        seen: set[str] = set()
        for stem in stems:
            rel = stem_to_source(root, stem)
            if rel is None:
                print(f"meson_lapack_tests: missing source for stem {stem!r} in {name}", file=sys.stderr)
                sys.exit(1)
            if rel not in seen:
                seen.add(rel)
                paths.append(rel)
        print(name + ":" + ":".join(paths))


if __name__ == "__main__":
    main()
