#!/usr/bin/env python3
"""Emit LAPACK/Makefile for difflapack-git (_d/_dv/_b/_bv layout, no _giles suffix).

Discovers only targets whose test driver and derivative sources exist under test/ and src/.
"""

from __future__ import annotations

import argparse
from pathlib import Path

ROOT = Path(__file__).resolve().parent

# dhadamard.f90 compiles to hadamard.o (routine DHADAMARD).
HADAMARD_BASE_BY_PREFIX = {"d": "hadamard", "s": "shadamard", "c": "chadamard", "z": "zhadamard"}
HADAMARD_OBJ_TO_SRC = {
    "hadamard": "dhadamard.f90",
    "shadamard": "shadamard.f90",
    "chadamard": "chadamard.f90",
    "zhadamard": "zhadamard.f90",
}

MODE_SUFFIXES = ("dv", "bv", "d", "b")

SVD_LS_DEPS: dict[str, str] = {
}

NO_HADAMARD = frozenset(
    {
        "cgees",
        "cgeesx",
        "cgeev",
        "cgeevx",
        "cgels",
        "cgelsd",
        "cgelss",
        "cgelst",
        "cgelsy",
        "cggev",
        "cggev3",
        "cggevx",
        "chbgv",
        "chbgvd",
        "chbgvx",
        "chegv",
        "chegvd",
        "chegvx",
        "chpgv",
        "chpgvd",
        "chpgvx",
        "dgees",
        "dgeesx",
        "dgeev",
        "dgeevx",
        "dgels",
        "dgelsd",
        "dgelss",
        "dgelst",
        "dgelsy",
        "dgesv",
        "dgetrf",
        "dgetri",
        "sgetrf",
        "sgetri",
        "cgetrf",
        "cgetri",
        "zgetrf",
        "zgetri",
        "dgetrs",
        "dgesvd",
        "cgesvd",
        "zgesvd",
        "cgesdd",
        "zgesdd",
        "dgesdd",
        "dgbsv",
        "dgtsv",
        "dposv",
        "dpotrf",
        "dpotri",
        "spotrf",
        "spotri",
        "cpotrf",
        "cpotri",
        "zpotrf",
        "zpotri",
        "dpotrs",
        "dtrtrs",
        "dppsv",
        "dpbsv",
        "dptsv",
        "dsysv",
        "dsytrf",
        "dsytri",
        "dspsv",
        "dgesvx",
        "dgbsvx",
        "dgtsvx",
        "dposvx",
        "dppsvx",
        "dpbsvx",
        "dptsvx",
        "dsysvx",
        "dspsvx",
        "sgesvx",
        "sgbsvx",
        "sgtsvx",
        "sposvx",
        "sppsvx",
        "spbsvx",
        "sptsvx",
        "ssysvx",
        "sspsvx",
        "sgels",
        "sgelsd",
        "sgelss",
        "sgelst",
        "sgelsy",
        "sgesv",
        "sgetrs",
        "sgesvd",
        "sgesdd",
        "strtrs",
        "sgbsv",
        "sgtsv",
        "sposv",
        "spotrs",
        "sppsv",
        "spbsv",
        "sptsv",
        "ssysv",
        "sspsv",
        "dggev",
        "dggev3",
        "dggevx",
        "dsbgv",
        "dsbgvd",
        "dsbgvx",
        "dspgv",
        "dspgvd",
        "dspgvx",
        "dstebz",
        "dsterf",
        "sgees",
        "sgeesx",
        "sgeev",
        "sgeevx",
        "sggev",
        "sggev3",
        "sggevx",
        "ssbgv",
        "ssbgvd",
        "ssbgvx",
        "sspgv",
        "sspgvd",
        "sspgvx",
        "ssterf",
        "zgees",
        "zgeesx",
        "zgeev",
        "zgeevx",
        "zggev",
        "zggev3",
        "zggevx",
        "zhbgv",
        "zhbgvd",
        "zhbgvx",
        "zhegv",
        "zhegvd",
        "zhegvx",
        "zhpgv",
        "zhpgvd",
        "zhpgvx",
        "zgels",
        "zgelsd",
        "zgelss",
        "zgelst",
        "zgelsy",
        "zgesv",
        "zgbsv",
        "zgtsv",
        "zposv",
        "zppsv",
        "zpbsv",
        "zptsv",
        "zhesv",
        "zhpsv",
        "zsysv",
        "zspsv",
        "zgesvx",
        "zgbsvx",
        "zgtsvx",
        "zposvx",
        "zppsvx",
        "zpbsvx",
        "zptsvx",
        "zhesvx",
        "zsysvx",
        "zhpsvx",
        "zspsvx",
        "cgesv",
        "cgbsv",
        "cgetrs",
        "cgtsv",
        "cposv",
        "cpotrs",
        "cppsv",
        "cpbsv",
        "cptsv",
        "chesv",
        "chpsv",
        "csysv",
        "cspsv",
        "cgesvx",
        "cgbsvx",
        "cgtsvx",
        "cposvx",
        "cppsvx",
        "cpbsvx",
        "cptsvx",
        "chesvx",
        "csysvx",
        "chpsvx",
        "cspsvx",
        "ctrtrs",
        "zgetrs",
        "zpotrs",
        "ztrtrs",
    }
)

EIG_B_CORE = {
    "dsyev",
    "dsyevd",
    "dsyevx",
    "dsyevr",
    "dstev",
    "dstevd",
    "dstevx",
    "dsteqr",
    "dsterf",
    "dstedc",
    "dstegr",
    "dstemr",
    "dstebz",
    "dpteqr",
    "dstein",
    "dsbev",
    "dsbevx",
    "dsbevd",
    "dspev",
    "dspevd",
    "dspevx",
    "ssyev",
    "ssyevd",
    "ssyevx",
    "ssyevr",
    "sstev",
    "sstevd",
    "sstevx",
    "ssteqr",
    "ssterf",
    "sstedc",
    "sstegr",
    "sstemr",
    "sstebz",
    "spteqr",
    "sstein",
    "ssbev",
    "ssbevx",
    "ssbevd",
    "sspev",
    "sspevd",
    "sspevx",
    "zheev",
    "zheevd",
    "zheevr",
    "zheevx",
    "zhpev",
    "zhpevd",
    "zhpevx",
    "zhbev",
    "zhbevd",
    "zhbevx",
    "cheev",
    "cheevd",
    "cheevr",
    "cheevx",
    "chpev",
    "chpevd",
    "chpevx",
    "chbev",
    "chbevd",
    "chbevx",
}

EIG_GEN_B_CORE = {
    "dsygv",
    "dsygvx",
    "dsygvd",
    "ssygv",
    "ssygvx",
    "ssygvd",
    "dspgv",
    "dspgvd",
    "dspgvx",
    "dsbgv",
    "dsbgvd",
    "dsbgvx",
    "sspgv",
    "sspgvd",
    "sspgvx",
    "ssbgv",
    "ssbgvd",
    "ssbgvx",
    "zhegv",
    "zhegvx",
    "zhegvd",
    "zhpgvx",
    "zhpgv",
    "zhpgvd",
    "zhbgvx",
    "zhbgv",
    "zhbgvd",
    "chegv",
    "chegvx",
    "chegvd",
    "chpgvx",
    "chpgv",
    "chpgvd",
    "chbgvx",
    "chbgv",
    "chbgvd",
}

REVERSE_NEEDS_FORWARD_D = frozenset(
    {
        "dgeev",
        "dgeevx",
        "sgeev",
        "sgeevx",
        "zgeev",
        "zgeevx",
        "cgeev",
        "cgeevx",
        "dggev",
        "dggev3",
        "dggevx",
        "sggev",
        "sggev3",
        "sggevx",
        "zggev",
        "zggev3",
        "zggevx",
        "cggev",
        "cggev3",
        "cggevx",
        "dgees",
        "dgeesx",
        "sgees",
        "sgeesx",
        "zgees",
        "zgeesx",
        "cgees",
        "cgeesx",
    }
)


def hadamard_base(routine: str) -> str:
    return HADAMARD_BASE_BY_PREFIX[routine[0]]


def hadamard_link_obj(routine: str, src_dir: Path) -> str | None:
    """Return make object name (e.g. hadamard) if DHADAMARD is required and built."""
    if routine in NO_HADAMARD:
        return None
    obj_name = hadamard_base(routine)
    src_file = HADAMARD_OBJ_TO_SRC.get(obj_name)
    if src_file and (src_dir / src_file).exists():
        return obj_name
    return None


def parse_test_stem(stem: str) -> tuple[str, str] | None:
    """test_<routine>_<mode> -> (routine, mode)."""
    if not stem.startswith("test_"):
        return None
    body = stem[5:]
    for mode in MODE_SUFFIXES:
        suffix = f"_{mode}"
        if body.endswith(suffix):
            routine = body[: -len(suffix)]
            if routine and routine[0] in "dscz":
                return routine, mode
    return None


def composed_sytrf_hetrf_prefix(routine: str) -> str | None:
    if len(routine) < 6 or routine[0] not in "dscz":
        return None
    if routine.endswith("sytri"):
        return f"{routine[0]}sytrf"
    if routine.endswith("hetri"):
        return f"{routine[0]}hetrf"
    return None


def obj(name: str) -> str:
    return f"$(BUILD)/{name}.o"


def src_exists(src_dir: Path, name: str) -> bool:
    return (src_dir / f"{name}.f90").exists()


def forward_extra_objs(routine: str, mode: str, src_dir: Path) -> list[str]:
    extras: list[str] = []
    svd_dep = SVD_LS_DEPS.get(routine)
    if svd_dep is not None:
        if mode == "d" and src_exists(src_dir, f"{svd_dep}_d"):
            extras.append(obj(f"{svd_dep}_d"))
        elif mode == "dv" and src_exists(src_dir, f"{svd_dep}_d"):
            extras.append(obj(f"{svd_dep}_d"))
    if routine == "dgetri" or routine.endswith("getri"):
        trf = f"{routine[0]}getrf"
        if mode == "d" and src_exists(src_dir, f"{trf}_d"):
            extras.append(obj(f"{trf}_d"))
        elif mode == "dv":
            for s in (f"{trf}_d", f"{trf}_dv"):
                if src_exists(src_dir, s):
                    extras.append(obj(s))
        elif mode == "b" and src_exists(src_dir, f"{trf}_b"):
            extras.append(obj(f"{trf}_b"))
        elif mode == "bv":
            for s in (f"{trf}_b", f"{trf}_bv"):
                if src_exists(src_dir, s):
                    extras.append(obj(s))
        return extras
    trf = composed_sytrf_hetrf_prefix(routine)
    if trf is not None:
        if mode == "d" and src_exists(src_dir, f"{trf}_d"):
            extras.append(obj(f"{trf}_d"))
        elif mode == "dv":
            for s in (f"{trf}_d", f"{trf}_dv"):
                if src_exists(src_dir, s):
                    extras.append(obj(s))
        elif mode == "b" and src_exists(src_dir, f"{trf}_b"):
            extras.append(obj(f"{trf}_b"))
        elif mode == "bv":
            for s in (f"{trf}_b", f"{trf}_bv"):
                if src_exists(src_dir, s):
                    extras.append(obj(s))
    return extras


def reverse_extra_objs(routine: str, mode: str, src_dir: Path) -> list[str]:
    extras: list[str] = []
    svd_dep = SVD_LS_DEPS.get(routine)
    if svd_dep is not None:
        if mode == "b" and src_exists(src_dir, f"{svd_dep}_b"):
            extras.append(obj(f"{svd_dep}_b"))
        elif mode == "bv" and src_exists(src_dir, f"{svd_dep}_b"):
            extras.append(obj(f"{svd_dep}_b"))
    if routine == "dgetri" or routine.endswith("getri"):
        trf = f"{routine[0]}getrf"
        if mode == "b" and src_exists(src_dir, f"{trf}_b"):
            extras.append(obj(f"{trf}_b"))
        elif mode == "bv":
            for s in (f"{trf}_b", f"{trf}_bv"):
                if src_exists(src_dir, s):
                    extras.append(obj(s))
    trf = composed_sytrf_hetrf_prefix(routine)
    if trf is not None:
        if mode == "b" and src_exists(src_dir, f"{trf}_b"):
            extras.append(obj(f"{trf}_b"))
        elif mode == "bv":
            for s in (f"{trf}_b", f"{trf}_bv"):
                if src_exists(src_dir, s):
                    extras.append(obj(s))
    if routine in EIG_B_CORE:
        core = f"{routine[0]}symm_eig_b_core" if routine[0] in "ds" else f"{routine[0]}hemm_eig_b_core"
        if src_exists(src_dir, core):
            extras.append(obj(core))
    if routine in EIG_GEN_B_CORE:
        core = f"{routine[0]}symm_eig_gen_b_core" if routine[0] in "ds" else f"{routine[0]}hemm_eig_gen_b_core"
        if src_exists(src_dir, core):
            extras.append(obj(core))
    if routine in REVERSE_NEEDS_FORWARD_D and src_exists(src_dir, f"{routine}_d"):
        extras.append(obj(f"{routine}_d"))
    return extras


def objects_for_target(routine: str, mode: str, src_dir: Path) -> list[str] | None:
    test_o = obj(f"test_{routine}_{mode}")
    if mode == "d":
        if not src_exists(src_dir, f"{routine}_d"):
            return None
        objs = [test_o, obj(f"{routine}_d")]
        hb = hadamard_link_obj(routine, src_dir)
        if hb is not None:
            objs.append(obj(hb))
        objs.extend(forward_extra_objs(routine, mode, src_dir))
        return objs
    if mode == "dv":
        if not src_exists(src_dir, f"{routine}_d") or not src_exists(src_dir, f"{routine}_dv"):
            return None
        objs = [test_o, obj(f"{routine}_d"), obj(f"{routine}_dv")]
        if routine == "dstein" and src_exists(src_dir, "dsterf_d") and src_exists(src_dir, "dsterf_dv"):
            objs.extend([obj("dsterf_d"), obj("dsterf_dv")])
        elif routine == "sstein" and src_exists(src_dir, "ssterf_d") and src_exists(src_dir, "ssterf_dv"):
            objs.extend([obj("ssterf_d"), obj("ssterf_dv")])
        hb = hadamard_link_obj(routine, src_dir)
        if hb is not None:
            objs.append(obj(hb))
        objs.extend(forward_extra_objs(routine, mode, src_dir))
        return objs
    if mode == "b":
        if not src_exists(src_dir, f"{routine}_b"):
            return None
        objs = [test_o, obj(f"{routine}_b")]
        objs.extend(reverse_extra_objs(routine, mode, src_dir))
        return objs
    if mode == "bv":
        if not src_exists(src_dir, f"{routine}_bv"):
            return None
        objs = [test_o]
        if src_exists(src_dir, f"{routine}_bv"):
            objs.append(obj(f"{routine}_bv"))
        if src_exists(src_dir, f"{routine}_b"):
            objs.append(obj(f"{routine}_b"))
        objs.extend(reverse_extra_objs(routine, mode, src_dir))
        return objs
    return None


def discover_targets(test_dir: Path, src_dir: Path) -> list[tuple[str, str]]:
    seen: set[tuple[str, str]] = set()
    out: list[tuple[str, str]] = []
    for p in sorted(test_dir.glob("test_*.f90")):
        parsed = parse_test_stem(p.stem)
        if parsed is None:
            continue
        routine, mode = parsed
        key = (routine, mode)
        if key in seen:
            continue
        if objects_for_target(routine, mode, src_dir) is None:
            continue
        seen.add(key)
        out.append(key)
    return out


def emit_makefile(test_dir: Path, src_dir: Path, out_path: Path) -> None:
    targets = discover_targets(test_dir, src_dir)
    if not targets:
        raise SystemExit(f"No buildable test_*_{{d,dv,b,bv}}.f90 under {test_dir}")

    lines: list[str] = [
        "# Generated by generate_lapack_makefile.py — edit that script, not this file.",
        "# Layout: test/ drivers, src/ hand-coded derivatives, build/ objects and executables.",
        "",
        "FC ?= gfortran",
        "FFLAGS ?= -O2 -g -fPIC",
        "# gfortran: default free-form max line length is 132; long CALL lines trigger",
        "# -Wline-truncation (fatal if warnings are promoted, e.g. -Werror). Intel uses",
        "# different options; only append for gfortran.",
        "ifeq ($(findstring gfortran,$(FC)),gfortran)",
        "override FFLAGS += -ffree-line-length-none",
        "endif",
        "# Module search path — override so -Ibuild survives when FFLAGS is set on the command line",
        "override FFLAGS += -I$(BUILD)",
        "LDFLAGS ?= -L/usr/lib64",
        "LDLIBS ?= -lm -lpthread",
        "",
        "# Keep building other targets after failures (useful for bulk refactors).",
        "MAKEFLAGS += -k",
        "",
        "ifeq ($(strip $(LAPACKDIR)),)",
        "$(error LAPACKDIR must be set in the environment (e.g. export LAPACKDIR=/path/to/lapack-3.12.0))",
        "endif",
        "LIBLAPACK = $(LAPACKDIR)/liblapack.a",
        "LIBREFBLAS = $(LAPACKDIR)/librefblas.a",
        "LAPACK_LIBS ?= $(LIBLAPACK) $(LIBREFBLAS)",
        "",
        "BUILD := build",
        "SRC := src",
        "TEST := test",
        "COMMON_TEST_OBJ := $(BUILD)/precheck_common.o $(BUILD)/forward_setup_common.o $(BUILD)/ggev_reverse_test_common.o $(BUILD)/lapack_linear_test_helpers.o",
        "",
        ".DEFAULT_GOAL := all",
        "",
        "$(BUILD):",
        "\tmkdir -p $(BUILD)",
        "",
        "$(BUILD)/precheck_common.o: $(TEST)/precheck_common.f90 | $(BUILD)",
        "\t$(FC) $(FFLAGS) -J$(BUILD) -c -o $@ $<",
        "",
        "$(BUILD)/forward_setup_common.o: $(TEST)/forward_setup_common.f90 | $(BUILD)",
        "\t$(FC) $(FFLAGS) -J$(BUILD) -c -o $@ $<",
        "",
        "$(BUILD)/ggev_reverse_test_common.o: $(TEST)/ggev_reverse_test_common.f90 | $(BUILD)",
        "\t$(FC) $(FFLAGS) -J$(BUILD) -c -o $@ $<",
        "",
        "$(BUILD)/lapack_linear_test_helpers.o: $(TEST)/lapack_linear_test_helpers.f90 | $(BUILD)",
        "\t$(FC) $(FFLAGS) -J$(BUILD) -c -o $@ $<",
        "",
        "$(BUILD)/test_%.o: $(TEST)/test_%.f90 $(COMMON_TEST_OBJ) | $(BUILD)",
        "\t$(FC) $(FFLAGS) -c -o $@ $<",
        "",
        "$(BUILD)/%_d.o: $(SRC)/%_d.f90 | $(BUILD)",
        "\t$(FC) $(FFLAGS) -c -o $@ $<",
        "",
        "$(BUILD)/%_dv.o: $(SRC)/%_dv.f90 | $(BUILD)",
        "\t$(FC) $(FFLAGS) -c -o $@ $<",
        "",
        "$(BUILD)/%_b.o: $(SRC)/%_b.f90 | $(BUILD)",
        "\t$(FC) $(FFLAGS) -c -o $@ $<",
        "",
        "$(BUILD)/%_bv.o: $(SRC)/%_bv.f90 | $(BUILD)",
        "\t$(FC) $(FFLAGS) -c -o $@ $<",
    ]

    core_sources = [
        ("dsymm_eig_b_core", "dsymm_eig_b_core.f90"),
        ("ssymm_eig_b_core", "ssymm_eig_b_core.f90"),
        ("dsymm_eig_gen_b_core", "dsymm_eig_gen_b_core.f90"),
        ("ssymm_eig_gen_b_core", "ssymm_eig_gen_b_core.f90"),
        ("zhemm_eig_gen_b_core", "zhemm_eig_gen_b_core.f90"),
        ("chemm_eig_gen_b_core", "chemm_eig_gen_b_core.f90"),
        ("zhemm_eig_b_core", "zhemm_eig_b_core.f90"),
        ("chemm_eig_b_core", "chemm_eig_b_core.f90"),
        ("hadamard", "dhadamard.f90"),
        ("shadamard", "shadamard.f90"),
        ("chadamard", "chadamard.f90"),
        ("zhadamard", "zhadamard.f90"),
        ("dsterf_d", "dsterf_d.f90"),
        ("dsterf_dv", "dsterf_dv.f90"),
        ("ssterf_d", "ssterf_d.f90"),
        ("ssterf_dv", "ssterf_dv.f90"),
    ]
    for oname, sfile in core_sources:
        if (src_dir / sfile).exists():
            lines.append(f"$(BUILD)/{oname}.o: $(SRC)/{sfile} | $(BUILD)")
            lines.append("\t$(FC) $(FFLAGS) -c -o $@ $<")
            lines.append("")

    all_targets: list[str] = []

    def link_line(objs: list[str], exe: str) -> str:
        return f"\t$(FC) $(FFLAGS) -o {exe} $(COMMON_TEST_OBJ) {' '.join(objs)} $(LAPACK_LIBS) $(LDFLAGS) $(LDLIBS)"

    for routine, mode in targets:
        objs = objects_for_target(routine, mode, src_dir)
        assert objs is not None
        exe = f"$(BUILD)/test_{routine}_{mode}"
        if routine in ("dstein", "sstein") and mode == "dv":
            lines.append(f"# --- {routine} (vector + {'D' if routine[0]=='d' else 'S'}STERF) ---")
        lines.append(f"{exe}: {' '.join(objs)} $(COMMON_TEST_OBJ) | $(BUILD)")
        lines.append(link_line(objs, exe))
        lines.append("")
        all_targets.append(exe)

    lines.extend(
        [
            "ALL_TARGETS := " + " ".join(all_targets),
            "",
            ".PHONY: all clean test status help",
            "",
            "all: $(ALL_TARGETS)",
            "",
            "clean:",
            "\trm -rf $(BUILD)",
            "",
            "status:",
            "\t@echo Build outputs live under $(BUILD)/ only.",
            "",
            "test: all",
            "\t@set -e; for t in $(ALL_TARGETS); do echo \"==> $$t\"; \"$$t\"; done",
            "",
            "help:",
            "\t@echo \"make all     - build all test executables into $(BUILD)/\"",
            "\t@echo \"make clean   - remove $(BUILD)/\"",
            "\t@echo \"make test    - build and run every test executable\"",
            "\t@echo \"Requires: LAPACKDIR (and FC/FFLAGS optional)\"",
            "\t@echo \"Regenerate: python3 generate_lapack_makefile.py\"",
            "",
        ]
    )

    out_path.write_text("\n".join(lines) + "\n")
    by_mode: dict[str, int] = {}
    for _, m in targets:
        by_mode[m] = by_mode.get(m, 0) + 1
    print(
        f"Wrote {out_path} ({len(all_targets)} executables: "
        + ", ".join(f"{m}={by_mode.get(m, 0)}" for m in MODE_SUFFIXES)
        + ")"
    )


def main() -> None:
    ap = argparse.ArgumentParser(description="Regenerate LAPACK/Makefile from test/ and src/.")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    test_dir = ROOT / "test"
    src_dir = ROOT / "src"
    out = ROOT / "Makefile"
    if args.dry_run:
        targets = discover_targets(test_dir, src_dir)
        print(f"Would write {out} with {len(targets)} executables")
        return
    if not test_dir.is_dir():
        raise SystemExit(f"Missing {test_dir}")
    if not src_dir.is_dir():
        raise SystemExit(f"Missing {src_dir}")
    emit_makefile(test_dir, src_dir, out)


if __name__ == "__main__":
    main()
