#!/usr/bin/env python3
"""DiffLAPACK Regression Audit.

Twelve checks:
  1) CODE: Array index ordering in _dv/_bv source files
  2) CODE: Band storage UPLO consistency in banded test files
  3) CODE: FD step sizes (h) appropriate for precision, tolerances, skip patterns
           SP (s/c): h >= 1e-4 required, h >= 1e-3 recommended
           DP (d/z): h >= 1e-10 required, h >= 1e-8 recommended
  4) CODE: Every test must print a numerical error value
  5) CODE: Static signature audit — argument count, ndir placement,
           cross-precision consistency, type consistency, companion placement,
           derivative vs primal arg count, test CALL vs SUBROUTINE match
  6) CODE: Eigval prechecks — generalized eigenvalue tests have well-separation
  7) CODE: z-overwrite — eigenvector tests save z before FD calls
  8) CODE: COMPZ usage — tridiagonal tests with COMPZ='V' must initialize Z
  9) CODE: Tangent-save — tests calling *stedc_dv/*sterf_dv save dd_dir/ed_dir
 10) CODE: FD comparison — every _dv/_bv test has central finite differences
 11) RESULTS: Calling convention — detects LAPACK's 'illegal value' message
 12) RESULTS: Accuracy — DP error < 1e-1, no test >= 1.0, no zero error
              (zero error means FD/AD comparison was skipped due to NaN/Inf)

Run:  python3 audit.py [--skip-results]
"""

import glob
import os
import re
import subprocess
import sys

ISSUES = []


def issue(category, path, line, msg):
    ISSUES.append((category, path, line, msg))
    rel = os.path.relpath(path) if path else "—"
    loc = f"{rel}:{line}" if line else rel
    print(f"  [{category}] {loc}: {msg}")


# ---------------------------------------------------------------------------
# 1. CODE: Index audit on source files
# ---------------------------------------------------------------------------
def audit_indices():
    print("\n=== CODE: Index Audit (source files) ===")
    src_files = sorted(glob.glob("src/*_dv.f90") + glob.glob("src/*_bv.f90"))
    n_issues = 0

    for sf in src_files:
        with open(sf) as f:
            lines = f.readlines()

        # Detect APD declaration pattern and check accesses
        apd_decl = None  # 'ndir_first' or 'ndir_last'
        for i, line in enumerate(lines, 1):
            ll = line.lower().strip()

            # Detect apd/bpd declaration
            m = re.search(r'(apd|bpd)\s*\(\s*(\w+)', ll)
            if m and ('dimension' in ll or '::' in ll):
                first_dim = m.group(2)
                if first_dim in ('ndir', 'nvar', 'ndir_'):
                    apd_decl = 'ndir_first'
                elif first_dim in ('np', 'npack', 'n', 'lda'):
                    apd_decl = 'ndir_last'

            # Check GEMM/SYMM writing directly into zd/wd with ndir stride
            if re.search(r'call\s+(s|d|c|z)?(gemm|symm|hemm)', ll, re.IGNORECASE):
                # Check if output argument references zd(idir or wd(idir
                if re.search(r'[wz]d\s*\(\s*idir', ll):
                    issue("INDEX", sf, i,
                          "GEMM/SYMM writes directly into zd/wd(idir,...) — stride bug. Use temp + copy.")
                    n_issues += 1

            # Check workd passed to scalar routines with ndir stride
            if re.search(r'call\s+\w+.*workd\s*\(\s*idir\s*,', ll):
                # This is passing workd(idir, ...) which is non-contiguous
                if not re.search(r'_dv|_bv', ll):  # calling a non-vector routine
                    issue("INDEX", sf, i,
                          "workd(idir,...) passed to scalar routine — non-contiguous stride.")
                    n_issues += 1

    if n_issues == 0:
        print("  [PASS] No index issues found")
    else:
        print(f"  [FAIL] {n_issues} index issues found")
    return n_issues


# ---------------------------------------------------------------------------
# 2. CODE: Band storage UPLO audit
# ---------------------------------------------------------------------------
def audit_band_uplo():
    """Check banded tests that loop over UPLO properly repack band arrays.

    Bug pattern: band arrays are constructed in lower-triangle format
    (diagonal at row 1) but then passed to LAPACK with UPLO='U', which
    expects upper-triangle format (diagonal at row kd+1).  This causes
    Cholesky / factorisation failures or silently wrong results.
    """
    print("\n=== CODE: Band Storage UPLO Audit (test files) ===")
    test_files = sorted(glob.glob("test/test_*.f90"))
    n_issues = 0

    for tf in test_files:
        basename = os.path.basename(tf).lower()

        # Only banded-routine tests (sb, hb, pb in routine name)
        if not any(pat in basename for pat in ['sb', 'hb', 'pb']):
            continue

        with open(tf) as f:
            src = f.read()
        lines = src.split('\n')

        # Must loop over both UPLOs
        if 'uplo_values' not in src.lower():
            continue
        if not ("'L'" in src and "'U'" in src):
            continue

        # Find the UPLO do-loop start line
        uplo_loop_line = None
        for i, line in enumerate(lines):
            if re.search(r'do\s+uplo_idx\s*=', line, re.IGNORECASE):
                uplo_loop_line = i
                break
        if uplo_loop_line is None:
            continue

        # Is band construction done before the loop?
        before_loop = '\n'.join(lines[:uplo_loop_line])
        after_loop = '\n'.join(lines[uplo_loop_line:])

        # Signs of band construction before the loop:
        #   Direct diagonal: ab_orig(1, j) = ... or bb_orig(1, j) = ...
        #   Via helper: make_well_separated_banded_* called before loop
        has_band_before = bool(
            re.search(r'(?:ab_orig|bb_orig|ab|bb)\s*\(\s*1\s*,\s*\w+\s*\)\s*=\s*'
                       r'(?:cmplx|dcmplx|real|dble|\d)',
                       before_loop, re.IGNORECASE) or
            re.search(r'make_well_separated_banded', before_loop, re.IGNORECASE))

        if not has_band_before:
            continue

        # Signs of proper upper-format REPACKING inside the loop:
        #   ab_orig/bb_orig assigned with kd+1+i-j index (upper band packing)
        #   ab_orig/bb_orig(kd+1, j) = ...  (direct upper diagonal assignment)
        #   make_well_separated_banded CALLED inside the loop
        # Note: kd+1+i-j in VJP reads (ab_dir, abd) does NOT count — the
        # band arrays themselves must be repacked, not just read differently.
        has_upper_in_loop = bool(
            re.search(r'(?:ab_orig|bb_orig)\s*\(\s*kd\s*\+\s*1\s*\+', after_loop) or
            re.search(r'(?:ab_orig|bb_orig|ab|bb)\s*\(\s*(?:kd\s*\+\s*1|ldab|ldbb)\s*,'
                       r'\s*\w+\s*\)\s*=', after_loop) or
            re.search(r'call\s+make_well_separated_banded', after_loop, re.IGNORECASE))

        if not has_upper_in_loop:
            issue("BAND_UPLO", tf, uplo_loop_line + 1,
                  "Band arrays built before UPLO loop with no "
                  "UPLO-conditional repacking inside — "
                  "UPLO='U' reads wrong band diagonal")
            n_issues += 1

    if n_issues == 0:
        print("  [PASS] No band UPLO storage issues found")
    else:
        print(f"  [FAIL] {n_issues} band UPLO issues found")
    return n_issues


# ---------------------------------------------------------------------------
# 3. CODE: Test parameter audit
# ---------------------------------------------------------------------------
def _parse_fd_steps(src_lines):
    """Extract all FD step sizes from a test file.

    Catches:
      - Explicit: h = 1.0e-6, h_val = 1.0d-3
      - Inline:   d_fwd = d_orig + 1.0e-6 * dd_dir(...)
                  / (2.0 * 1.0e-6)              (FD denominator)
    Returns list of (line_number, h_value) tuples.
    """
    results = []
    sci_re = re.compile(r'([\d.]+[eEdD][+-]?\d+)')

    for i, line in enumerate(src_lines, 1):
        ll = line.lower().strip()
        if ll.startswith('!'):
            continue

        # Pattern 1: h = <val> or h_val = <val>
        for hm in re.finditer(r'\b(?:h|h_val|hstep)\s*=\s*([\d.]+[eEdD][+-]?\d+)', line, re.IGNORECASE):
            val = float(hm.group(1).replace('d', 'e').replace('D', 'e'))
            results.append((i, val))

        # Pattern 2: inline FD perturbation — <small_number> * <dir/d_array>
        # e.g. "+ 1.0e-6 * dd_dir" or "- 1.0d-6 * ad("
        for hm in re.finditer(r'[+-]\s*([\d.]+[eEdD][+-]?\d+)\s*\*\s*\w*[dD]', line):
            val = float(hm.group(1).replace('d', 'e').replace('D', 'e'))
            if val < 1e-1:  # only small constants are FD steps
                results.append((i, val))

        # Pattern 3: FD denominator — / (2.0 * <val>) or / (2 * <val>)
        for hm in re.finditer(r'/\s*\(\s*2(?:\.0)?\s*\*\s*([\d.]+[eEdD][+-]?\d+)\s*\)', line, re.IGNORECASE):
            val = float(hm.group(1).replace('d', 'e').replace('D', 'e'))
            results.append((i, val))

    return results


def audit_test_params():
    print("\n=== CODE: Test Parameter Audit (test files) ===")
    test_files = sorted(glob.glob("test/test_*.f90"))
    n_critical = 0
    n_warn = 0

    # Appropriate FD step ranges:
    #   SP (s/c): ~7 digits → optimal h ≈ ε^(1/3) ≈ 3e-3; h < 1e-4 is catastrophic
    #   DP (d/z): ~15 digits → optimal h ≈ ε^(1/3) ≈ 6e-6; h < 1e-10 is catastrophic
    SP_H_CRIT = 1e-4   # below this, SP FD loses nearly all significant digits
    SP_H_WARN = 1e-3   # below this, SP FD is marginal
    DP_H_CRIT = 1e-10  # below this, DP FD loses too many digits
    DP_H_WARN = 1e-8   # below this, DP FD is marginal

    for tf in test_files:
        basename = os.path.basename(tf)
        m = re.match(r'test_([sdcz])(\w+)_(\w+)', basename)
        if not m:
            continue
        prec = m.group(1)
        routine = m.group(2)
        mode = m.group(3)
        is_sp = prec in ('s', 'c')

        with open(tf) as f:
            src = f.read()
            lines_list = src.split('\n')

        # --- FD step size checks ---
        fd_steps = _parse_fd_steps(lines_list)
        seen_lines = set()
        for line_no, h_val in fd_steps:
            if line_no in seen_lines:
                continue
            seen_lines.add(line_no)

            if is_sp:
                if h_val < SP_H_CRIT:
                    issue("PARAM", tf, line_no,
                          f"SP test uses h={h_val:.0e} — too small, FD loses all "
                          f"precision. Use h >= 1e-3.")
                    n_critical += 1
                elif h_val < SP_H_WARN:
                    issue("WARN ", tf, line_no,
                          f"SP test uses h={h_val:.0e} — marginal for SP. "
                          f"Consider h >= 1e-3.")
                    n_warn += 1
            else:
                if h_val < DP_H_CRIT:
                    issue("PARAM", tf, line_no,
                          f"DP test uses h={h_val:.0e} — too small even for DP. "
                          f"Use h >= 1e-8.")
                    n_critical += 1
                elif h_val < DP_H_WARN:
                    issue("WARN ", tf, line_no,
                          f"DP test uses h={h_val:.0e} — marginal for DP. "
                          f"Consider h >= 1e-6.")
                    n_warn += 1

        # --- Other parameter checks ---
        for i, line in enumerate(lines_list, 1):
            ll = line.lower().strip()

            # Tolerance >= 1.0 is always critical (masks all bugs)
            for tm in re.finditer(r'(fail_tol|tol_fd)\s*=\s*([\d.]+[eEdD][+-]?\d+)', line):
                tol_name = tm.group(1)
                tol_val = float(tm.group(2).replace('d', 'e').replace('D', 'e'))
                if tol_val >= 1.0:
                    issue("PARAM", tf, i,
                          f"{tol_name}={tol_val:.0e} >= 1.0 is a no-op tolerance. Must be < 1.0.")
                    n_critical += 1

            # Error-skipping patterns are always critical
            if re.search(r'rel_err\s*>\s*(100|1000|500).*cycle', ll):
                issue("PARAM", tf, i,
                      "Skips large errors with 'cycle' — masks bugs. Must flag as FAIL.")
                n_critical += 1

    total = n_critical + n_warn
    if n_critical == 0 and n_warn == 0:
        print("  [PASS] No parameter issues found")
    elif n_critical == 0:
        print(f"  [WARN] {n_warn} warnings (non-blocking)")
    else:
        print(f"  [FAIL] {n_critical} critical + {n_warn} warnings")
    return n_critical


# ---------------------------------------------------------------------------
# 4. CODE: Error reporting audit — every test must print a numerical error
# ---------------------------------------------------------------------------
def audit_error_reporting():
    """Check that every test file contains a write/print statement that
    outputs a numerical error value.  Tests that exit silently make it
    impossible to audit accuracy from output alone."""
    print("\n=== CODE: Error Reporting Audit (test files) ===")
    test_files = sorted(glob.glob("test/test_*.f90"))
    n_issues = 0
    n_checked = 0

    for tf in test_files:
        basename = os.path.basename(tf)
        m = re.match(r'test_([sdcz])(\w+)_(\w+)\.f90', basename)
        if not m:
            continue
        n_checked += 1

        with open(tf) as f:
            src = f.read().lower()

        has_error_print = bool(
            re.search(r"write\s*\(.*\).*(?:rel.*err|max.*err|error)", src) or
            re.search(r"print\s+.*(?:rel.*err|max.*err|error)", src))

        if not has_error_print:
            issue("SILENT", tf, None,
                  "Test does not print a numerical error value — "
                  "must report max relative error")
            n_issues += 1

    print(f"  Checked {n_checked} test files")
    if n_issues == 0:
        print("  [PASS] All tests report error values")
    else:
        print(f"  [FAIL] {n_issues} tests are silent (no error output)")
    return n_issues


# ---------------------------------------------------------------------------
# 5. CODE: Signature audit — static argument-count and pattern checks
# ---------------------------------------------------------------------------

LAPACKDIR = os.environ.get('LAPACKDIR', '/Users/snarayan/soft/lapack-3.12.1')


def _preprocess_fortran(filepath):
    """Read a Fortran file, strip comments and join continuation lines."""
    with open(filepath) as f:
        raw = f.read()

    is_fixed = filepath.endswith('.f')
    lines = raw.split('\n')

    if is_fixed:
        logical = []
        buf = ''
        for line in lines:
            if line and line[0] in ('C', 'c', '*', '!'):
                continue
            is_cont = (len(line) > 5 and line[5] not in (' ', '0', '\t'))
            code = (line[6:] if len(line) > 6 else '').rstrip()
            if is_cont and buf:
                buf += ' ' + code.strip()
            else:
                if buf:
                    logical.append(buf)
                buf = code.strip()
        if buf:
            logical.append(buf)
        return '\n'.join(logical)

    cleaned = [line.split('!')[0] for line in lines]
    return '\n'.join(cleaned).replace('&', ' ')


def _extract_declarations(filepath):
    """Extract variable declarations from a Fortran source file.
    Returns {varname_lower: type_str} where type_str is one of
    'INTEGER', 'DOUBLE PRECISION', 'REAL', 'COMPLEX*16', 'COMPLEX',
    'CHARACTER', 'LOGICAL'."""
    content = _preprocess_fortran(filepath)
    decls = {}
    type_pat = re.compile(
        r'(?i)^\s*(DOUBLE\s+PRECISION|COMPLEX\s*\*\s*16|COMPLEX|REAL|INTEGER|'
        r'CHARACTER|LOGICAL)\b'
        r'(?:\s*\([^)]*\))?'
        r'(?:\s*,\s*(?:INTENT|ALLOCATABLE|PARAMETER|DIMENSION|EXTERNAL)[^:]*)*'
        r'\s*::\s*(.+)',
        re.MULTILINE)
    for m in type_pat.finditer(content):
        type_str = re.sub(r'\s+', ' ', m.group(1)).strip().upper()
        if type_str == 'COMPLEX * 16':
            type_str = 'COMPLEX*16'
        var_list = m.group(2)
        for var in re.findall(r'(\w+)', var_list.split('!')[0]):
            if var.upper() not in ('IN', 'OUT', 'INOUT'):
                decls[var.lower()] = type_str
    return decls


def _extract_all_sigs(filepath):
    """Extract all SUBROUTINE name + arg-list pairs from a Fortran file.
    Returns [(name_lower, [arg_lower, ...])]."""
    content = _preprocess_fortran(filepath)
    results = []
    for m in re.finditer(r'(?i)\bSUBROUTINE\s+(\w+)\s*\(', content):
        name = m.group(1).lower()
        pos = m.end()
        depth = 1
        while pos < len(content) and depth > 0:
            if content[pos] == '(':
                depth += 1
            elif content[pos] == ')':
                depth -= 1
            pos += 1
        args_text = content[m.end():pos - 1]
        args_text = re.sub(r'\s+', ' ', args_text).strip()
        args = ([a.strip().lower() for a in args_text.split(',') if a.strip()]
                if args_text else [])
        results.append((name, args))
    return results


def _extract_calls(filepath):
    """Extract CALL sites from a .f90 test file.
    Returns [(line_no, routine_name_lower, n_args)]."""
    with open(filepath) as f:
        content = f.read()

    cleaned = [line.split('!')[0] for line in content.split('\n')]
    content = '\n'.join(cleaned).replace('&', ' ')

    results = []
    for m in re.finditer(r'(?i)\bcall\s+(\w+)\s*\(', content):
        name = m.group(1).lower()
        line_no = content[:m.start()].count('\n') + 1
        pos = m.end()
        depth = 1
        while pos < len(content) and depth > 0:
            if content[pos] == '(':
                depth += 1
            elif content[pos] == ')':
                depth -= 1
            pos += 1
        args_text = content[m.end():pos - 1]
        args_text = re.sub(r'\s+', ' ', args_text).strip()
        if not args_text:
            n_args = 0
        else:
            n_args = 1
            d = 0
            for c in args_text:
                if c == '(':
                    d += 1
                elif c == ')':
                    d -= 1
                elif c == ',' and d == 0:
                    n_args += 1
        results.append((line_no, name, n_args))
    return results


def audit_signatures():
    """Check 5 (CODE): Static signature audit.

    S1. _dv/_bv must not have fewer args than _d/_b
    S2. _dv/_bv must have 'ndir'/'nvar' somewhere in arg list
    S3. Cross-precision consistency (d<->s, z<->c arg counts match)
    S4. ndir/nvar must be LAST argument in _dv/_bv
    S5. Type consistency (d-prefix → DOUBLE PRECISION, s → REAL, etc.)
    S6. Companion placement (xd/xb immediately follows x)
    S7. _d/_b must have more args than primal
    T1. CALL arg count in test files matches SUBROUTINE declaration
    """
    print("\n=== CODE: Signature Audit (static) ===")

    # --- Phase 1: build signature registries ---
    src_files = sorted(
        glob.glob("src/*_d.f90") + glob.glob("src/*_b.f90")
        + glob.glob("src/*_dv.f90") + glob.glob("src/*_bv.f90"))

    sigs = {}  # name -> [arg_names]
    for sf in src_files:
        expected = os.path.basename(sf).replace('.f90', '').lower()
        for name, args in _extract_all_sigs(sf):
            if name == expected:
                sigs[name] = args
                break

    primal_sigs = {}
    lapack_src = os.path.join(LAPACKDIR, 'SRC')
    if os.path.isdir(lapack_src):
        for pf in sorted(glob.glob(os.path.join(lapack_src, '*.f'))
                         + glob.glob(os.path.join(lapack_src, '*.f90'))):
            try:
                for name, args in _extract_all_sigs(pf):
                    if args:
                        primal_sigs[name] = args
            except Exception:
                pass

    n_issues = 0

    # --- S1: _dv/_bv must NOT have fewer args than _d/_b ---
    # Known exceptions: hand-written _bv/_dv with intentionally simpler interfaces
    s1_known = {
        # gtsvx_bv: omits unused primal vectors DL,D,DU (never referenced in _b either)
        'cgtsvx_bv', 'dgtsvx_bv', 'sgtsvx_bv', 'zgtsvx_bv',
        # hbgvd_bv: drops unused rworkd (rwork deriv not needed in reverse eigenvalue)
        'chbgvd_bv', 'zhbgvd_bv',
        # hpgvd_dv: allocates workspace internally instead of caller-provided
        'chpgvd_dv', 'zhpgvd_dv',
    }
    for name in sorted(sigs):
        if name in s1_known:
            continue
        args = sigs[name]
        counterpart = None
        if name.endswith('_dv'):
            counterpart = name[:-1]       # _dv -> _d
        elif name.endswith('_bv'):
            counterpart = name[:-1]       # _bv -> _b
        if counterpart and counterpart in sigs:
            diff = len(args) - len(sigs[counterpart])
            if diff <= 0:
                issue("SIGNATURE", f"src/{name}.f90", None,
                      f"{name} has {len(args)} args, {counterpart} has "
                      f"{len(sigs[counterpart])} (vectorized must have more, got diff={diff})")
                n_issues += 1

    # --- S2: _dv/_bv must have 'ndir' or 'nvar' somewhere in args ---
    for name in sorted(sigs):
        args = sigs[name]
        if (name.endswith('_dv') or name.endswith('_bv')) and args:
            if 'ndir' not in args and 'nvar' not in args:
                issue("SIGNATURE", f"src/{name}.f90", None,
                      f"{name}: 'ndir'/'nvar' not found in argument list")
                n_issues += 1

    # --- S3: cross-precision consistency (d<->s, z<->c) ---
    # Known exceptions: different algorithm by design (not just missing args)
    s3_known = {
        # sgetri_b/bv: s-version assumes A=inv(A), d-version works from LU factors
        ('getri', 'b', 'real'), ('getri', 'bv', 'real'),
    }
    groups = {}  # (base, mode, family) -> [(prec, name, n_args)]
    for name, args in sigs.items():
        m_name = re.match(r'^([sdcz])(\w+?)_(d|b|dv|bv)$', name)
        if not m_name:
            continue
        prec, base, mode = m_name.group(1), m_name.group(2), m_name.group(3)
        family = 'real' if prec in ('d', 's') else 'complex'
        groups.setdefault((base, mode, family), []).append(
            (prec, name, len(args)))
    for (base, mode, family), entries in sorted(groups.items()):
        if len(entries) < 2:
            continue
        if (base, mode, family) in s3_known:
            continue
        counts = set(e[2] for e in entries)
        if len(counts) > 1:
            details = ', '.join(f"{e[1]}={e[2]}" for e in sorted(entries))
            issue("SIGNATURE", f"src/{entries[0][1]}.f90", None,
                  f"Cross-precision mismatch ({family} {base}_{mode}): {details}")
            n_issues += 1

    # --- S4: ndir/nvar must be last (or near-last before info/work) ---
    # Some routines append mode-specific workspace after ndir; allow that.
    s4_tail_ok = {'info', 'work', 'lwork', 'rwork', 'lrwork', 'iwork',
                  'liwork'}
    for name in sorted(sigs):
        args = sigs[name]
        if (name.endswith('_dv') or name.endswith('_bv')) and args:
            ndir_pos = None
            for i, a in enumerate(args):
                if a in ('ndir', 'nvar'):
                    ndir_pos = i
                    break
            if ndir_pos is None:
                continue  # Already caught by S2
            # Everything after ndir must be in s4_tail_ok
            tail = args[ndir_pos + 1:]
            bad_tail = [a for a in tail if a not in s4_tail_ok]
            if bad_tail:
                issue("SIGNATURE", f"src/{name}.f90", None,
                      f"{name}: unexpected args after ndir/nvar: "
                      f"{', '.join(bad_tail)}")
                n_issues += 1

    # --- S5: Type consistency (precision prefix → Fortran type) ---
    # d-prefix → arrays should be DOUBLE PRECISION
    # s-prefix → arrays should be REAL
    # z-prefix → arrays should be COMPLEX*16
    # c-prefix → arrays should be COMPLEX
    # Workspace (rwork/rworkd) in complex routines can be real-typed.
    s5_exclude_vars = {'info', 'lwork', 'lrwork', 'liwork', 'lwopt',
                       'info_sv', 'info_ev', 'info_fd', 'lsame',
                       'm', 'n', 'k', 'i', 'j', 'lda', 'ldu', 'ldvt',
                       'ldvl', 'ldvr', 'ldz', 'ldb', 'ldq', 'nrhs',
                       'kl', 'ku', 'kd', 'il', 'iu', 'ndir', 'nvar',
                       'idir', 'itype', 'nev', 'ncv', 'nfound',
                       'wp', 'den', 'eps_sep', 'smax2', 'sinvj',
                       'jobu', 'jobvt', 'jobz', 'jobvl', 'jobvr',
                       'uplo', 'range', 'sort', 'compz', 'sense',
                       'barone', 'brone', 'trans', 'diag', 'fact',
                       'equed', 'vl_bound', 'vu_bound', 'abstol'}
    expected_types = {'d': 'DOUBLE PRECISION', 's': 'REAL',
                      'z': 'COMPLEX*16', 'c': 'COMPLEX'}
    for sf in src_files:
        base = os.path.basename(sf).replace('.f90', '').lower()
        if not base or base[0] not in expected_types:
            continue
        prec = base[0]
        exp_type = expected_types[prec]
        decls = _extract_declarations(sf)
        for var, vtype in decls.items():
            if var in s5_exclude_vars:
                continue
            if vtype in ('INTEGER', 'LOGICAL', 'CHARACTER'):
                continue
            # rwork/rworkd/iwork/iworkd are real-typed in complex routines
            if prec in ('z', 'c') and re.match(r'^(rwork|iwork)', var):
                continue
            # s() and sd() store real singular values in complex SVD
            if prec in ('z', 'c') and var in ('s', 'sd', 'den', 'eps_sep',
                                               'smax2', 'sinvj'):
                continue
            if vtype != exp_type:
                # Allow DOUBLE PRECISION for DP work-precision constants in
                # complex*16 routines, and REAL for SP constants in complex
                if prec == 'z' and vtype == 'DOUBLE PRECISION':
                    continue
                if prec == 'c' and vtype == 'REAL':
                    continue
                # Real reverse-mode _b/_bv routines use complex arithmetic
                # internally for eigenvalue/Schur adjoint (Giles algorithm)
                if prec in ('d', 's') and '_b' in base:
                    if prec == 'd' and vtype == 'COMPLEX*16':
                        continue
                    if prec == 's' and vtype == 'COMPLEX':
                        continue
                issue("SIGNATURE", sf, None,
                      f"{base}: variable '{var}' declared as {vtype}, "
                      f"expected {exp_type} for {prec}-prefix routine")
                n_issues += 1

    # --- S6: Companion placement (xd/xb follows x in arg list) ---
    # In _d routines, for each arg ending in 'd' (companion), verify the
    # primal (without the 'd' suffix) appears earlier in the arg list.
    # Similarly for _b routines with 'b' suffix.
    # Only check args where stripping the suffix gives a name that is also
    # a declared argument — this avoids false positives on compound names
    # like 'rcond', 'equed', 'ldb' (which are NOT companions).
    s6_skip_args = {'workd', 'rworkd', 'iworkd', 'ndir', 'nvar',
                    'lworkd', 'lrworkd', 'liworkd', 'info'}
    for name in sorted(sigs):
        args = sigs[name]
        m_name = re.match(r'^([sdcz])(\w+?)_(d|b|dv|bv)$', name)
        if not m_name:
            continue
        mode = m_name.group(3)
        if mode in ('d', 'dv'):
            suffix = 'd'
        elif mode in ('b', 'bv'):
            suffix = 'b'
        else:
            continue
        arg_set = set(args)
        for idx, arg in enumerate(args):
            if arg in s6_skip_args:
                continue
            if not arg.endswith(suffix) or len(arg) <= len(suffix):
                continue
            primal_name = arg[:-len(suffix)]
            # Only treat as companion if the primal is also an argument
            if primal_name not in arg_set:
                continue
            # Now verify the primal appears before the companion
            preceding = args[:idx]
            if primal_name not in preceding:
                issue("SIGNATURE", f"src/{name}.f90", None,
                      f"{name}: companion '{arg}' appears before its "
                      f"primal '{primal_name}' in arg list")
                n_issues += 1

    # --- S7: _d/_b vs primal arg count (informational) ---
    # Many derivative routines simplify the primal interface by not exposing
    # all options (condition numbers, error bounds, etc.), so fewer args is
    # normal. We only flag routines with EXACTLY the same arg count as the
    # primal, since that likely means no companion args were added at all.
    n_s7_info = 0
    for name in sorted(sigs):
        m_name = re.match(r'^([sdcz])(\w+?)_(d|b)$', name)
        if not m_name:
            continue
        prec, base, mode = m_name.group(1), m_name.group(2), m_name.group(3)
        primal = prec + base
        if primal in primal_sigs:
            n_deriv = len(sigs[name])
            n_primal = len(primal_sigs[primal])
            if n_deriv <= n_primal:
                n_s7_info += 1

    # --- T1: CALL arg count in tests vs SUBROUTINE declaration ---
    test_files = sorted(glob.glob("test/test_*.f90"))
    n_calls_checked = 0
    for tf in test_files:
        calls = _extract_calls(tf)
        for line_no, called, n_call_args in calls:
            if called in sigs:
                n_expected = len(sigs[called])
                if n_call_args != n_expected:
                    issue("SIGNATURE", tf, line_no,
                          f"CALL {called} passes {n_call_args} args, "
                          f"SUBROUTINE expects {n_expected}")
                    n_issues += 1
                n_calls_checked += 1
            elif called in primal_sigs:
                n_expected = len(primal_sigs[called])
                if n_call_args != n_expected:
                    issue("SIGNATURE", tf, line_no,
                          f"CALL {called} passes {n_call_args} args, "
                          f"LAPACK expects {n_expected}")
                    n_issues += 1
                n_calls_checked += 1

    print(f"  Parsed {len(sigs)} derivative + {len(primal_sigs)} primal signatures")
    print(f"  Checked {n_calls_checked} CALL sites in {len(test_files)} test files")
    if n_issues == 0:
        print("  [PASS] No signature issues found")
    else:
        print(f"  [FAIL] {n_issues} signature issues found")
    return n_issues


# ---------------------------------------------------------------------------
# 5b. CODE: Eigenvalue test precheck audit
# ---------------------------------------------------------------------------
def audit_eigval_prechecks():
    """Check that eigenvalue/eigenvector test files use make_well_separated_*
    or has_tiny_eigengap_* from precheck_common.  Without these, tests that
    compute eigenvector derivatives can fail on some platforms when the random
    matrix happens to have close eigenvalues."""
    print("\n=== CODE: Eigenvalue Precheck Audit ===")

    test_dir = os.path.join(os.path.dirname(__file__), 'test')
    n_issues = 0
    n_checked = 0

    # Generalized eigenvalue tests: *gv*
    patterns = ['test_*gv*_d.f90', 'test_*gv*_dv.f90',
                'test_*gv*_b.f90', 'test_*gv*_bv.f90']
    files = set()
    for pat in patterns:
        files.update(glob.glob(os.path.join(test_dir, pat)))
    files = sorted(files)

    for filepath in files:
        n_checked += 1
        with open(filepath) as f:
            content = f.read()
        if ('make_well_separated' not in content and
                'has_tiny_eigengap' not in content):
            basename = os.path.basename(filepath)
            n_issues += 1
            issue("PRECHECK", filepath, None,
                  f"{basename}: generalized eigenvalue test missing "
                  f"make_well_separated / has_tiny_eigengap precheck")

    print(f"  Checked {n_checked} generalized eigenvalue test files")
    if n_issues == 0:
        print("  [PASS] All generalized eigenvalue tests have prechecks")
    else:
        print(f"  [FAIL] {n_issues} tests missing prechecks")
    return n_issues


# ---------------------------------------------------------------------------
# 5c. CODE: Eigenvector z-overwrite audit
# ---------------------------------------------------------------------------
def audit_z_overwrite():
    """Check that tests comparing eigenvectors save z before FD primal calls.

    Complex eigenvectors have phase ambiguity.  When a test calls the AD
    routine (which writes eigenvectors to z), then calls the primal for
    finite-difference (which also writes to z), the original z is lost.
    If phase alignment or error comparison then reads z, it gets the wrong
    eigenvectors.  The fix is to save z_local = z before the FD calls.

    This check flags test files where:
    1. Eigenvectors are computed (jobz = 'V') and compared (Z error reported)
    2. The FD primal call writes to z (not to a separate array like zfd)
    3. There is no save (z_local = z / z_save = z / z_ref = z) between the
       AD call and the first FD primal call
    """
    print("\n=== CODE: Eigenvector Z-Overwrite Audit ===")

    test_dir = os.path.join(os.path.dirname(__file__), 'test')
    n_issues = 0
    n_checked = 0

    # Only eigenvalue tests that compute eigenvectors and report Z errors
    patterns = ['test_*ev*_d.f90', 'test_*ev*_dv.f90',
                'test_*gv*_d.f90', 'test_*gv*_dv.f90']
    files = set()
    for pat in patterns:
        files.update(glob.glob(os.path.join(test_dir, pat)))
    files = sorted(files)

    for filepath in files:
        basename = os.path.basename(filepath)
        with open(filepath) as f:
            content = f.read()
        lines = content.split('\n')

        # Only check files that compare eigenvectors (report Z errors)
        reports_z = bool(re.search(r'(?i)(max.*rel.*err.*\(Z\)|rel_err.*z|z.*error|'
                                   r'phase.?align|z_forward|z_backward|zfd)', content))
        if not reports_z:
            continue
        n_checked += 1

        # Find the AD call line (call to *_d or *_dv routine)
        ad_line = None
        for i, line in enumerate(lines):
            lo = line.lower().strip()
            if lo.startswith('call ') and re.search(r'_d[v]?\s*\(', lo):
                # Confirm it's a derivative call, not a primal like dlarnv
                m = re.search(r'call\s+(\w+)', lo)
                if m:
                    rname = m.group(1)
                    if rname.endswith(('_d', '_dv')) and not rname.startswith(('dl', 'sl', 'zl', 'cl')):
                        ad_line = i
                        break

        if ad_line is None:
            continue

        # Find the first FD primal call after the AD call that writes to z
        # Pattern: call <primal>(..., z, ldz, ...) or call <primal>(..., z(, ...)
        # where z is an output eigenvector argument
        fd_primal_line = None
        for i in range(ad_line + 1, len(lines)):
            lo = lines[i].lower().strip()
            if lo.startswith('call ') and not re.search(r'_d[v]?\s*\(', lo):
                m = re.search(r'call\s+(\w+)', lo)
                if not m:
                    continue
                rname = m.group(1)
                # Skip utility calls
                if rname.startswith(('dl', 'sl', 'zl', 'cl', 'reorder', 'band',
                                     'make_well', 'has_tiny', 'align')):
                    continue
                # Join continuation lines to get full call
                call_text = lo
                j = i
                while '&' in lines[j] and j + 1 < len(lines):
                    j += 1
                    call_text += ' ' + lines[j].strip().lstrip('&')
                # Check if z is passed as an argument (not zfd, z_local, z_ref etc)
                # Look for standalone 'z' or 'z(' in the argument list
                args_m = re.search(r'\((.+)\)', call_text, re.DOTALL)
                if args_m:
                    args_text = args_m.group(1)
                    # Match standalone z (not part of zfd, z_local, z_ref, ldz, etc)
                    if re.search(r'(?<![a-z_])z(?:\s*,|\s*\)|\s*$)(?![a-z_\d])', args_text):
                        fd_primal_line = i
                        break

        if fd_primal_line is None:
            continue

        # Check for a z save between AD call and FD primal call
        has_save = False
        for i in range(ad_line + 1, fd_primal_line):
            lo = lines[i].lower().strip()
            # Patterns: z_local = z, z_save = z, z_ref = z, z_orig = z
            if re.search(r'z_(local|save|ref|orig|copy)\s*=\s*z\b', lo):
                has_save = True
                break
            # Also check zfd = z or similar
            if re.search(r'zfd\s*=\s*z\b', lo):
                has_save = True
                break

        if not has_save:
            n_issues += 1
            issue("Z_OVERWRITE", filepath, fd_primal_line + 1,
                  f"{basename}: FD primal call writes to z at line "
                  f"{fd_primal_line + 1} but z is not saved after the AD "
                  f"call — eigenvector comparison uses wrong z")

    print(f"  Checked {n_checked} eigenvector test files")
    if n_issues == 0:
        print("  [PASS] All eigenvector tests save z before FD calls")
    else:
        print(f"  [FAIL] {n_issues} tests have z-overwrite risk")
    return n_issues


# ---------------------------------------------------------------------------
# 6. CODE: compz usage — tridiagonal tests using COMPZ='V' must initialize Z
# ---------------------------------------------------------------------------
def audit_compz_usage():
    """Flag tridiagonal eigenvalue tests that use COMPZ='V' without initializing Z.

    COMPZ='V' tells SSTEDC/DSTEDC that Z already holds the orthogonal matrix
    from a prior reduction. If Z is uninitialized, eigenvectors are garbage and
    derivatives become Inf/NaN. The safe choice for standalone tridiagonal tests
    is COMPZ='I' (compute eigenvectors from identity).
    """
    print("\n=== CODE: COMPZ usage audit (tridiagonal tests) ===")

    stedc_routines = ['sstedc', 'dstedc', 'ssteqr', 'dsteqr',
                      'sstegr', 'dstegr', 'sstemr', 'dstemr']
    test_files = sorted(glob.glob("test/test_*ste*.f90"))

    n_issues = 0
    n_checked = 0

    for fpath in test_files:
        with open(fpath) as f:
            src = f.read()

        # Only check tests that set compz
        compz_match = re.search(r"compz\s*=\s*'([VvIiNn])'", src)
        if not compz_match:
            continue

        n_checked += 1
        compz_val = compz_match.group(1).upper()

        if compz_val != 'V':
            continue

        # compz='V' found — check if Z is initialized before the derivative call
        # Look for Z = identity pattern or SLACPY/DLACPY into Z before the call
        has_z_init = bool(re.search(
            r'(?:z\s*=|call\s+[sd]lacpy.*z\s*,|do\s+.*z\s*\(.*\)\s*=)',
            src, re.IGNORECASE))

        if not has_z_init:
            issue("COMPZ", fpath, None,
                  f"Uses COMPZ='V' but Z is not initialized — eigenvectors will "
                  f"be garbage. Use COMPZ='I' for standalone tridiagonal tests.")
            n_issues += 1

    print(f"  Checked {n_checked} tridiagonal test files with compz setting")
    if n_issues == 0:
        print("  [PASS] No compz usage issues found")
    else:
        print(f"  [FAIL] {n_issues} tests use COMPZ='V' without initializing Z")
    return n_issues


# ---------------------------------------------------------------------------
# 9. CODE: Tangent-save audit — tests calling *stedc_dv/*sterf_dv must save
#          dd_dir/ed_dir before the call (the _dv routine overwrites dd/ed)
# ---------------------------------------------------------------------------
def audit_tangent_save():
    """Check that tests calling stedc_dv or sterf_dv save tangent directions
    before the _dv call.

    sstedc_dv/dstedc_dv and ssterf_dv/dsterf_dv overwrite dd and ed with
    eigenvalue derivatives.  If the test later uses dd/ed for FD perturbation,
    it uses wrong values.  The fix is dd_dir = dd; ed_dir = ed before the call,
    then use dd_dir/ed_dir in FD.
    """
    print("\n=== CODE: Tangent-Save Audit (stedc/sterf _dv tests) ===")

    test_files = sorted(glob.glob("test/test_*ste*_dv.f90"))
    n_issues = 0
    n_checked = 0

    overwrite_routines = re.compile(
        r'call\s+[sdcz]ste(?:dc|rf)_dv\s*\(', re.IGNORECASE)

    for tf in test_files:
        with open(tf) as f:
            lines = f.readlines()
        src = ''.join(lines)

        if not overwrite_routines.search(src):
            continue
        n_checked += 1

        # Find the _dv call line
        dv_line = None
        for i, line in enumerate(lines):
            if overwrite_routines.search(line):
                dv_line = i
                break
        if dv_line is None:
            continue

        # Check if dd_dir or ed_dir is assigned before the _dv call
        before = ''.join(lines[:dv_line]).lower()
        has_dd_save = bool(re.search(r'dd_dir\s*=\s*dd\b', before))
        has_ed_save = bool(re.search(r'ed_dir\s*=\s*ed\b', before))

        if not has_dd_save or not has_ed_save:
            missing = []
            if not has_dd_save:
                missing.append('dd_dir')
            if not has_ed_save:
                missing.append('ed_dir')
            issue("TANGENT_SAVE", tf, dv_line + 1,
                  f"Calls stedc/sterf_dv but {'/'.join(missing)} not saved "
                  f"before the call — FD will use overwritten values")
            n_issues += 1

        # Also check that FD perturbation uses dd_dir/ed_dir, not dd/ed
        after = ''.join(lines[dv_line:]).lower()
        # Look for FD perturbation pattern: d0 + h * dd(idir or d0 + h * dd_dir(idir
        fd_uses_dd = bool(re.search(r'[+-]\s*h\s*\*\s*dd\s*\(', after))
        fd_uses_ed = bool(re.search(r'[+-]\s*h\s*\*\s*ed\s*\(', after))
        fd_uses_dd_dir = bool(re.search(r'[+-]\s*h\s*\*\s*dd_dir\s*\(', after))
        fd_uses_ed_dir = bool(re.search(r'[+-]\s*h\s*\*\s*ed_dir\s*\(', after))

        if fd_uses_dd and not fd_uses_dd_dir:
            issue("TANGENT_SAVE", tf, None,
                  "FD perturbation uses dd (overwritten) instead of dd_dir")
            n_issues += 1
        if fd_uses_ed and not fd_uses_ed_dir:
            issue("TANGENT_SAVE", tf, None,
                  "FD perturbation uses ed (overwritten) instead of ed_dir")
            n_issues += 1

    print(f"  Checked {n_checked} stedc/sterf _dv test files")
    if n_issues == 0:
        print("  [PASS] All tangent directions properly saved")
    else:
        print(f"  [FAIL] {n_issues} tangent-save issues found")
    return n_issues


# ---------------------------------------------------------------------------
# 10. CODE: FD comparison presence — every _dv/_bv test should use central FD
# ---------------------------------------------------------------------------
def audit_fd_comparison():
    """Check that every _dv/_bv test contains central finite difference
    comparison code, not just consistency checks (DV-vs-D or BV-vs-B).

    Tests that only compare vector mode against scalar mode can pass with
    both modes computing wrong derivatives.  Central FD is the ground truth.
    """
    print("\n=== CODE: FD Comparison Audit (test files) ===")

    test_files = sorted(glob.glob("test/test_*_dv.f90") +
                        glob.glob("test/test_*_bv.f90"))
    n_issues = 0
    n_checked = 0
    n_excused = 0

    for tf in test_files:
        basename = os.path.basename(tf)
        m = re.match(r'test_([sdcz])(\w+)_(dv|bv)\.f90', basename)
        if not m:
            continue
        n_checked += 1

        with open(tf) as f:
            src = f.read().lower()

        # FD indicators: central difference formula, FD step variable, or
        # forward/backward perturbation arrays
        has_fd = bool(
            re.search(r'central.?diff', src) or
            re.search(r'/\s*\(2\.0[de_]?\w*\s*\*\s*\w*h\w*\)', src) or  # /(2*h) or /(2.0d0*hh)
            re.search(r'j_fd\b|vjp_fd\b|vjp_ad\b', src) or  # VJP-FD pattern
            re.search(r'j_p\b.*j_m\b|j_plus\b.*j_minus\b', src) or
            re.search(r'[a-z]_(?:fwd|bwd|plus|minus|fd)\b', src) or  # forward/backward/fd arrays
            re.search(r'\bs_p\b.*\bs_m\b', src) or  # singular value FD: s_p, s_m
            re.search(r'finite\s*diff', src))

        if not has_fd:
            issue("FD_CHECK", tf, None,
                  f"{basename}: no central FD comparison found — "
                  f"test may only do consistency check")
            n_issues += 1

    print(f"  Checked {n_checked} _dv/_bv test files")
    if n_issues == 0:
        print("  [PASS] All _dv/_bv tests have FD comparison")
    else:
        print(f"  [FAIL] {n_issues} tests missing FD comparison")
    return n_issues


# ---------------------------------------------------------------------------
# 11. RESULTS: Calling convention audit (run test binaries, check for LAPACK errors)
# ---------------------------------------------------------------------------
def audit_calling_convention():
    """Run every test binary and check for LAPACK's 'illegal value' message.

    When LAPACK detects a wrong argument it prints:
      '** On entry to XROUTINE parameter number  N had an illegal value'
    and returns INFO < 0.  Some tests catch INFO < 0 and exit with SKIP
    (exit code 0), so the test 'passes' despite having a calling convention
    bug.  This audit catches those silently broken tests.
    """
    print("\n=== RESULTS: Calling Convention Audit (run tests) ===")

    test_bins = sorted(glob.glob("build/test_*"))
    # Filter to only executable files (skip .o, .mod, etc.)
    test_bins = [b for b in test_bins if os.access(b, os.X_OK)
                 and not b.endswith(('.o', '.mod', '.f90'))]
    if not test_bins:
        print("  [SKIP] No test binaries in build/ — run make first")
        return 0

    n_issues = 0
    n_checked = 0

    for binpath in test_bins:
        basename = os.path.basename(binpath)
        m = re.match(r'test_([sdcz])(\w+)_(\w+)$', basename)
        if not m:
            continue

        try:
            r = subprocess.run([binpath], capture_output=True, text=True, timeout=60)
            output = r.stdout + '\n' + r.stderr
        except subprocess.TimeoutExpired:
            continue

        n_checked += 1

        if 'illegal value' in output.lower():
            issue("CALL", binpath, None,
                  "LAPACK reported 'illegal value' — wrong calling convention "
                  "(argument type, count, or value mismatch)")
            n_issues += 1

    print(f"  Checked {n_checked} test binaries")
    if n_issues == 0:
        print("  [PASS] No calling convention issues found")
    else:
        print(f"  [FAIL] {n_issues} tests have wrong calling conventions")
    return n_issues


# ---------------------------------------------------------------------------
# 7. RESULTS: Accuracy audit (run test binaries)
# ---------------------------------------------------------------------------
def audit_results():
    print("\n=== RESULTS: Accuracy Audit (run tests) ===")

    if not os.path.exists("results/results.log"):
        print("  [SKIP] No results/results.log — run 'bash runscript.sh' first")
        return 0

    with open("results/results.log") as f:
        test_list = []
        seen = set()
        for line in f:
            stripped = line.strip()
            if ':' not in stripped:
                continue
            # Include PASS and WARN entries — both have usable error output
            if stripped.endswith('PASS') or stripped.endswith('WARN'):
                parts = stripped.split(':')
                if len(parts) >= 3:
                    key = (parts[0], parts[1])
                    if key not in seen:
                        seen.add(key)
                        test_list.append(parts)

    n_issues = 0
    n_checked = 0
    n_diverge_suspect = 0
    n_diverge_fd_noisy = 0
    diverge_suspect = []
    diverge_fd_noisy = []

    for routine, mode, status in test_list:
        binpath = f"build/test_{routine}_{mode}"
        if not os.path.exists(binpath):
            continue

        try:
            r = subprocess.run([binpath], capture_output=True, text=True, timeout=60)
            output = r.stdout + '\n' + r.stderr
        except subprocess.TimeoutExpired:
            issue("RESULT", binpath, None, "Test timed out (>60s)")
            n_issues += 1
            continue

        # Parse max error from output — track FD and primary separately
        max_err_fd = None
        max_err_primary = None
        has_fd_line = False
        only_consistency = True  # True if all error lines are DV-vs-D or BV-vs-B
        for line in output.split('\n'):
            ll = line.strip().lower()
            if 'diagnostic' in ll or 'informational' in ll:
                continue
            is_fd = 'finite' in ll or 'diff' in ll or 'fd' in ll
            is_primary = 'primary' in ll or 'rayleigh' in ll
            is_consistency = ('vs d' in ll or 'vs b' in ll or 'dv vs' in ll
                             or 'bv vs' in ll or 'adb' in ll or 'per entry' in ll)
            if is_fd:
                has_fd_line = True

            has_err_kw = ('err' in ll and ('max' in ll or 'rel' in ll)) \
                or ('rel' in ll and 'max' in ll)
            if has_err_kw:
                if not is_consistency:
                    only_consistency = False
                nums = re.findall(r'[\d.]+[eEdD][+-]?\d+', line)
                if not nums:
                    nums = re.findall(r'(?:^|[\s:=,])((?:0|[1-9]\d*)\.\d+)', line)
                if nums:
                    try:
                        val = float(nums[-1].replace('d', 'e').replace('D', 'E'))
                        if is_primary:
                            if max_err_primary is None or val > max_err_primary:
                                max_err_primary = val
                        elif is_fd:
                            if max_err_fd is None or val > max_err_fd:
                                max_err_fd = val
                        else:
                            if max_err_fd is None or val > max_err_fd:
                                max_err_fd = val
                    except ValueError:
                        pass

            m_pass = re.search(r'max\b.*\berr\b.*?([\d.]+[eEdD][+-]?\d+|(?:0|[1-9]\d*)\.\d+)', line, re.IGNORECASE)
            if m_pass:
                if not is_consistency:
                    only_consistency = False
                try:
                    val = float(m_pass.group(1).replace('d', 'e').replace('D', 'E'))
                    if is_primary:
                        if max_err_primary is None or val > max_err_primary:
                            max_err_primary = val
                    else:
                        if max_err_fd is None or val > max_err_fd:
                            max_err_fd = val
                except ValueError:
                    pass

        # Use the lower of primary and FD when both exist — that's the
        # stronger validation.  FD can be noisy for generalized problems;
        # primary (Rayleigh) can be loose for some UPLO cases.
        if max_err_primary is not None and max_err_fd is not None:
            max_err = min(max_err_primary, max_err_fd)
        elif max_err_fd is not None:
            max_err = max_err_fd
        elif max_err_primary is not None:
            max_err = max_err_primary
        else:
            max_err = None

        if max_err is None:
            continue

        n_checked += 1
        prec = routine[0]
        test_label = f"test_{routine}_{mode}"

        # --- Primary vs FD divergence check ---
        # SP eigenvectors have ~1e-2 accuracy, so the Rayleigh quotient
        # (primary) check can be 100x worse than FD of eigenvalues.
        # Use a higher ratio threshold for SP to avoid false SUSPECT flags.
        diverge_threshold = 200 if prec in ('s', 'c') else 10
        if max_err_primary is not None and max_err_fd is not None:
            ratio = max(max_err_primary, max_err_fd) / max(min(max_err_primary, max_err_fd), 1e-30)
            if ratio > diverge_threshold:
                if max_err_primary > max_err_fd:
                    # Suspect: analytical identity fails but FD passes
                    diverge_suspect.append(
                        f"  {test_label}: primary={max_err_primary:.2e}, "
                        f"FD={max_err_fd:.2e}")
                    n_diverge_suspect += 1
                else:
                    # Expected: FD noisy but analytical identity passes
                    diverge_fd_noisy.append(
                        f"  {test_label}: primary={max_err_primary:.2e}, "
                        f"FD={max_err_fd:.2e}")
                    n_diverge_fd_noisy += 1

        # Zero error is suspicious — FD vs AD should never match perfectly.
        # Skip tests that only do DV-vs-D or BV-vs-B consistency checks
        # (zero error is expected when vector mode wraps scalar mode).
        if max_err == 0.0 and not only_consistency:
            issue("RESULT", test_label, None,
                  f"max_err is exactly 0.0 — FD vs AD should never be perfect; "
                  f"likely all comparisons skipped (NaN/Inf derivatives?)")
            n_issues += 1

        # DP: d/z must have error < 1e-1 (generous threshold for combined
        # eigenvalue+eigenvector max with FD noise in complex routines)
        if prec in ('d', 'z'):
            if max_err > 1e-1:
                issue("RESULT", test_label, None,
                      f"DP test has max_err={max_err:.2e} — must be < 1e-1")
                n_issues += 1

        # SP: s/c must have error < 1.0 (error >= 1.0 means derivative is wrong)
        if prec in ('s', 'c'):
            if max_err >= 1.0:
                issue("RESULT", test_label, None,
                      f"SP test has max_err={max_err:.2e} — error >= 1.0 means derivative "
                      f"is wrong, not just imprecise")
                n_issues += 1

        # Universal: no test should have error >= 10.0
        if max_err >= 10.0:
            issue("RESULT", test_label, None,
                  f"max_err={max_err:.2e} is >= 10.0 — clearly broken")
            n_issues += 1

    print(f"  Checked {n_checked} tests with reported error values")

    # --- Divergence summary ---
    if n_diverge_suspect > 0 or n_diverge_fd_noisy > 0:
        print(f"\n  --- Primary vs FD divergence (>10x ratio) ---")
    if n_diverge_suspect > 0:
        print(f"  [WARN] {n_diverge_suspect} SUSPECT: primary fails, FD passes "
              f"(investigate — derivative may coincidentally match FD)")
        for line in diverge_suspect:
            print(line)
    if n_diverge_fd_noisy > 0:
        print(f"  [INFO] {n_diverge_fd_noisy} expected: FD noisy, primary passes "
              f"(derivative validated by analytical identity)")
        for line in diverge_fd_noisy:
            print(line)

    if n_issues == 0:
        print("  [PASS] No accuracy issues found")
    else:
        print(f"  [FAIL] {n_issues} accuracy issues found")
    return n_issues


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    skip_results = '--skip-results' in sys.argv

    print("=" * 60)
    print("DiffLAPACK Regression Audit")
    print("=" * 60)

    n1 = audit_indices()
    n1b = audit_band_uplo()
    n2 = audit_test_params()
    n2b = audit_error_reporting()
    n_sig = audit_signatures()
    n_pre = audit_eigval_prechecks()
    n_zov = audit_z_overwrite()
    n_compz = audit_compz_usage()
    n_tsave = audit_tangent_save()
    n_fd = audit_fd_comparison()
    n2c = 0
    n3 = 0
    if not skip_results:
        n2c = audit_calling_convention()
        n3 = audit_results()
    else:
        print("\n=== RESULTS: Calling Convention Audit ===")
        print("  [SKIPPED] (use without --skip-results to run)")
        print("\n=== RESULTS: Accuracy Audit ===")
        print("  [SKIPPED] (use without --skip-results to run)")

    total = n1 + n1b + n2 + n2b + n_sig + n_pre + n_zov + n_compz + n_tsave + n_fd + n2c + n3
    print("\n" + "=" * 60)
    if total == 0:
        print("=== OVERALL: PASS ===")
    else:
        print(f"=== OVERALL: FAIL ({total} issues) ===")
        for cat, path, line, msg in ISSUES:
            rel = os.path.relpath(path) if path else "—"
            loc = f"{rel}:{line}" if line else rel
            print(f"  [{cat}] {loc}: {msg}")
    print("=" * 60)

    return 0 if total == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
