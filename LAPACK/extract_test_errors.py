#!/usr/bin/env python3
"""Extract max relative error from each DiffLAPACK test binary.

Usage:
    python3 extract_test_errors.py [--json output.json]

Runs every test binary in build/ (or only those listed in results/results.log)
and parses the error values from each test's stdout. Outputs JSON suitable for
the test results artifact.

Error Extraction Strategy:
  Test outputs use many different error reporting formats. We separate values
  into PRIMARY (summary lines) and FALLBACK (per-direction debug lines).
  Primary is preferred when available.

  - "diagnostic" labeled values are skipped when "Rayleigh" values exist
    (Rayleigh is the actual accuracy check; FD diagnostic is for reference only)
  - "max_err_w/z=" on "idir=" lines are fallback (per-direction debug), since
    some tests also print summary "Max rel error (W/Z):" lines
  - "icase/idir, LABEL: <int> <float>" — the float after the int is the value
    (the int is the case/direction number, NOT the error)
"""

import subprocess, re, json, os, sys, argparse
import concurrent.futures

F = r'([0-9]+(?:\.[0-9]*)?(?:[eE][+-]?\d+)?)'

CATEGORIES = {
    'Linear Systems': ['gesv', 'gesvx', 'gbsv', 'gbsvx', 'gtsv', 'gtsvx', 'posv', 'posvx',
                       'ppsv', 'ppsvx', 'pbsv', 'pbsvx', 'ptsv', 'ptsvx', 'sysv', 'sysvx',
                       'hesv', 'hesvx', 'spsv', 'spsvx', 'hpsv', 'hpsvx', 'trtrs', 'getrs', 'potrs'],
    'Factorizations': ['getrf', 'potrf', 'pptrf', 'sytrf', 'hetrf', 'sptrf', 'hptrf'],
    'Inversions': ['getri', 'potri', 'pptri', 'sytri', 'hetri', 'sptri', 'hptri', 'trtri'],
    'Least Squares': ['gels', 'gelsd', 'gelss', 'gelst', 'gelsy'],
    'SVD': ['gesdd', 'gesvd'],
    'Nonsymmetric Eigenvalue': ['gees', 'geesx', 'geev', 'geevx'],
    'Symmetric Eigenvalue': ['syev', 'syevd', 'syevr', 'syevx', 'heev', 'heevd', 'heevr', 'heevx',
                             'sbev', 'sbevd', 'sbevx', 'hbev', 'hbevd', 'hbevx',
                             'spev', 'spevd', 'spevx', 'hpev', 'hpevd', 'hpevx',
                             'stev', 'stevd', 'stevx', 'sterf', 'steqr', 'stedc',
                             'stegr', 'stemr', 'stebz', 'stein', 'pteqr'],
    'Generalized Eigenvalue': ['sygv', 'sygvd', 'sygvx', 'hegv', 'hegvd', 'hegvx',
                               'sbgv', 'sbgvd', 'sbgvx', 'hbgv', 'hbgvd', 'hbgvx',
                               'spgv', 'spgvd', 'spgvx', 'hpgv', 'hpgvd', 'hpgvx'],
}

def get_category(routine):
    base = routine[1:]
    for cat, bases in CATEGORIES.items():
        if base in bases:
            return cat
    return 'Other'

def extract_max_err(output):
    primary = None
    fallback = None

    def upd_primary(val_str):
        nonlocal primary
        try:
            v = float(val_str)
            if primary is None or v > primary:
                primary = v
        except ValueError:
            pass

    def upd_fallback(val_str):
        nonlocal fallback
        try:
            v = float(val_str)
            if fallback is None or v > fallback:
                fallback = v
        except ValueError:
            pass

    has_rayleigh = 'Rayleigh' in output

    for line in output.split('\n'):
        s = line.strip()
        if not s:
            continue

        if has_rayleigh and 'diagnostic' in s.lower():
            continue

        # "icase/idir, LABEL: <int> <float>"
        m = re.match(r'(?:icase|idir)\b.*?:\s*\d+\s+' + F, s, re.I)
        if m:
            upd_primary(m.group(1)); continue

        # "Max [err] |...| [per entry]: <float>"
        m = re.search(r'[Mm]ax\s*(?:err\s*)?\|[^|]+\|\s*(?:per\s+entry)?\s*:\s*' + F, s)
        if m:
            upd_primary(m.group(1)); continue

        # Per-direction debug: "max_err_w= <float>" or "max_err_z= <float>"
        if re.search(r'max_err_[wz]', s, re.I):
            for m in re.finditer(r'max_err_[wz]\s*=\s*' + F, s, re.I):
                upd_fallback(m.group(1))
            continue

        # Skip finite-diff summary lines entirely (FD error is noisy for band problems;
        # the reliable primary error is reported separately)
        if re.search(r'finite.diff', s, re.I):
            continue

        # "max_rel_err = <float>" or "max rel err: <float>"
        m = re.search(r'max[_\s]+rel[_\s]+err(?:or)?\s*[=:]\s*' + F, s, re.I)
        if m:
            upd_primary(m.group(1)); continue

        # "max relative error (...) = <float>"
        m = re.search(r'max(?:imum)?\s+rel(?:ative)?\s+err(?:or)?\s*(?:\([^)]*\))?\s*=\s*' + F, s, re.I)
        if m:
            upd_primary(m.group(1)); continue

        # "Max [rel[ative]] err[or] (...): <float>"
        m = re.search(r'[Mm]ax(?:imum)?\s+(?:rel(?:ative)?\s+)?err(?:or)?\s*(?:\([^)]*\))?\s*:\s*' + F, s)
        if m:
            upd_primary(m.group(1)); continue

        # "Max rel err/error LABEL: <float>"
        m = re.search(r'[Mm]ax\s+rel(?:ative)?\s+err(?:or)?\s+[^:=]+:\s*' + F, s)
        if m:
            upd_primary(m.group(1)); continue

        # "Maximum relative error (...): <float>"
        m = re.search(r'[Mm]aximum\s+relative\s+error\s*(?:\([^)]*\))?\s*:\s*' + F, s)
        if m:
            upd_primary(m.group(1)); continue

        # "Relative error (...): <float>"
        m = re.search(r'[Rr]elative\s+error\s*(?:\([^)]*\))?\s*:\s*' + F, s)
        if m:
            upd_primary(m.group(1)); continue

        # "rel_err= <float>"
        m = re.search(r'rel_err\s*=\s*' + F, s, re.I)
        if m:
            upd_primary(m.group(1)); continue

        # "(max rel err <float>)"
        m = re.search(r'\(max\s+rel\s+err\s+' + F + r'\s*\)', s, re.I)
        if m:
            upd_primary(m.group(1)); continue

        # "Rel err VJP: <float>" / "rel err: <float>"
        m = re.search(r'[Rr]el\s+err(?:\s+\w+)*\s*:\s*' + F, s)
        if m:
            upd_primary(m.group(1)); continue

        # "relative_error = <float>"
        m = re.search(r'relative[_\s]+error\s*=\s*' + F, s, re.I)
        if m:
            upd_primary(m.group(1)); continue

        # "Max err (...): <float>"
        m = re.search(r'[Mm]ax\s+err(?:or)?\s*\([^)]*\)\s*:\s*' + F, s)
        if m:
            upd_primary(m.group(1)); continue

    return primary if primary is not None else fallback


def run_test(t):
    routine, mode = t['routine'], t['mode']
    suffix = {'b': '_b', 'bv': '_bv', 'd': '_d', 'dv': '_dv'}.get(mode, f'_{mode}')
    exe = f'build/test_{routine}{suffix}'

    if not os.path.isfile(exe):
        return {**t, 'err': None, 'category': get_category(routine)}

    try:
        result = subprocess.run([f'./{exe}'], capture_output=True, text=True, timeout=30)
        output = result.stdout + result.stderr
    except Exception:
        return {**t, 'err': None, 'category': get_category(routine)}

    return {**t, 'err': extract_max_err(output), 'category': get_category(routine)}


def main():
    parser = argparse.ArgumentParser(description='Extract DiffLAPACK test error values')
    parser.add_argument('--json', default=None, help='Output JSON file path')
    parser.add_argument('--workers', type=int, default=16, help='Parallel workers')
    args = parser.parse_args()

    results_log = 'results/results.log'
    if not os.path.isfile(results_log):
        print(f"Error: {results_log} not found. Run 'bash runscript.sh' first.", file=sys.stderr)
        sys.exit(1)

    tests = []
    with open(results_log) as f:
        for line in f:
            parts = line.strip().split(':')
            if len(parts) >= 3:
                tests.append({'routine': parts[0], 'mode': parts[1], 'status': parts[2]})

    print(f"Running {len(tests)} tests to extract error values...")

    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as executor:
        results = list(executor.map(run_test, tests))

    has_err = sum(1 for r in results if r['err'] is not None)
    no_err = sum(1 for r in results if r['err'] is None)
    n_pass = sum(1 for r in results if r['status'] == 'PASS')
    n_warn = sum(1 for r in results if r['status'] == 'WARN')
    n_fail = sum(1 for r in results if r['status'] == 'FAIL')

    print(f"Results: {len(results)} total, {n_pass} PASS, {n_warn} WARN, {n_fail} FAIL")
    print(f"Errors extracted: {has_err}/{len(results)} ({no_err} missing)")

    if no_err > 0:
        for r in results:
            if r['err'] is None:
                print(f"  MISSING: {r['routine']}_{r['mode']}")

    if args.json:
        with open(args.json, 'w') as f:
            json.dump(results, f, indent=2)
        print(f"Saved to {args.json}")
    else:
        print(json.dumps(results))


if __name__ == '__main__':
    main()
