---
name: audit
description: "Run the full DiffLAPACK regression audit: code index checks, test parameter checks, and result accuracy checks. Must pass before reporting any fix as complete."
---

# DiffLAPACK Regression Audit

This audit MUST be run before reporting that any fix or batch of fixes is complete. All three checks must pass. If any check fails, fix the issue before reporting.

Run the audit:
```
cd LAPACK && python3 audit.py
```

The audit script enforces three categories of checks:

## 1. CODE: Array Index Ordering (source files)

Scan all `src/*_dv.f90` and `src/*_bv.f90` files for:

- **APD indexing**: If declared `apd(npack, ndir)`, must be accessed as `apd(k, idir)`, never `apd(idir, k)`.
- **GEMM stride**: BLAS GEMM/SYMM must never write directly into `zd(idir, ...)` or `wd(idir, ...)` slices — the stride between consecutive elements is `ndir`, not 1. Must use a temp array + copy loop.
- **Workspace stride**: `workd(ndir, ...)` must not be passed to scalar routines expecting contiguous workspace. Must extract `workd(idir, ...)` into a contiguous temp first.

## 2. CODE: Test Parameters (test files)

Scan all `test/test_*.f90` files for:

- **FD step size (h)**: For single precision (s/c prefix), h must be >= 1e-3. Using h=1e-5 or h=1e-6 with SP epsilon ~1.2e-7 makes FD pure noise. Recommended: h=1e-1 for SP eigen, h=1e-4 for SP linear.
- **Fail tolerance**: Any `fail_tol > 1.0` or `tol_fd > 1.0` is a no-op tolerance that masks bugs. Must be < 1.0 for all tests.
- **Error skipping**: `if (rel_err > 100.0) cycle` or similar skip-on-large-error patterns are forbidden. Large errors must be flagged as failures, not hidden.
- **Missing tolerance**: Every _dv and _bv test should have an explicit fail threshold, not just print PASS unconditionally.

## 3. RESULTS: Double Precision Accuracy (runtime)

Run every test binary and parse the max relative error from its output:

- **Double real (d prefix)**: max rel error must be < 1e-3 for eigenvalues, < 1e-2 for eigenvectors.
- **Double complex (z prefix)**: same as double real.
- **Single real (s prefix)**: max rel error must be < 1.0 (errors >= 1.0 mean the derivative is wrong, not just imprecise).
- **Single complex (c prefix)**: same as single real.
- Any test reporting error >= 1.0 regardless of its own tolerance is flagged as a failure.

## Audit Output

The script prints:
```
=== CODE: Index Audit ===
[PASS/FAIL] <count> issues in <count> files

=== CODE: Test Parameter Audit ===
[PASS/FAIL] <count> issues in <count> files

=== RESULTS: Accuracy Audit ===
[PASS/FAIL] <count> issues in <count> tests

=== OVERALL: [PASS/FAIL] ===
```

Each issue is listed with file, line number, and description.

## When to Run

- After ANY source file change (src/*.f90)
- After ANY test file change (test/*.f90)
- Before reporting fixes as complete
- Before committing
