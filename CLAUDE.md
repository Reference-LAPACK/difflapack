# DiffLAPACK Project Rules

## Build & Test
- Build: `cd LAPACK && python3 generate_lapack_makefile.py && LAPACKDIR=/Users/snarayan/soft/lapack-3.12.1 FC=gfortran make -j8`
- Test: `cd LAPACK && bash runscript.sh`
- Single test: `LAPACKDIR=... FC=gfortran make build/test_<name>` then `./build/test_<name>`

## Array Index Verification (Critical)
When writing or reviewing _dv (vector forward) and _bv (vector reverse) routines:
1. **Check every array argument declaration vs access pattern.** The direction dimension (ndir/nvar) must be consistent:
   - If declared `ad(ndir, lda, n)`, access as `ad(idir, i, j)` — direction first
   - If declared `ad(lda, n, ndir)`, access as `ad(i, j, idir)` — direction last
   - Packed arrays: if `apd(npack, ndir)`, access as `apd(k, idir)` — NOT `apd(idir, k)`
2. **Never write GEMM/SYMM output directly into a 3D array slice** like `zd(idir, 1, 1)` with leading dimension LDZ. The stride between consecutive elements in the second dimension of `zd(ndir, ...)` is `ndir`, not 1. Use a temp array + copy loop:
   ```fortran
   CALL xGEMM(..., zd_tmp, N)
   DO j = 1, M
     DO i = 1, N
       zd(idir, i, j) = zd_tmp(i, j)
     END DO
   END DO
   ```
3. **Verify workspace array dimensions** (workd, rworkd, iworkd) match between source and test.

## Derivative Accuracy Requirements
- **Double precision (d/z) tests: We should never be satisfied with incorrect derivatives.** DP tests must achieve relative errors < 1e-3 for eigenvalues and < 1e-2 for eigenvectors vs central finite differences.
- **Single precision (s/c) tests:** SP precision limits allow ~1e-2 to ~1e-1 relative errors but not 100x+ errors.
- Tests that skip values with `rel_err > 100.0` are masking bugs — investigate why the error is that large.
- Always run the full regression suite (`bash runscript.sh`) after any source or test change.

## Mandatory Audit Before Reporting Fixes Complete
Before reporting that any fix or batch of fixes is complete, run `cd LAPACK && python3 audit.py`. ALL critical issues must pass. The audit checks:
1. **CODE — Index ordering**: Array index patterns in _dv/_bv source files (APD indexing, GEMM stride, workspace stride)
2. **CODE — Test parameters**: FD step sizes (h) and tolerances must be reasonable (no h < 1e-4 for SP, no tolerance >= 1.0, no error-skipping cycles)
3. **RESULTS — Accuracy**: DP (d/z) tests must have error < 1e-1; no test may have error >= 1.0

The audit skill is in `.claude/skills/audit.md` and the script is `LAPACK/audit.py`.

## Security Constraints
- `ztrtrs` already exists in git — do NOT overwrite
- Files on branch `shk/leastsquares` must NOT be committed from main
