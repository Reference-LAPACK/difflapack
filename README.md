# `difflapack`

`difflapack` is a library that provides derivatives of LAPACK routines from their reference implementation in [lapack](https://github.com/Reference-LAPACK/lapack) using the automatic differentiation tool [Tapenade](https://gitlab.inria.fr/tapenade/tapenade) in four modes: forward (`_d`), vector forward (`_dv`), reverse (`_b`), and vector reverse (`_bv`).
The compiled `libdifflapack` can be linked into applications that need derivatives of LAPACK operations for optimization, sensitivity analysis etc.

This work was inspired in part by a need to differentiate a Fortran code [HFBTHO](https://www.sciencedirect.com/science/article/abs/pii/S0010465525004564), that uses LAPACK and BLAS routines, and to use the differentiated application for gradient-based optimization. 

## Using the pre-compiled library from your application

Use the library the same way the tests do: 
1. Call the differentiated routines from your application.
2. Include the right header/module.
3. Link your application with `libdifflapack` and the LAPACK (`liblapack`) and BLAS library (`librefblas`) libraries.


**Calling convention:**

Each differentiated routine mirrors the primal LAPACK signature with companion (derivative) arrays interleaved after their corresponding primal arguments. For example, `DSYEVR` becomes:

| Mode | Routine | Key additions |
|------|---------|---------------|
| Forward | `DSYEVR_D` | `ad` after `a`, `wd` after `w`, `zd` after `z`, `workd` after `work` |
| Vector forward | `DSYEVR_DV` | Same as `_D`, plus trailing `ndir` argument |
| Reverse | `DSYEVR_B` | Same companion names; `ad`/`wd`/`zd` carry adjoint (bar) values |
| Vector reverse | `DSYEVR_BV` | Same as `_B`, plus trailing `ndir` argument |

In scalar modes (`_D`, `_B`), companion arrays have the same shape as their primal.
In vector modes (`_DV`, `_BV`), companion arrays have an extra leading dimension `ndir` for the number of directions, e.g. if `a(lda, n)` then `ad(ndir, lda, n)`.

**Vector mode — handling multiple directions:**

Vector forward (`_DV`) computes `ndir` tangent directions simultaneously. Set `ad(idir, :, :)` to the tangent seed for direction `idir` before the call; on return `wd(idir, :)` and `zd(idir, :, :)` hold the corresponding tangent outputs.

Vector reverse (`_BV`) computes `ndir` adjoint (cotangent) projections simultaneously. Set `wd(idir, :)` and `zd(idir, :, :)` to the cotangent seeds; on return `ad(idir, :, :)` holds the adjoint of `a` for each direction.

## Building the library (and tests)

You need **pre-generated** sources (from step 1). The build compiles them and links with a BLAS library and the Tapenade adStack runtime.

### Build with Meson (library and tests)

**Dependencies:**

- **Fortran compiler** (e.g. gfortran, ifort, ifx) and **C compiler** (e.g. gcc).
- **LAPACK installation** — a built Reference LAPACK (or compatible) providing BLAS (e.g. `librefblas.a` or `libblas.a`). Set **`LAPACKDIR`** (or equivalent) so Meson can find it (see below).
- **Tapenade adStack** — the repo already contains `TAPENADE/adStack.c` and `TAPENADE/include/`; Meson compiles and links these automatically. No separate Tapenade install is required for the build.

**Configure and build from the project root:**

```bash
meson setup builddir -Dlibblas=refblas -Dlibblas=reflapack -Dlibblas_path=/path/to/blas/build -Dliblapack_path=/path/to/lapack/build
meson compile -C builddir
```

This produces `builddir/libdifflapack.a`.
The Meson build uses `LAPACK/meson.build`, compiles everything in `LAPACK/src/`;
it does **not** build the test executables (tests are built by the LAPACK Makefile in 2b if you use that).

To also run the tests, use the LAPACK Makefile (2b) or run the test programs built there. To install the library:

```bash
meson install -C builddir --prefix /your/install
```

### Build with Make (library and tests)

**Dependencies:**

- **Fortran compiler** (e.g. gfortran) and **C compiler** (e.g. gcc).
- **LAPACK installed** — build and install [Reference LAPACK](https://github.com/Reference-LAPACK/lapack) so that you have `liblapack`.
- **`LAPACKDIR`** — set to the directory where LAPACK was built (or where `liblapack.a` lives), so the linker can find `-lliblapack`:
  ```bash
  export LAPACKDIR=/path/to/lapack/build
  ```

**Build from the LAPACK directory:**

```bash
cd LAPACK
export LAPACKDIR=/path/to/your/lapack/build   # or the location of liblapack and librefblas
make
```

This builds per-mode test executables in `build/`. Run tests:

```bash
./runscript.sh
# or run individual test executables, e.g.:
#   build/test_dsyevr_d    (forward)
#   build/test_dsyevr_dv   (vector forward)
#   build/test_dsyevr_b    (reverse)
#   build/test_dsyevr_bv   (vector reverse)
```

## Coverage

93 base LAPACK routines are differentiated in all four modes (262 source files, 1048 tests validated against central finite differences). The covered families include:

| Family | Routines |
|--------|----------|
| Symmetric eigenvalue (standard) | `*SYEV*`, `*SPEV*`, `*SBEV*`, `*STEV*`, `*STEDC`, `*STEQR`, `*STERF`, `*STEBZ`, `*STEIN`, `*STEMR`, `*STEGR`, `*PTEQR` |
| Hermitian eigenvalue (standard) | `*HEEV*`, `*HPEV*`, `*HBEV*` |
| Symmetric eigenvalue (generalized) | `*SYGV*`, `*SPGV*`, `*SBGV*` |
| Hermitian eigenvalue (generalized) | `*HEGV*`, `*HPGV*`, `*HBGV*` |
| Non-symmetric eigenvalue / Schur | `*GEES*`, `*GEEV*` |
| SVD | `*GESVD`, `*GESDD` |
| Linear equations | `*GESV*`, `*GBSV*`, `*GTSV*`, `*POSV*`, `*PPSV*`, `*PBSV*`, `*PTSV*`, `*SYSV*`, `*SPSV*`, `*HESV*`, `*HPSV*` |
| Linear least squares | `*GELS`, `*GELSD`, `*GELSS`, `*GELST`, `*GELSY` |
| Matrix factorizations | `*GETRF`, `*POTRF`, `*SYTRF`, `*HETRF`, `*GETRI`, `*POTRI`, `*SYTRI`, `*HETRI` |
| Triangular solves | `*GETRS`, `*POTRS`, `*TRTRS` |

Each routine is available in all applicable precisions: single (S), double (D), complex (C), and double complex (Z).

## Future work
There are additional LAPACK routines (e.g. generalized SVD, bidiagonal SVD, additional expert drivers) that we plan to differentiate and add.

## Acknowledgement
This work was supported in part by the Applied Mathematics activity within the U.S. Department of Energy, Office of Science, Office
of Advanced Scientific Computing Research Applied Mathematics, and Office of Nuclear Physics SciDAC program under Contract No. DE-AC02-06CH11357. This work was supported in part by NSF CSSI grant 2104068. 
