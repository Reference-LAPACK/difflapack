# `difflapack`

`difflapack`is a library that provides derivative of LAPACK routines from their reference implementation in [lapack](https://github.com/Reference-LAPACK/lapack) using the automatic differentiation tool [Tapenade](https://gitlab.inria.fr/tapenade/tapenade) in four modes: forward (`_d`), vector forward (`_dv`), reverse (`_b`), and vector reverse (`_bv`).
The compiled `libdifflapack` can be linked into applications that need derivatives of LAPACK operations for optimization, sensitivity analysis etc.

This work was inspired in part by a need to differentiate a Fortran code [HFBTHO](https://www.sciencedirect.com/science/article/abs/pii/S0010465525004564), that uses LAPACK and BLAS routines, and to use the differentiated application for gradient-based optimization. 

## Using the pre-compiled library from your application

Use the library the same way the tests do: 
1. Call the differentiated routines from your application.
2. Include the right header/module.
3. Link your application with `libdifflapack` and the LAPACK (`liblapack`) and BLAS library (`librefblas`) libraries.


**Calling convention (same as in the tests):**
TODO 

***Handing directions in vector mode:***
TODO

## Building the library (and tests)

You need **pre-generated** sources (from step 1). The build compiles them and links with a BLAS library and the Tapenade adStack runtime.

### Build with Meson (library and tests)

**Dependencies:**

- **Fortran compiler** (e.g. gfortran, ifort, ifx) and **C compiler** (e.g. gcc).
- **LAPACK installation** — a built Reference LAPACK (or compatible) providing BLAS (e.g. `librefblas.a` or `libblas.a`). Set **`LAPACKDIR`** (or equivalent) so Meson can find it (see below).
- **Tapenade adStack** — the repo already contains `TAPENADE/adStack.c` and `TAPENADE/include/`; Meson compiles and links these automatically. No separate Tapenade install is required for the build.

**Configure and build from the project root:**

```bash
# If LAPACK is in a custom location (e.g. LAPACK build dir), pass library search path
meson setup builddir -Dlibblas=refblas -Dlibblas_path=/path/to/lapack/build

# Or rely on system / environment (e.g. LIBRARY_PATH, or refblas in default path)
meson setup builddir -Dlapackdir=/PATH/TO/LIBLAPACK/ 

meson compile -C builddir
```

This produces `builddir/libdifflapack.a`. The Meson build uses `LAPACK/meson.build`, compiles everything in `LAPACK/src/`; it does **not** build the test executables (tests are built by the LAPACK Makefile in 2b if you use that).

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
# or run individual test executables, e.g. build/test_dsyevr, build/test_dsyevr_vector build/test_dsyevr_reverse build/test_dsyevr_reverse_vector
```

## Future work
There are several routines within LAPACK that are not differentiated with verification, which we plan to add.

## Acknowledgement
This work was supported in part by the Applied Mathematics activity within the U.S. Department of Energy, Office of Science, Office
of Advanced Scientific Computing Research Applied Mathematics, and Office of Nuclear Physics SciDAC program under Contract No. DE-AC02-06CH11357. This work was supported in part by NSF CSSI grant 2104068. 
