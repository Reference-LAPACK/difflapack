project(
  'difflapack',
  'fortran',
  version: '2026.4.13',
  license: 'BSD-3',
  meson_version: '>= 0.63.0',
  default_options: [
    'buildtype=release',
    'libdir=lib',
    'default_library=static',
    'warning_level=0',
  ],
)

fc = meson.get_compiler('fortran')

if fc.get_id() == 'nagfor'
  add_global_arguments('-dcfuns', language: 'fortran')
endif

# Match LAPACK/Makefile: gfortran free-form default is 132 columns; generated tests
# use long CALL lines; without this, -Wline-truncation can break builds (e.g. with -Werror).
if fc.get_id() == 'gcc'
  add_global_arguments('-ffree-line-length-none', language: 'fortran')
endif

lapack_link_deps = []
using_mkl = false

fs = import('fs')
lapackdir_opt = get_option('lapackdir')
if lapackdir_opt != ''
  lapack_a = join_paths(lapackdir_opt, 'liblapack.a')
  blas_a = join_paths(lapackdir_opt, 'librefblas.a')
  if not fs.exists(lapack_a)
    error('liblapack.a not found:', lapack_a)
  endif
  if not fs.exists(blas_a)
    error('librefblas.a not found:', blas_a)
  endif
  lapack_link_deps += declare_dependency(
    link_args: [lapack_a, blas_a],
  )
else
  libblas_name = get_option('libblas')
  libblas_path = get_option('libblas_path')
  liblapack_name = get_option('liblapack')
  liblapack_path = get_option('liblapack_path')

  # Optional MKL path (works best with Intel oneAPI toolchains).
  libblas = disabler()
  liblapack = disabler()
  using_mkl = false

  if get_option('mkl')
    mkl_dep = dependency(get_option('mkl_pkg'), method: 'pkg-config', required: true)
    libblas = mkl_dep
    liblapack = mkl_dep
    using_mkl = true
  else
    libblas = dependency(libblas_name, required: false)
    if libblas_path != []
      libblas = fc.find_library(libblas_name, dirs: libblas_path, required: false)
    elif not libblas.found()
      libblas = fc.find_library(libblas_name, required: false)
    endif

    liblapack = dependency(liblapack_name, required: false)
    if liblapack_path != []
      liblapack = fc.find_library(liblapack_name, dirs: liblapack_path, required: false)
    elif not liblapack.found()
      liblapack = fc.find_library(liblapack_name, required: false)
    endif

    # If the user is on Intel compilers and didn't specify BLAS/LAPACK explicitly,
    # try common MKL pkg-config names as a convenience fallback.
    if (not liblapack.found() or not libblas.found()) and (fc.get_id() == 'intel' or fc.get_id() == 'intel-cl')
      foreach pkg : [
        'mkl-dynamic-lp64-iomp',
        'mkl-dynamic-lp64-seq',
        'mkl-dynamic-ilp64-iomp',
        'mkl-dynamic-ilp64-seq',
        'mkl-static-lp64-iomp',
        'mkl-static-lp64-seq',
        'mkl-static-ilp64-iomp',
        'mkl-static-ilp64-seq',
      ]
        mkl_try = dependency(pkg, method: 'pkg-config', required: false)
        if mkl_try.found()
          libblas = mkl_try
          liblapack = mkl_try
          using_mkl = true
          break
        endif
      endforeach
    endif
  endif

  if libblas.found()
    lapack_link_deps += libblas
  endif
  if liblapack.found()
    lapack_link_deps += liblapack
  endif

  if not liblapack.found() or not libblas.found()
    error(
      'LAPACK/BLAS not found: set -Dlapackdir=/path/to/lapack (containing liblapack.a and librefblas.a), or install pkg-config entries / adjust -Dliblapack / -Dlibblas / *_path.',
    )
  endif
endif

math_dep = fc.find_library('m', required: false)
if math_dep.found()
  lapack_link_deps += math_dep
endif
lapack_link_deps += dependency('threads')

subdir('LAPACK')

lapack_link_summary = 'liblapack/libblas'
if lapackdir_opt != ''
  lapack_link_summary = 'lapackdir (static .a)'
elif using_mkl
  lapack_link_summary = 'MKL (pkg-config)'
endif

summary(
  {
    'LAPACK link': lapack_link_summary,
    'tests (-Dtests)': get_option('tests'),
  },
  section: 'Configuration',
)
