project(
  'difflapack',
  'fortran',
  version: '2026.4.26',
  license: 'BSD-3',
  meson_version: '>= 0.63.0',
  default_options: [
    'buildtype=debugoptimized',
    'libdir=lib',
    'default_library=static',
    'warning_level=0',
  ],
)

# Compilers
fc = meson.get_compiler('fortran')

# Recognise old non-standard double complex intrinsics
if fc.get_id() == 'nagfor'
  add_global_arguments('-dcfuns', language: 'fortran')
endif

# Options
install_modules = get_option('modules')
libblas_name = get_option('libblas')
libblas_path = get_option('libblas_path')
liblapack_name = get_option('liblapack')
liblapack_path = get_option('liblapack_path')
build_tests = get_option('tests')

# Dependencies
if libblas_path == []
    libblas = dependency(libblas_name, required : false)
endif
if libblas_path != [] or not libblas.found()
    libblas = fc.find_library(libblas_name, dirs : libblas_path, required : false)
endif

if liblapack_path == []
    liblapack = dependency(liblapack_name, required: false)
endif
if liblapack_path != [] or not liblapack.found()
    liblapack = fc.find_library(liblapack_name, dirs : liblapack_path, required: false)
endif

# Match LAPACK/Makefile: gfortran free-form default is 132 columns; generated tests
# use long CALL lines; without this, -Wline-truncation can break builds (e.g. with -Werror).
if fc.get_id() == 'gcc'
  add_global_arguments('-ffree-line-length-none', language: 'fortran')
endif

# Headers
libdifflapack_include = []

# Sources
libdifflapack_src = []
subdir('LAPACK')

# Library
libdifflapack = library('difflapack',
                        sources : libdifflapack_src,
                        dependencies : [libblas, liblapack],
                        include_directories: libdifflapack_include,
                        install : true)

# Fortran modules
if install_modules
  script_modules = files('install_modules.py')
  meson.add_install_script(script_modules)
endif
