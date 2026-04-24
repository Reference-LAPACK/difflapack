# Hand-coded differentiated LAPACK — same Fortran sources as LAPACK/Makefile (objects listed as
# $(BUILD)/…_giles_d.o, …_giles_dv.o, …_giles_b.o, …_giles_bv.o, and hadamard*.o). Omits src files that no test links.

py = find_program('python3')
lapack_root = meson.current_source_dir()
script = files('meson_lapack_sources.py')
r = run_command(py, script, lapack_root, check: true)

lapack_lines = r.stdout().strip().split('\n')
lapack_sources = []
foreach line : lapack_lines
  if line != ''
    lapack_sources += files(line)
  endif
endforeach

libdifflapack = library(
  'difflapack',
  sources: lapack_sources,
  dependencies: lapack_link_deps,
  install: true,
)

libdifflapack_dep = declare_dependency(
  link_with: libdifflapack,
  dependencies: lapack_link_deps,
)

if get_option('tests')
  tscript = files('meson_lapack_tests.py')
  tr = run_command(py, tscript, check: true)
  test_lines = tr.stdout().strip().split('\n')
  foreach line : test_lines
    if line == ''
      continue
    endif
    parts = line.split(':')
    tname = parts[0]
    srcs = []
    foreach i : range(1, parts.length())
      srcs += parts[i]
    endforeach
    t_exe = executable(
      tname,
      srcs,
      link_language: 'fortran',
      dependencies: lapack_link_deps,
      install: false,
    )
    test(
      tname,
      t_exe,
      suite: 'lapack',
      timeout: 120,
    )
  endforeach
endif
