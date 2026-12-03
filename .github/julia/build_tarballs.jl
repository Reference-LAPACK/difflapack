using BinaryBuilder, Pkg

haskey(ENV, "DIFFLAPACK_RELEASE") || error("The environment variable DIFFLAPACK_RELEASE is not defined.")
haskey(ENV, "DIFFLAPACK_COMMIT") || error("The environment variable DIFFLAPACK_COMMIT is not defined.")
haskey(ENV, "DIFFLAPACK_URL") || error("The environment variable DIFFLAPACK_URL is not defined.")

name = "difflapack"
version = VersionNumber(ENV["DIFFLAPACK_RELEASE"])

# Collection of sources required to complete build
sources = [
    GitSource(ENV["DIFFLAPACK_URL"], ENV["DIFFLAPACK_COMMIT"])
]

# Bash recipe for building across all platforms
script = raw"""
# Update Ninja
cp ${host_prefix}/bin/ninja /usr/bin/ninja

cd ${WORKSPACE}/srcdir/difflapack
meson setup builddir --cross-file=${MESON_TARGET_TOOLCHAIN%.*}_gcc.meson --prefix=$prefix
meson compile -C builddir
meson install -C builddir
"""

# These are the platforms we will build for by default, unless further
# platforms are passed in on the command line
platforms = supported_platforms()
platforms = expand_gfortran_versions(platforms)

# The products that we will ensure are always built
products = [
   FileProduct("lib/libdifflapack.a", :libdifflapack),
]

# Dependencies that must be installed before this package can be built
dependencies = [
    HostBuildDependency(PackageSpec(name="Ninja_jll", uuid="76642167-d241-5cee-8c94-7a494e8cb7b7")),
    Dependency(PackageSpec(name="CompilerSupportLibraries_jll", uuid="e66e0078-7015-5450-92f7-15fbd957f2ae")),
]

# Build the tarballs, and possibly a `build.jl` as well.
build_tarballs(ARGS, name, version, sources, script, platforms, products, dependencies; preferred_gcc_version=v"9.1", julia_compat="1.6")
