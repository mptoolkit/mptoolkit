# Matrix Product Toolkit

This is the Github repository for the Matrix Product Toolkit.

The Matrix Product Toolkit is a project which started life around 2002, originally envisaged as a ‘next generation’ DMRG code, incorporating non-abelian symmetries and with an emphasis on a flexible and generic way to construct Hamiltonian operators and measure observables.  It has been used in over 100 research publications.

For examples of the `-m` option, see [DMRG sweep schedules](docs/dmrg-schedules.md).

Documentation for the toolkit is available from https://mptoolkit.qusim.net/

See [Targeting excited states with finite DMRG](docs/finite-dmrg.md) for
worked examples using `--orthogonal` and `--penalty`.

See [Comparing states with mp-trace-distance](docs/trace-distance.md) for
finite pure states and how to compare infinite MPS with different unit cells.

See [Reflecting a finite wavefunction](docs/finite-reflection.md) for
signed overlaps, local reflection operators and the fermionic phase.

See [Mixed canonicalization of an infinite MPS](docs/mixed-canonical.md)
for the default `mp-iapply` algorithm, its numerical limits and the
`--legacy-canonical` option.

## Building with CMake

MPToolkit uses CMake 3.20 or newer. You need a C compiler, a C++20 compiler,
Boost.Program_options, GMP, ARPACK, and LP64 BLAS and LAPACK. Install the
development packages for these libraries. Use a single-configuration generator
such as Ninja (recommended) or Unix Makefiles.

Run these commands from the directory containing your `mptoolkit` checkout.
Use a fresh build directory when switching from an older Autoconf build.

```sh
cmake -S mptoolkit -B build -G Ninja -DCMAKE_INSTALL_PREFIX="$HOME/mptk"
cmake --build build --parallel 4
```

The default build produces the standard tools in `build/bin/tools/Release`
and model generators in `build/bin/models/Release`. Adjust `--parallel` for
your machine. Add `-DMPTK_WITH_OPENMP=ON` to the configuration command to
enable OpenMP.

For a debug build, configure a separate build tree.

```sh
cmake -S mptoolkit -B build-debug -G Ninja -DCMAKE_BUILD_TYPE=Debug
```

Release builds enable IPO/LTO when the compiler supports it. Ninja is
recommended for parallel builds because the CMake configuration limits
concurrent LTO links without disabling parallelism inside the active link.

### Testing

CTest needs Python 3. The integration suites also need PyYAML. After the
default build, run both sets of tests with the following commands.

```sh
ctest --test-dir build --output-on-failure
cmake --build build --target test-integration
```

See the [testing guide](tests/README.md) for individual suites and checks.
The [legacy target audit](docs/testing/legacy-make-targets.md) tracks older
tests and executables for review.

### Numerical libraries

CMake inspects ARPACK before selecting BLAS/LAPACK and rejects known
incompatible combinations. For MKL builds, the default
`MPTK_MKL_INTERFACE=auto` follows ARPACK's detected Fortran runtime when that
can be inspected. Otherwise GNU-like toolchains prefer MKL's GNU Fortran
interface (`libmkl_gf_lp64`). The interface can be set explicitly with
`-DMPTK_MKL_INTERFACE=gnu` or `-DMPTK_MKL_INTERFACE=intel` when all numerical
dependencies use the matching ABI.

### Installation

The default install includes the tools. Install the `models` component
separately to include the standard model generators.

```sh
cmake --install build
cmake --install build --component models
```

With the prefix above, executables are installed under `$HOME/mptk/bin`. Add
that directory to your `PATH`.

```sh
export PATH="$HOME/mptk/bin:$PATH"
```

Other common non-root prefixes are `$HOME/.local`, which installs executables
under `$HOME/.local/bin`, and `$HOME`, which installs executables under
`$HOME/bin`.

### Contributed models

Enable contributed model generators with `MPTK_BUILD_CONTRIB_MODELS`.

```sh
cmake -S mptoolkit -B build-contrib -G Ninja \
  -DCMAKE_INSTALL_PREFIX="$HOME/mptk" \
  -DMPTK_BUILD_CONTRIB_MODELS=ON
```

Build individual generators by target name or use `all-models` to build
both standard and contributed models.

```sh
cmake --build build-contrib --target bosehubbard-flux-2leg-u1 --parallel 4
cmake --build build-contrib --target all-models --parallel 4
```

Use the `contrib-models` target to build just the contributed generators.
After building them all, install them with the matching component.

```sh
cmake --install build-contrib --component contrib-models
```
