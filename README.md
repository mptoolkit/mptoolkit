# Matrix Product Toolkit

This is the Github repository for the Matrix Product Toolkit.

The Matrix Product Toolkit is a project which started life around 2002, originally envisaged as a ‘next generation’ DMRG code, incorporating non-abelian symmetries and with an emphasis on a flexible and generic way to construct Hamiltonian operators and measure observables.  It has been used in over 100 research publications.

For examples of the `-m` option, see [DMRG sweep schedules](docs/dmrg-schedules.md).

Documentation for the toolkit is available from https://mptoolkit.qusim.net/

See [Finding orthogonal states with finite DMRG](docs/finite-dmrg.md) for a
worked example of excited-state targeting with `--orthogonal`.

See [Comparing states with mp-trace-distance](docs/trace-distance.md) for
finite pure states and how to compare infinite MPS with different unit cells.

## CMake build bootstrap

MPToolkit includes an initial CMake build. It is intended to live alongside the
existing Autoconf build while the CMake configuration is being completed.

Configure an out-of-tree build with a user-writable install prefix. Ninja is
recommended when available:

```sh
cmake -S . -B build -G Ninja -DCMAKE_INSTALL_PREFIX="$HOME/mptk"
```

The CMake build defaults to `Release`. For a developer debug build, configure a
separate build tree:

```sh
cmake -S . -B build-debug -G Ninja -DCMAKE_BUILD_TYPE=Debug
```

Release builds enable IPO/LTO when the compiler supports it. Ninja is
recommended for parallel builds because the CMake configuration limits
concurrent LTO links without disabling parallelism inside the active link.

The default build target builds the standard tools and model generators:

```sh
cmake --build build --parallel 4
```

Adjust the `--parallel` value for your machine.

The CMake bootstrap currently supports LP64 BLAS/LAPACK builds. ARPACK is a
required dependency, so the bootstrap inspects it before selecting BLAS/LAPACK
and aborts for known-incompatible combinations. For MKL builds, the default
`MPTK_MKL_INTERFACE=auto` follows ARPACK's detected Fortran runtime when that
can be inspected; otherwise GNU-like toolchains prefer MKL's GNU Fortran
interface (`libmkl_gf_lp64`). The interface can be set explicitly with
`-DMPTK_MKL_INTERFACE=gnu` or `-DMPTK_MKL_INTERFACE=intel` when all numerical
dependencies use the matching ABI.

Install the standard tools and model generators:

```sh
cmake --install build --component tools
cmake --install build --component models
```

With the prefix above, executables are installed under `$HOME/mptk/bin`. Add
that directory to your `PATH`, for example:

```sh
export PATH="$HOME/mptk/bin:$PATH"
```

Other common non-root prefixes are `$HOME/.local`, which installs executables
under `$HOME/.local/bin`, and `$HOME`, which installs executables under
`$HOME/bin`.

Contrib model generators are not built by default. To enable them, configure
with:

```sh
cmake -S . -B build-contrib -G Ninja \
  -DCMAKE_INSTALL_PREFIX="$HOME/mptk" \
  -DMPTK_BUILD_CONTRIB_MODELS=ON
```

Then build individual contrib models by target name, or build all standard and
contrib models:

```sh
cmake --build build-contrib --target bosehubbard-flux-2leg-u1 --parallel 4
cmake --build build-contrib --target all-models --parallel 4
```

The aggregate contrib-only target is `contrib-models`, and contrib model
installation is available separately with:

```sh
cmake --install build-contrib --component contrib-models
```
