# Integration Tests

This directory contains the declarative MPToolkit integration test system.

## Quick Start

Start with a [CMake build](../README.md#building-with-cmake). CTest uses
Python 3, and the integration runner also requires PyYAML. From the build
directory, run the default build, CTest, and the supported integration suites.

```bash
cd /path/to/mptoolkit-build
cmake --build .
ctest --output-on-failure
cmake --build . --target test-integration
```

### Focused checks

Kondo-site numerical regressions compare the reduced operators against explicit
electron-times-spin matrices, including the legacy spin-1/2 conventions and
complex onsite pairing. Run just these checks from the build directory.

```bash
cmake --build . --target test-kondo
ctest -R '^models[.]kondo$' --output-on-failure
```

The `klm-smoke` and `klm-dmrg` integration suites exercise the lattice generators
and two-site spin-1 calculations with hopping, exchange, chemical potential,
and real/complex pairing. See [the Kondo model notes](../docs/models/klm.md).

The standalone canonical-form diagnostic regressions also exercise deliberately
noncanonical states. The fixture writer is a test helper and is excluded
from installation.

```bash
cmake --build . --target test-check-ortho
```

These tests check all three residuals, relative normalization, U(1) charge shifts,
SU(2) degree factors, non-finite input, and that the checker never changes its
input file. The `spinchain-canonicalization` suite additionally checks states
produced by iDMRG and the canonicalization tools.

### Integration runner

Build MPToolkit first, then run the integration wrapper from the build
directory. The wrapper uses the current directory as `--bin-dir`, so it can find
programs such as `mp-construct`, `mp-itebd`, and `spinchain-u1`.

Run all supported integration suites:

```bash
cd /path/to/mptoolkit-build
/path/to/mptoolkit-source/scripts/mptk-test --config Release
```

By default, the wrapper runs top-level `tests/suites/*.yaml` suites. Optional
contrib suites live under `tests/suites/contrib/`; they can be run explicitly
when working on contrib models, but they are not part of the default CI blocker
set.

Run one suite:

```bash
cd /path/to/mptoolkit-build
/path/to/mptoolkit-source/scripts/mptk-test spinchain-tebd
```

Run one named test inside one suite:

```bash
cd /path/to/mptoolkit-build
/path/to/mptoolkit-source/scripts/mptk-test \
  spinchain-tebd \
  --test itebd_and_itdvp_real_time_ising_match_phase_and_fidelity_per_unit_cell
```

To test installed tools and generators, point `--bin-dir` at the installation's
`bin` directory.

```bash
/path/to/mptoolkit-source/scripts/mptk-test --bin-dir "$HOME/mptk/bin" spinchain-tebd
```

`--bin-dir` may point at a directory of executables or at a build output
root containing executables under `bin/`, `tools/`, `models/`,
`models/contrib/`, `bin/tools/`, `bin/models/`, or `bin/models/contrib/`.
For CMake build trees with per-configuration output directories, pass
`--config Release`, `--config Debug`, or another configuration name to prefer
that configuration's outputs.

Run the lower-level Python runner directly when debugging a single suite:

```bash
cd /path/to/mptoolkit-build
python3 /path/to/mptoolkit-source/tests/run_suite.py \
  /path/to/mptoolkit-source/tests/suites/spinchain-tebd.yaml \
  --bin-dir . --config Release \
  --trace
```

Useful runner flags:

- `--trace`: print command output, extracted probe values, and assertion details
- `--explain`: show fixture dependencies, scratch directories, and resolved
  commands
- `--config CONFIG`: prefer binaries from that CMake configuration when
  resolving tools in per-configuration output directories
- `--work-root DIR`: keep fixture and test outputs under `DIR` instead of a
  temporary directory
- `--dump-ir`: print the normalized suite representation for one suite

Suite strings use `{name}` for template references.  Use doubled braces when
the command itself requires literal braces; for example,
`lat:H_expx{{ln(2)}}` is passed to MPToolkit as `lat:H_expx{ln(2)}`.

Suites can temporarily mark a test with `allow_failure: "reason"` when a known
issue should remain visible without blocking CI. These tests still run. A
failure is reported as `SOFTFAIL`, included in the suite and overall summaries,
and does not make the runner exit nonzero.

Layout:

- `run_suite.py`: the test runner
- `recipes/`: reusable probe recipes
- `suites/`: supported executable YAML suites
- `suites/contrib/`: optional suites for unsupported contrib models
- `data/`: checked-in test data when needed

The runner executes real MPToolkit commands, builds reusable fixtures in
isolated directories, and checks results with typed probes such as norms,
overlaps, expectation values, attributes, JSON fields, and line-pattern
matches.

For manual overnight stress checks of a single suite, use:

```bash
/path/to/mptoolkit-source/scripts/mptk-stress-test \
  --bin-dir /path/to/mptoolkit-build \
  --forever
```

The default stress target is `spinchain-aklt-spt-uc1-rerun.yaml`. CMake CI repeats it
100 times on pushes to `main` after integration passes.

Common stress-test patterns:

```bash
/path/to/mptoolkit-source/scripts/mptk-stress-test \
  --bin-dir /path/to/mptoolkit-build \
  --forever
```

```bash
/path/to/mptoolkit-source/scripts/mptk-stress-test \
  --bin-dir /path/to/mptoolkit-build \
  --suite spinchain-tebd \
  --test itdvp_projected_amplitude_tracks_time_dependent_imaginary_time_identity \
  --iterations 200 \
  --fail-fast
```

```bash
/path/to/mptoolkit-source/scripts/mptk-stress-test \
  --bin-dir /path/to/mptoolkit-build \
  --keep-all-logs \
  --trace \
  --iterations 20
```

Stress-test behavior:

- default log directory is `/tmp/mptk-stress-<suite>-<timestamp>-<pid>/`
- `summary.txt` records pass/fail/soft-fail by iteration
- failed iteration logs are kept automatically
- `SOFTFAIL` iterations are treated as stress failures so their logs are kept
- passing iteration logs are deleted unless `--keep-all-logs` is given
- `--fail-fast` stops on the first failure

See also:

- [docs/testing/stress-testing.md](../docs/testing/stress-testing.md)

Supported debug modes:

- `--explain`: show fixture dependencies, scratch directories, resolved
  commands, and expected outputs
- `--trace`: show command output, extracted values, and assertion details
- `--dump-ir`: dump the normalized internal suite representation

Representative suites:

- `suites/spinchain-expectation.yaml`: finite construction and scalar probes
- `suites/spinchain-dmrg.yaml`: finite ground-state workflow
- `suites/spinchain-aklt-spt.yaml`: AKLT SPT commutator checks via
  `mp-aux-algebra`
- `suites/spinchain-tebd.yaml`: finite and infinite evolution workflows
- `suites/spinchain-ibc.yaml`: first infinite-boundary-condition workflow checks
- `suites/spinchain-ibc-dynamics.yaml`: IBC TDVP and correlation prefix checks
- `suites/spinchain-ea.yaml`: excitation-ansatz helper and wavepacket checks
- `suites/spinchain-transforms.yaml`: scale/normalize/conjugation behavior
- `suites/spinchain-infinite-analysis.yaml`: moments and spectrum-style output

The runner still has a few planned extensions, notably persistent fixture
caching and parallel execution, but it is now organized as the project’s real
integration-test tree rather than a separate proposal area.
