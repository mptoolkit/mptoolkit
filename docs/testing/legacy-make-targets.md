# Legacy Make targets to audit

The last [Makefile.in](https://github.com/mptoolkit/mptoolkit/blob/313f94b1b0ebc365385cc3575926b224bddd8931/Makefile.in)
before Autoconf removal listed **111 tests and 79 other programs** that
lack a CMake executable of the same name. Some had already been retired
or folded into another tool. After reviewing an item, tick its box and
record the outcome beside it. A link to a replacement test, a migration
PR or a short reason for retirement will help future reviewers.

| Group | In the old search path | Elsewhere in the tree | No matching source | Total |
|---|---:|---:|---:|---:|
| [Tests in `make test`](#tests-in-make-test) | 61 | 10 | 1 | 72 |
| [Other test lists](#other-test-lists) | 19 | 0 | 2 | 21 |
| [Individual test rules](#individual-test-rules) | 3 | 7 | 8 | 18 |
| [Experimental tools](#experimental-tools) | 1 | 4 | 1 | 6 |
| [Other MP commands](#other-mp-commands) | 1 | 36 | 4 | 41 |
| [Utilities](#utilities) | 17 | 1 | 2 | 20 |
| [Benchmarks](#benchmarks) | 1 | 0 | 3 | 4 |
| [Examples](#examples) | 0 | 0 | 8 | 8 |
| **Total** | **103** | **58** | **29** | **190** |

Links on target names point to matching source files. An unlinked name has
no matching `.cpp` in the snapshot. For names containing a directory, the
full path must match. The inventory checks names and locations only. Build
and runtime checks for these entries are still open.

## Scope and existing coverage

This snapshot compares the executable lists and explicit rules in
`Makefile.in` at `313f94b1` with [CMakeLists.txt](../../CMakeLists.txt),
including contributed models. It counts repeated names once, excludes
commented rules, and uses the old `VPATH` (lines 85–97) for source lookup.
The [generic rule](#sources-found-only-through-the-generic-rule) is covered
separately.

CMake builds 167 of the 357 distinct names, covering all 65 supported
tools, 34 standard models, 64 optional contributed models and four test executables.
`mp-ibc-dmrg` appeared in both `tools` and `experimental-tools`.

| Old entry | Where to look today |
|---|---|
| `test` | The old target selected `alltests`. CMake's `test` runs CTest. Of the 73 names in `alltests`, only `testexponential` is registered there, as `linearalgebra.testexponential`. |
| `testla`, `test_tensor` | These selected `linearalgebra_tests` and `tensor_tests` respectively. Neither group has a CMake target. |
| `test-kondo-model` | CTest runs `test-kondo` as `models.kondo`. |
| `test-trace-distance` | CTest runs `test-trace-distance` as `wavefunction.trace-distance`. |
| `test-check-ortho` | The target still runs `wavefunction.check-ortho` with `test-check-ortho-fixtures` and `mp-check-ortho`. |
| `test-integration` | The CMake target runs the [integration suites](../../tests/README.md). Use `scripts/mptk-test` for selected suites. |
| `default`, `default-models`, `all-contrib` | Use `tools`, `models`, or `tools all-models` respectively. Enable `MPTK_BUILD_CONTRIB_MODELS` for the last case. |

## Tests in `make test`

These six lists formed `alltests` (lines 152–194). The remaining names
below include tests whose source directories had already moved.

### Linear algebra (`linearalgebra_tests`)

- [ ] [`testcholesky`](../../linearalgebra/test/testcholesky.cpp)
- [ ] [`testcoefficientmultiply`](../../linearalgebra/test/testcoefficientmultiply.cpp)
- [ ] [`testcomplexvector`](../../linearalgebra/test/testcomplexvector.cpp)
- [ ] [`testconj`](../../linearalgebra/test/testconj.cpp)
- [ ] [`testdiagonalizehermitian`](../../linearalgebra/test/testdiagonalizehermitian.cpp)
- [ ] [`testdiagonalizesymmetric`](../../linearalgebra/test/testdiagonalizesymmetric.cpp)
- [ ] [`testdirectproduct`](../../linearalgebra/test/testdirectproduct.cpp)
- [ ] [`testdirectsum`](../../linearalgebra/test/testdirectsum.cpp)
- [ ] [`testequal`](../../linearalgebra/test/testequal.cpp)
- [ ] [`testfill`](../../linearalgebra/test/testfill.cpp)
- [ ] [`testfixedvector`](../../linearalgebra/test/testfixedvector.cpp)
- [ ] [`testflatten`](../../linearalgebra/test/testflatten.cpp)
- [ ] [`testhaar`](../../linearalgebra/test/testhaar.cpp)
- [ ] [`testhashvector`](../../linearalgebra/test/testhashvector.cpp)
- [ ] [`testherm`](../../linearalgebra/test/testherm.cpp)
- [ ] [`testindex`](../../linearalgebra/test/testindex.cpp)
- [ ] [`testinverthpd`](../../linearalgebra/test/testinverthpd.cpp)
- [ ] [`testinverttri`](../../linearalgebra/test/testinverttri.cpp)
- [ ] [`testlinearsolvehpd`](../../linearalgebra/test/testlinearsolvehpd.cpp)
- [ ] [`testlinearsolvespd`](../../linearalgebra/test/testlinearsolvespd.cpp)
- [ ] [`testmapvector`](../../linearalgebra/test/testmapvector.cpp)
- [ ] [`testmatrix`](../../linearalgebra/test/testmatrix.cpp)
- [ ] [`testmatrixbinarytransform`](../../linearalgebra/test/testmatrixbinarytransform.cpp)
- [ ] [`testmatrixminmax`](../../linearalgebra/test/testmatrixminmax.cpp)
- [ ] [`testmatrixrange`](../../linearalgebra/test/testmatrixrange.cpp)
- [ ] [`testmatrixserialize`](../../linearalgebra/test/testmatrixserialize.cpp)
- [ ] [`testmultiply-corner`](../../linearalgebra/test/testmultiply-corner.cpp)
- [ ] [`testmultiply-nn`](../../linearalgebra/test/testmultiply-nn.cpp)
- [ ] [`testmultiply-tn`](../../linearalgebra/test/testmultiply-tn.cpp)
- [ ] [`testmultiplyself`](../../linearalgebra/test/testmultiplyself.cpp)
- [ ] `testnormfrob_matrix` — No matching source.
- [ ] [`testnorminf`](../../linearalgebra/test/testnorminf.cpp)
- [ ] [`testproject12`](../../linearalgebra/test/testproject12.cpp)
- [ ] [`testqr`](../../linearalgebra/test/testqr.cpp)
- [ ] [`testrangeprod`](../../linearalgebra/test/testrangeprod.cpp)
- [ ] [`testrational`](../../linearalgebra/test/testrational.cpp)
- [ ] [`testscalarmatrix`](../../linearalgebra/test/testscalarmatrix.cpp)
- [ ] [`testsparsematrix`](../../linearalgebra/test/testsparsematrix.cpp)
- [ ] [`teststdvector`](../../linearalgebra/test/teststdvector.cpp)
- [ ] [`testsum`](../../linearalgebra/test/testsum.cpp)
- [ ] [`testtrace`](../../linearalgebra/test/testtrace.cpp)
- [ ] [`testtrig`](../../linearalgebra/test/testtrig.cpp)
- [ ] [`testvector`](../../linearalgebra/test/testvector.cpp)
- [ ] [`testvectorcomplex`](../../linearalgebra/test/testvectorcomplex.cpp)
- [ ] [`testvectorserialize`](../../linearalgebra/test/testvectorserialize.cpp)
- [ ] [`testvectorstring`](../../linearalgebra/test/testvectorstring.cpp)
- [ ] [`testvectorswap`](../../linearalgebra/test/testvectorswap.cpp)

### Tensors (`tensor_tests`)

- [ ] [`testadjoint`](../../tensor/test/testadjoint.cpp)
- [ ] [`testbasis`](../../tensor/test/testbasis.cpp)
- [ ] [`testdeltaprod`](../../tensor/test/testdeltaprod.cpp)
- [ ] [`testprodherm`](../../tensor/test/testprodherm.cpp)
- [ ] [`testred`](../../tensor/test/testred.cpp)
- [ ] [`testregularize`](../../tensor/test/testregularize.cpp)
- [ ] [`testscalarprod`](../../tensor/test/testscalarprod.cpp)
- [ ] [`testtensor`](../../tensor/test/testtensor.cpp)
- [ ] [`testtensorprod`](../../tensor/test/testtensorprod.cpp)
- [ ] [`testtensorsum`](../../tensor/test/testtensorsum.cpp)
- [ ] [`testtripleprod`](../../tensor/test/testtripleprod.cpp)
- [ ] [`testvectorbasis`](../../tensor/test/testvectorbasis.cpp)

### Lattice (`lattice_tests`)

The old search path included `siteoperator/test`. These files are in `lattice/test`.

- [ ] [`testcomplexsiteoperator`](../../lattice/test/testcomplexsiteoperator.cpp)
- [ ] [`testsitebasis`](../../lattice/test/testsitebasis.cpp)
- [ ] [`testsiteoperator`](../../lattice/test/testsiteoperator.cpp)

### Matrix products (`matrixproduct_tests`)

These sources are in `attic/matrixproduct-obsolete/test`.

- [ ] [`testdensity`](../../attic/matrixproduct-obsolete/test/testdensity.cpp)
- [ ] [`testmpstate`](../../attic/matrixproduct-obsolete/test/testmpstate.cpp)
- [ ] [`testpackunpack`](../../attic/matrixproduct-obsolete/test/testpackunpack.cpp)
- [ ] [`testperiodicwavefunction`](../../attic/matrixproduct-obsolete/test/testperiodicwavefunction.cpp)
- [ ] [`testscalardirectprod`](../../attic/matrixproduct-obsolete/test/testscalardirectprod.cpp)
- [ ] [`testsvd-decompose`](../../attic/matrixproduct-obsolete/test/testsvd-decompose.cpp)
- [ ] [`testtriangularaddition`](../../attic/matrixproduct-obsolete/test/testtriangularaddition.cpp)

### Common (`common_tests`)

- [ ] [`test_random`](../../common/test/test_random.cpp)
- [ ] [`testrunlengthcompressed`](../../common/test/testrunlengthcompressed.cpp)

### Quantum numbers (`quantumnumber_tests`)

- [ ] [`testcoupling`](../../quantumnumbers/test/testcoupling.cpp)

## Other test lists

These lists were separate from `alltests`. The extra linear algebra list
also named `testcomplexvector`, already counted above.

### Extra linear algebra (`linearalgebra_extra_tests`)

- [ ] [`testcprod`](../../linearalgebra/test/testcprod.cpp)
- [ ] [`testdiagonalmatrix`](../../linearalgebra/test/testdiagonalmatrix.cpp)
- [ ] [`testhermproduct`](../../linearalgebra/test/testhermproduct.cpp)
- [ ] [`testinnerprod`](../../linearalgebra/test/testinnerprod.cpp)
- [ ] [`testmatrixio`](../../linearalgebra/test/testmatrixio.cpp)
- [ ] [`testmatrixparallel`](../../linearalgebra/test/testmatrixparallel.cpp)
- [ ] [`testmatrixrangeslice`](../../linearalgebra/test/testmatrixrangeslice.cpp)
- [ ] [`testmatrixsection`](../../linearalgebra/test/testmatrixsection.cpp)
- [ ] [`testmatrixvectorviewmem`](../../linearalgebra/test/testmatrixvectorviewmem.cpp)
- [ ] `testparallelprod` — No matching source.
- [ ] [`testrangerange`](../../linearalgebra/test/testrangerange.cpp)
- [ ] [`testsliceblas`](../../linearalgebra/test/testsliceblas.cpp)
- [ ] [`testslicereal`](../../linearalgebra/test/testslicereal.cpp)
- [ ] [`testsvd`](../../linearalgebra/test/testsvd.cpp)
- [ ] [`testvectorrange`](../../linearalgebra/test/testvectorrange.cpp)

### Algorithms (`mp-algorithms_tests`)

- [ ] [`test-arnoldi`](../../mp-algorithms/test/test-arnoldi.cpp)
- [ ] `test-gmres` — No matching source.

### MPO (`mpo_tests`)

- [ ] [`test_operator_decompose`](../../mpo/test/test_operator_decompose.cpp)

### Persistent heap (`pheap_tests`)

The writer creates `testdata`. Both readers open and rewrite that file.
Give each reader a fresh copy if these become independent tests.

- [ ] [`testpheap-read`](../../pheap/test/testpheap-read.cpp)
- [ ] [`testpheap-read-xdr`](../../pheap/test/testpheap-read-xdr.cpp)
- [ ] [`testpheap-write`](../../pheap/test/testpheap-write.cpp)

## Individual test rules

These names appear in dependency rules outside the test lists.

### In the old search path

- [ ] [`testmatelem`](../../junk/testmatelem.cpp)
- [ ] [`testslice`](../../linearalgebra/test/testslice.cpp)
- [ ] [`testvectortransform`](../../linearalgebra/test/testvectortransform.cpp)

### In `attic/matrixproduct-obsolete/test`

- [ ] [`testcg`](../../attic/matrixproduct-obsolete/test/testcg.cpp)
- [ ] [`testlattice`](../../attic/matrixproduct-obsolete/test/testlattice.cpp)
- [ ] [`testmodel`](../../attic/matrixproduct-obsolete/test/testmodel.cpp)
- [ ] [`testmpopcompressed`](../../attic/matrixproduct-obsolete/test/testmpopcompressed.cpp)
- [ ] [`testmpoperator`](../../attic/matrixproduct-obsolete/test/testmpoperator.cpp)
- [ ] [`testmpstatesu2`](../../attic/matrixproduct-obsolete/test/testmpstatesu2.cpp)
- [ ] [`testmpstateu1`](../../attic/matrixproduct-obsolete/test/testmpstateu1.cpp)

### Without a matching source

- [ ] `spin1test`
- [ ] `testassoc`
- [ ] `testdlamch`
- [ ] `testdmrg`
- [ ] `testlanczos`
- [ ] `testmp`
- [ ] `testsite`
- [ ] `testsitebasis2`

## Experimental tools

Of the remaining entries in `experimental-tools` (line 217), only
`mp-fluctuation` has a source in `mp/`. Four are in `mp/old/`.

- [ ] [`mp-aux-project`](../../mp/old/mp-aux-project.cpp)
- [ ] [`mp-fluctuation`](../../mp/mp-fluctuation.cpp)
- [ ] `mp-idmrg` — Removed in [`c3007f94`](https://github.com/mptoolkit/mptoolkit/commit/c3007f94a821376b275f6914052bcbfaed626e44). CMake builds `mp-idmrg-3s` and `mp-idmrg-s3e`.
- [ ] [`mp-iprint`](../../mp/old/mp-iprint.cpp)
- [ ] [`mp-iproject`](../../mp/old/mp-iproject.cpp)
- [ ] [`mp-iupdate`](../../mp/old/mp-iupdate.cpp)

## Other MP commands

These names come from the individual tool rules (lines 475–602).
`mp-min-resid` is listed under utilities with the rest of `misc-progs`.

### In `mp/`

- [ ] [`mp-iexpectation`](../../mp/mp-iexpectation.cpp) — Compare the infinite-state case in [`mp-expectation`](../../mp/mp-expectation.cpp) before porting.

### In `mp/old/`

- [ ] [`mp-apply-multiple`](../../mp/old/mp-apply-multiple.cpp)
- [ ] [`mp-apply-opt`](../../mp/old/mp-apply-opt.cpp)
- [ ] [`mp-bdmrg`](../../mp/old/mp-bdmrg.cpp)
- [ ] [`mp-bicg`](../../mp/old/mp-bicg.cpp)
- [ ] [`mp-cg`](../../mp/old/mp-cg.cpp)
- [ ] [`mp-cg-sym`](../../mp/old/mp-cg-sym.cpp)
- [ ] [`mp-cv2`](../../mp/old/mp-cv2.cpp)
- [ ] [`mp-ddmrg`](../../mp/old/mp-ddmrg.cpp)
- [ ] [`mp-dmrg-init`](../../mp/old/mp-dmrg-init.cpp)
- [ ] [`mp-dmrg-resume`](../../mp/old/mp-dmrg-resume.cpp)
- [ ] [`mp-evolve-bonds`](../../mp/old/mp-evolve-bonds.cpp)
- [ ] [`mp-evolve-krylov`](../../mp/old/mp-evolve-krylov.cpp)
- [ ] [`mp-evolve-krylov-simple`](../../mp/old/mp-evolve-krylov-simple.cpp)
- [ ] [`mp-evolve-magnus`](../../mp/old/mp-evolve-magnus.cpp)
- [ ] [`mp-evolve-mixed`](../../mp/old/mp-evolve-mixed.cpp)
- [ ] [`mp-gmres`](../../mp/old/mp-gmres.cpp)
- [ ] [`mp-gmres-init`](../../mp/old/mp-gmres-init.cpp)
- [ ] [`mp-gmres-resume`](../../mp/old/mp-gmres-resume.cpp)
- [ ] [`mp-idump`](../../mp/old/mp-idump.cpp)
- [ ] [`mp-ieigen`](../../mp/old/mp-ieigen.cpp)
- [ ] [`mp-iexcitation`](../../mp/old/mp-iexcitation.cpp)
- [ ] [`mp-iexcitation2`](../../mp/old/mp-iexcitation2.cpp)
- [ ] [`mp-igradient`](../../mp/old/mp-igradient.cpp)
- [ ] [`mp-imake-transverse-lattice`](../../mp/old/mp-imake-transverse-lattice.cpp)
- [ ] [`mp-imake-transverse-lattice-folded`](../../mp/old/mp-imake-transverse-lattice-folded.cpp)
- [ ] [`mp-iorthogonalize`](../../mp/old/mp-iorthogonalize.cpp)
- [ ] [`mp-irename-symmetry`](../../mp/old/mp-irename-symmetry.cpp)
- [ ] [`mp-ireorder-symmetry`](../../mp/old/mp-ireorder-symmetry.cpp)
- [ ] [`mp-ispectral-expansion`](../../mp/old/mp-ispectral-expansion.cpp)
- [ ] [`mp-iwigner-eckart`](../../mp/old/mp-iwigner-eckart.cpp)
- [ ] [`mp-pwfrg`](../../mp/old/mp-pwfrg.cpp)
- [ ] [`mp-simple-marshall-qmc`](../../mp/old/mp-simple-marshall-qmc.cpp)
- [ ] [`mp-simplecg`](../../mp/old/mp-simplecg.cpp)
- [ ] [`mp-simplecg-sym`](../../mp/old/mp-simplecg-sym.cpp)
- [ ] [`mp-simplegmres`](../../mp/old/mp-simplegmres.cpp)
- [ ] [`mp-trotter`](../../mp/old/mp-trotter.cpp)

### Without a matching source

- [ ] `mp-idmrgx` — Removed in [`5ebb9778`](https://github.com/mptoolkit/mptoolkit/commit/5ebb9778c4bc16dff115cdc8ca80e66460eac92b).
- [ ] `mp-iinfo` — Merged into `mp-info` in [`5a9bbd8e`](https://github.com/mptoolkit/mptoolkit/commit/5a9bbd8e46c732cadf229b19218cc96671881068).
- [ ] `mp-iparity`
- [ ] `pp-iortho` — Possible spelling error. [`mp/old/mp-iortho.cpp`](../../mp/old/mp-iortho.cpp) prints `mp-iortho` in its usage text.

## Utilities

### `misc-progs`

- [ ] [`mp-min-resid`](../../mp/old/mp-min-resid.cpp) — In `mp/old/`.
- [ ] [`seqgen2`](../../misc/seqgen2.cpp)
- [ ] [`tridiag-kspace`](../../misc/tridiag-kspace.cpp)
- [ ] [`untridiagonalize`](../../misc/untridiagonalize.cpp)

### `mp-misc`

The dependency rule used this variable at line 355, before its definition
at line 504. Both names are included for review.

- [ ] [`make-vb-state`](../../misc/make-vb-state.cpp)
- [ ] [`make-vb-su2`](../../misc/make-vb-su2.cpp)

### Other utility rules

- [ ] [`averagecorr`](../../utils/averagecorr.cpp)
- [ ] [`cgcalculator`](../../quantumnumbers/cgcalculator.cpp)
- [ ] [`diag-list`](../../utils/diag-list.cpp)
- [ ] [`get-k`](../../misc/get-k.cpp)
- [ ] [`kondo-exactdiag`](../../junk/kondo-exactdiag.cpp)
- [ ] [`make-pi`](../../misc/make-pi.cpp)
- [ ] [`make-pi-u1`](../../misc/make-pi-u1.cpp)
- [ ] [`qshifttop`](../../utils/qshifttop.cpp) — The rule linked the PBS client library. This utility changes queue order.
- [ ] [`readsurf`](../../misc/readsurf.cpp)
- [ ] [`seqgen`](../../misc/seqgen.cpp)
- [ ] `seqgen-dm` — No matching source.
- [ ] `spin1` — No matching source.
- [ ] [`spin1-unit`](../../misc/spin1-unit.cpp)
- [ ] [`spin2`](../../misc/spin2.cpp)

## Benchmarks

- [ ] `bench-rotate` — Removed in [`93714156`](https://github.com/mptoolkit/mptoolkit/commit/93714156e02f2b31abced59e1117f03584c9f415).
- [ ] `bench-tripleprod` — Removed in [`93714156`](https://github.com/mptoolkit/mptoolkit/commit/93714156e02f2b31abced59e1117f03584c9f415).
- [ ] `benchtripleprod` — Only listed in the unused `benchmarks` variable. Compare `bench-tripleprod`.
- [ ] [`perf-sparse`](../../linearalgebra/test/perf-sparse.cpp)

## Examples

None of the eight explicit paths exists. The similarly named
[`linearalgebra/examples/example1.cpp`](../../linearalgebra/examples/example1.cpp)
has a different path.

- [ ] `examples/example1`
- [ ] `examples/la-tng/vectorexample`
- [ ] `examples/linearalgebra/matrix-example1`
- [ ] `examples/pheap/example1`
- [ ] `examples/pheap/example2`
- [ ] `examples/pheap/example3`
- [ ] `examples/pheap/example4-init`
- [ ] `examples/pheap/example4-resume`

## Sources found only through the generic rule

The old `% : %.cpp` rule (lines 289–291) could also pick up unnamed
programs. A search for `int main(...)` in the old source directories
found 39 more `.cpp` files without a named target in either build. They
are excluded from the 190 above. The rule alone did not guarantee that
their dependencies would link.

| Source directory | File names without `.cpp` |
|---|---|
| [`junk/`](../../junk/) | `info`, `itime`, `itime4`, `lanczos`, `su2hubbard-old` |
| [`linearalgebra/`](../../linearalgebra/) | `deductiontest`, `sparsetest`, `testdgemm`, `testsimdiag`, `vectorreftest`, `vectortest` |
| [`linearalgebra/test/`](../../linearalgebra/test/) | `boosttest`, `testapplybinary`, `testcompressedmatrix`, `testeigensymmetric`, `testswap`, `testtranspose`, `ublas-test` |
| [`misc/`](../../misc/) | `binder`, `continued-fraction`, `find-fisher`, `heisenberg-energy`, `lr-itf-test`, `make-tj-op`, `momentum-projector`, `spin1chain-minenergy`, `test-polynomial`, `xx-exact`, `xx-neel-exact` |
| [`misc/oogl/`](../../misc/oogl/) | `example`, `oogl_test` |
| [`mp/`](../../mp/) | `mp-icdmrg`, `mp-idmrg-ee` |
| [`pheap/test/`](../../pheap/test/) | `testpheap` |
| [`tensor/test/`](../../tensor/test/) | `testdeltashift`, `testtensor2` |
| [`utils/`](../../utils/) | `SSF-FourierTransform-YC_EfficientNumbering`, `SSF-FourierTransform-YC_OldNumbering`, `linearfit` |
