# Targeting excited states with finite DMRG

Use `--orthogonal FILE` once for each state to exclude. The Lanczos solver in
`mp-dmrg`, `mp-dmrg-3s` and `mp-dmrg-2site` minimizes the energy in the
orthogonal complement of their span. Each run updates the file given by
`-w`. Keep the reference states in separate files.

Use `--penalty FILE --penalty-weight VALUE` to raise the energy of a
reference state. A finite penalty allows residual overlap. Both options
require Lanczos without `--evolve`, and you can combine them in one run.

## Explicit orthogonality

Find three low-energy states of an open chain of 32 spinless fermion sites
at half filling. Start each search from a copy of the same trial state.

```sh
spinlessfermion-u1 -o lat
mp-random -l lat -u 32 -q 16 -s 1 -o ground --quiet
cp ground first
cp ground second
mp-dmrg-2site -w ground -H lat:H_t -m 16x2,32x4,48x4
mp-dmrg-2site -w first -H lat:H_t -m 16x2,32x4,48x4 --orthogonal ground
mp-dmrg-2site -w second -H lat:H_t -m 16x2,32x4,48x4 --orthogonal ground --orthogonal first
mp-attr second LastEnergy
mp-overlap --mag --quiet ground second
mp-overlap --mag --quiet first second
```

The three energies should be close to −20.016388, −19.826060 and −19.636594.
The last level is doubly degenerate. To explore the rest of that level,
exclude all three saved states in another run. Finish each run before using
its output as a reference. A small overlap alone does not identify the next
eigenstate. Check energy convergence as well. `LastEnergy` comes from the
last local solve, so truncation can change the energy of the saved MPS.

## Energy penalties

With the same lattice and saved states, try a penalty for the ground state
in a fresh search for the first excitation.

```sh
mp-random -l lat -u 32 -q 16 -s 1 -o trial --quiet
mp-dmrg-2site -w trial -H lat:H_t -m 16x2,32x4,48x4 --penalty ground --penalty-weight 1
mp-overlap --mag --quiet ground trial
```

The solver minimizes the physical energy plus `λ ‖Pψ‖²` for a normalized
state `ψ`. The projector `P` selects the span of all the `--penalty` files.
Specify one finite, positive `--penalty-weight` in energy units for the
whole span. A repeated file or a change of normalization leaves the
penalty unchanged.

For exact lower eigenstates, choose a weight greater than the gap from
the lowest penalized energy to the desired level. Here the first gap is
about 0.19033. A weight of 0.15 leaves the ground state lowest, while 1
puts it above the first excitation. For approximate references, increasing
the weight can reduce residual overlap. Check the overlaps and the physical
energy separately. Very large weights can make the local solve harder.

An independent trial state is useful because an exact reference can
remain an eigenvector after its energy is shifted. On the first half-sweep,
if Lanczos stops in one iteration inside the penalty span, the solver also
tries a random start and keeps the lower penalized objective.

To impose strict orthogonality to the ground state and penalize overlap
with the first excitation, use separate reference lists.

```sh
mp-random -l lat -u 32 -q 16 -s 1 -o mixed --quiet
mp-dmrg-2site -w mixed -H lat:H_t -m 16x2,32x4,48x4 --orthogonal ground --penalty first --penalty-weight 1
```

The solver forms the two global spans independently. It applies the
penalized Hamiltonian within the allowed space. Only the `--orthogonal`
references must satisfy `--orthogonal-tol` before saving.

## Interpreting the diagnostics

- `Energy` and `LastEnergy` report the physical energy from the local solve.
  With penalty references, the program recomputes `Final energy` and the
  normalized overlaps on the reconstructed MPS. `Final penalty` is the
  energy added to obtain `Final penalized energy`. Use `-vv` to inspect
  local contributions before truncation and overlaps afterwards.
- References must have the same length, symmetries and local bases as the
  trial state. The solver skips other total quantum number sectors, which are
  already orthogonal. References can be rescaled, repeated or nonorthogonal.
- The solver forms an orthonormal basis of each global reference span
  once. For `n` references in the target sector, it drops Gram eigenvalues
  at or below `64 * n * epsilon` times the largest eigenvalue, where
  `epsilon` is double-precision machine epsilon. For hard constraints a
  local SVD treats singular values at or below `1e-12` as zero. For the
  penalty the solver keeps the local images at their actual norms.
- With `-vv`, inspect the local dimension, constraint rank and overlap after
  each truncation. If no local direction satisfies the constraints, the
  solver chooses the direction with the smallest overlap and continues
  sweeping. This can happen near a boundary, especially for product states.
- Each half-sweep reports the overlap with the reference subspace. After
  the last sweep the solver recomputes the overlaps on the reconstructed
  MPS. If the hard subspace overlap or any hard reference overlap exceeds
  `--orthogonal-tol` (default `1e-10`), the command fails before saving.
  Try more sweeps, a larger bond dimension or a two-site calculation.
