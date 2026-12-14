# Finding orthogonal states with finite DMRG

Use `--orthogonal FILE` once for each state to exclude. The Lanczos solver in
`mp-dmrg`, `mp-dmrg-3s` and `mp-dmrg-2site` minimizes the energy in the
orthogonal complement of their span. Each run updates the file given by
`-w`. Keep the reference states in separate files.

## Example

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

## Interpreting the diagnostics

- References must have the same length, symmetries and local bases as the
  trial state. The solver skips other total quantum number sectors, which are
  already orthogonal. References can be rescaled, repeated or nonorthogonal.
- The solver forms an orthonormal basis of the normalized reference span
  once. For `n` references in the target sector, it drops Gram eigenvalues
  at or below `64 * n * epsilon` times the largest eigenvalue, where
  `epsilon` is double-precision machine epsilon. At each step a local SVD
  treats singular values at or below `1e-12` as zero.
- With `-vv`, inspect the local dimension, constraint rank and overlap after
  each truncation. If no local direction satisfies the constraints, the
  solver chooses the direction with the smallest overlap and continues
  sweeping. This can happen near a boundary, especially for product states.
- Each half-sweep reports the overlap with the reference subspace. After
  the last sweep the solver recomputes the overlaps on the reconstructed
  MPS. If the subspace overlap or any individual overlap exceeds
  `--orthogonal-tol` (default `1e-10`), the command fails before saving.
  Try more sweeps, a larger bond dimension or a two-site calculation.
- `--orthogonal` requires the Lanczos solver and is incompatible with
  `--evolve`.
