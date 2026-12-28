# Phase and normalization in TDVP

For real-time evolution, adding a constant `c` to the energy multiplies
the state by `exp(-i c t)`. In imaginary time the same shift changes the
log norm by `-c β`. Normalized expectation values and the magnitude of a
normalized overlap are insensitive to both changes. To test the stored
state, compare the **complex** overlap and, for an infinite MPS, the
log amplitude reported by `mp-info`.

## Site and bond steps

Each local Lanczos exponential returns a normalized tensor. Its complex
phase stays in the tensor, and the logarithm of its norm is accumulated
separately. When the input is an eigenvector with eigenvalue `a`, the
Krylov space has dimension one. The exponential still contributes
`exp(Θ a)`, with `Θ = -i Δt` for a forward site step and `Θ = i Δt` for a
backward bond step. For example, on four sites with one identity term
per site, both one-site and two-site finite TDVP give phase `-4t`.

## Infinite unit cells

`mp-itdvp` stores the phase and log amplitude **per unit cell**. A
constant shift per site must therefore be multiplied by the number of
sites in the cell. Normalizing discards the log norm and preserves the
phase.

When repeating a trial sweep, restore the starting log norm before
evolving the boundary bond backwards. Only the accepted trial contributes.
The first trial has no backward boundary step, so remove the scalar shared
by the environments using the expectation of the effective bond Hamiltonian
in the initial boundary matrix. The resulting site and bond exponentials
already include the extensive scale. Applying another energy phase or
norm factor would count it twice.

An exact example is a product of independent Heisenberg dimers, each
initially up-down. The singlet and triplet have equal weights and energies
−3/4 and 1/4. The overlap per cell is `exp(i t/4) cos(t/2)` in real time.
In imaginary time the log norm per cell is `β/4 + log(cosh(β))/2`.
These values hold with the dimer inside a cell or across the cell boundary.

## Infinite boundary conditions

`mp-ibc-tdvp` evolves a finite window between stationary backgrounds.
Its energy and phase are measured relative to the bulk energies on the
two sides of the cut before site 0. This fixes the energy origin even if
the two backgrounds have different energy densities.

Write `eL` and `eR` for the bulk energies **per site**. For a window
covering sites `[x, y)`, the left and right environments contribute the
reference terms `x eL` and `-y eR`. For identical densities this removes
the energy of exactly `y - x` bulk sites. Moving an environment outward
by a whole cell subtracts the corresponding bulk energy per cell. Adding
stationary sites to the window then leaves the excitation phase unchanged.
Terms supplied via `--window-operator` still contribute to the phase.

For example, flipping one spin in a Néel state with Hamiltonian
`4*sum_unit(Sz(0)*Sz(1))` changes two bond energies from −1 to +1.
The overlap with the initial excitation is `exp(-4i t)`, independent of
window growth or a restart. Compare spectra from older runs with care,
since a background phase can shift their frequency origin.
