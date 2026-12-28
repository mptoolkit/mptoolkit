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
The energy origin depends on the **unit-cell cut** as well as the bulk
energy densities. The code subtracts the energy of terms crossing the
cut in a periodic continuation of the **left** background. Denote that
bond energy by `bL`. It is printed as `Bond energy` with `-v`.

Let `eL` and `eR` be the bulk energies **per site**. If the two edges
of the window `[x, y)` fall on unit-cell boundaries in their respective
backgrounds, the constant offsets in the environments add up to

```text
x eL - y eR - bL
```

Positions are measured from the cut before site 0. For a partial cell,
the code contracts the remaining sites explicitly. Moving an environment
outward by a whole cell subtracts that cell's bulk energy. This keeps the phase
reference fixed as the window grows or a saved state is resumed. Terms
supplied via `--window-operator` still contribute to the phase.

For `4*sum_unit(Sz(0)*Sz(1))`, flipping one spin in a Néel background
changes two bond energies from −1 to +1. The overlap with the initial
excitation is `exp(-4i t)`.

For a domain wall, **changing the origin** can shift the phase even
when the two bulk densities agree. For the same Hamiltonian, consider
two ways of cutting the same chain one site apart. Each string below
gives one repeating cell on each side, with `u` for up and `d` for down.

| Left cell | Right cell | Actual bond energy at the cut | `bL` | Reported energy |
| --- | --- | ---: | ---: | ---: |
| `uudd` | `uddu` | −1 | −1 | 0 |
| `uddu` | `dduu` | −1 | +1 | −2 |

Both bulk densities vanish. At `t = 0.5` the overlaps with the respective
initial states are `1` and `exp(i)`. Use the same cut when comparing
spectra. An energy offset shifts the frequency origin, which can also
matter when comparing against older runs.
