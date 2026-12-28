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
It reports the excess energy relative to the left bulk before site 0
and the right bulk from site 0 onwards. Terms supplied with
`--window-operator` contribute in full. Growing the window or resuming a
saved state preserves the reference.

Let `eL` and `eR` be the bulk energies per site. If the window edges
`[x, y)` fall on cell boundaries of their respective backgrounds, the
scalar correction to the window Hamiltonian is

```text
x eL - y eR - left_offset - right_offset
```

For a partial cell, the code contracts the remaining sites explicitly.

The bond before site 0 is where the subtraction switches from the left
bulk energy density to the right. Moving this **reference bond** one
site to the right changes the excess energy by `eR - eL`, since one
site now counts against the left bulk. For equal densities the phase
is independent of the cut. For unequal densities, compare runs at the
same physical reference bond. If that bond lies before site `c` in
the current coordinates, the energy referred to it is
`E(c) = E(0) + c (eR - eL)`.

### Choosing the offsets

Compute two offsets for each periodic background separately. Joining
its own left and right halves must give zero excess energy. This fixes
the **sum** of its offsets to the energy `b` of terms crossing the cut.
To fix their **difference**, give the two halves the same mean scalar
contribution over all cuts of the cell. This symmetric convention
accounts for variations in the on-site energies even when no terms
cross the cut.

For a cell of length `p`, take the expectation of the left Hamiltonian
environment after adding the first `k` sites, and call this `U(k)`.
Define `V(k)` similarly from the right using the last `k` sites.
Both contain the same mean bulk term for `k` sites, which cancels in
their difference. The offsets for this background are

```text
d = mean[U(k) - V(k)] over k = 0, ..., p-1
left_offset  = (b + d) / 2
right_offset = (b - d) / 2
```

Use the left offset of the left background and the right offset of the
right background. The `-v` output gives both bond energies and the two
offsets used. Repeating a cell leaves the offsets unchanged because each
extra whole cell contributes equally to the prefix and suffix energies.

To check the change of reference, let `u` and `v` be the energies of
terms ending and starting at the first site of a bulk cell. Count
on-site terms in both. Advancing the cut by one site changes `b` by
`v - u`. Each prefix loses `u` and gains a new endpoint whose energy
averages to the bulk density `e`. The corresponding suffix gains `v`
and loses an average of `e`. The two offsets therefore change by
`e - u` and `v - e`, respectively. For the same wall, the raw window
energy changes by `vR - uL`. Subtracting the changes in the offsets
leaves exactly `eR - eL`.

### Examples

For `4*sum_unit(Sz(0)*Sz(1))`, flipping one spin in a Néel background
changes two bond energies from −1 to +1. The overlap with the initial
excitation is `exp(-4i t)`.

With the same Hamiltonian, consider two cuts of the same domain wall
one site apart. Each string gives one repeating cell, with `u` for up
and `d` for down. The bond energies alternate between −1 and +1 in
each bulk. Two consecutive −1 bonds meet at the wall.

| Left cell | Right cell | Bond at the cut | Left offset | Right offset | Excess energy |
| --- | --- | ---: | ---: | ---: | ---: |
| `uudd` | `uddu` | −1 | −½ | +½ | −1 |
| `uddu` | `dduu` | −1 | +½ | −½ | −1 |

The overlap with each initial state is `exp(i t)`. For an example with
only on-site terms, take `2*sum_unit(Sz(0))` and the wall `ud|du`. No
term crosses the cut. The two adjacent down spins give an excess energy
of −1. Both offsets are +½, entirely from the prefix and suffix terms.

For unequal densities, replace the right cell in the table with `uuuu`.
The densities are now 0 and +1. Moving the reference bond one site to
the right changes the energy from −1 to 0.
