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

### Which sites carry the energy?

An interface energy needs a convention for assigning local energies.
Use the physical lattice sites as the tensor factors. For a site of
dimension `q`, decompose its operator space into the identity and the
traceless operators using the complementary projections

```text
P(A) = I tr(A)/q
Q(A) = A - P(A).
```

The projections on different sites commute. Applying them site by site
gives a unique expansion by support, independent of how the Hamiltonian
was grouped or compressed. Assign half of each nonconstant interaction
to the first site of its support and half to the last. An on-site field
belongs entirely to its own site. A constant cancels against the bulk
subtraction.

For example, with `Z = 2 Sz`, the term `(Z(0) + I(0)) Z(1)` contains
both an interaction and a field on site 1. In a compressed MPO the field
may share a channel with the interaction. Counting the field as starting
on site 0 would give the wrong phase.

One real-space definition is to sum these site energies over a long
interval, subtracting `eL` or `eR` on the appropriate side of the
reference bond. Average each distant endpoint independently over a
period of its own bulk to remove the oscillating remainder. Moving the
reference bond one site to the right leaves all site energies unchanged
and replaces one subtraction of `eR` by `eL`. This gives the shift
`eR - eL` even for nonuniform bulks.

### Computing the offsets

The implementation works directly with the MPO. For each periodic
background, join the unshifted left and right Hamiltonian environments
through its Schmidt matrix. Call the resulting scalar `b`. Subtracting
offsets that sum to `b` makes this join cost zero excess energy.

For a cell of length `p`, extend the left environment by the first
`k` sites and close its open channels with the normalized physical trace
over the remaining half-chain. Call the expectation `U(k)`. Define
`V(k)` analogously from the right using the last `k` sites. The trace
kills every product with a traceless factor outside the retained half,
including products in a shared channel. Its periodic boundary vectors
use only the MPO and are shared by both backgrounds.

Taking the mean difference over all cuts implements the symmetric
endpoint assignment. The left contraction counts an interaction when
its last site enters and the right contraction when its first site
enters. Equal lengths cancel the mean bulk contribution.

```text
d = mean[U(k) - V(k)] over k = 0, ..., p-1
left_offset  = (b + d) / 2
right_offset = (b - d) / 2
```

Use the left offset of the left background and the right offset of the
right background. The `-v` output gives the two unshifted contractions
as bond energies and the offsets used. Individual environment scalars
can depend on the MPO representation. The excess energy combines both
offsets with the window energy, cancelling that dependence.

### Geometric tails close to unity

For a geometric interaction, let `q` be the diagonal factor over one
MPO cell. The trace calculation sums a tail by dividing its source by
`1 - q`. An exact identity channel has a separate solution. If
`0 < |1 - q| < 1e-12`, the Hamiltonian solver treats the channel as an
identity. In this case `mp-ibc-tdvp` reports an unresolved MPO decay
and stops before evolution. Dropping the tail can produce a finite
phase error even for a very small coupling.

The diagnostic gives the channel, cell length and gap. For a per-site
factor `r`, the factor over `p` sites is `q = r^p`. Repeating the unit
cell can therefore bring the gap above the threshold. The `--gmrestol`
option controls the linear solve and leaves this threshold unchanged.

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

For `sum_unit(sites=2,4*Sz(0)*Sz(1)+2*Sz(1))` and the wall `du|dd`,
the site energies are `(-½,+½)` in the left bulk and `(+½,-½)` in the
right. Both bulk means vanish. Each half contributes +¼ after averaging
its distant endpoint, so the excess energy is +½. Splitting the field
into a separate `sum_unit` gives the same result. Moving the origin right
by one site gives `ud|dd` with `sum_unit(sites=2,2*Sz(0)+4*Sz(1)*Sz(2))`
and the same phase.
