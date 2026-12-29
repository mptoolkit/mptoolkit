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

The cut-independence results below assume that the interactions crossing
a bond are absolutely summable. This includes finite-range interactions
and exponentially decaying tails. For bounded two-site operators with
couplings `J(d)`, a sufficient condition is that `sum_d d |J(d)|` converges.
There are `d` pairs at distance `d` across a given bond. Undamped strings
need a separate choice of boundary condition, discussed below.

Let `eL` and `eR` be the bulk energies per site. If the window edges
`[x, y)` fall on cell boundaries of their respective backgrounds, the
scalar correction to the window Hamiltonian is

```text
x eL - y eR - left_offset - right_offset
```

For a partial cell, the correction follows the trailing MPO diagonal
from the left and the adjoint of the leading diagonal from the right.
These diagonals can differ inside a cell even when both give the
identity over a full cell. For example, in `sum_k(pi,2*Sz(0))` the
leading diagonal changes sign at each site. On the spin-½ Néel state
`ud|ud`, this field and `sum_unit(sites=2,2*Sz(0)-2*Sz(1))` both give
zero excess energy for any window edges, including during growth.

The bond before site 0 is where the subtraction switches from the left
bulk energy density to the right. Moving this **reference bond** one
site to the right changes the excess energy by `eR - eL`, since one
site now counts against the left bulk. Under the summability condition
above, the phase is independent of the cut for equal densities. For
unequal densities, compare runs at the same physical reference bond.
If that bond lies before site `c` in the current coordinates, the energy
referred to it is `E(c) = E(0) + c (eR - eL)`.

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
`1 - q`. The Hamiltonian solver treats `|1 - q| < 1e-12` as an identity.
For a detectable decay in this interval, `mp-ibc-tdvp` reports an
unresolved MPO decay and stops before evolution. Dropping the tail
can produce a finite phase error even for a very small coupling.

When all diagonal entries at a site agree, the normalized trace uses
that value directly. Averaging identical entries can change the last
bit. This matters even above the cutoff because the derivative of
`1/(1-q)` is `1/(1-q)^2`. For example,
`sum_string_inner(Sz(0),(1-g)*I(0),g*I(0))` is the uniform field
`sum_unit(Sz(0))` for `0 < g < 1`. Rounding the denominator can give
this field a spurious wall energy. Before dividing, the code also
checks whether the Hamiltonian solver classifies the channel as an
identity.

A string of phases can return to unity up to rounding. For example,
`exp(i*pi)` and `-1` both give an identity over two sites. A nonzero
residual is accepted only if it is within `8 p` times double precision
machine epsilon over `p` sites and each factor's squared modulus is
consistent with rounding a unit phase. This requires exactly ±1 or ±i
on the coordinate axes. For other angles, a decay comparable to the
rounding of the two components can be indistinguishable from a phase.

Non-unit scalar factors may also multiply to one. When their computed
product is one, the code verifies that equality using exact rational
arithmetic on the stored coefficients. This accepts `2 × 0.5` and
detects the decay in `(1+d)(1-d) = 1-d^2` even when floating-point
multiplication rounds the result to one. If the solver classifies the
channel as an identity but the diagonal entries at a site disagree,
`mp-ibc-tdvp` stops. A trace rounded to one cannot establish that the
channel is an identity.

The diagnostic gives the channel, cell length and gap. For a per-site
factor `r`, the factor over `p` sites is `q = r^p`. Repeating the unit
cell can therefore bring the gap above the threshold. The `--gmrestol`
option controls the linear solve and leaves this threshold unchanged.

### Numerical limits for extremely long tails

Passing the unity check and meeting the GMRES tolerance do not guarantee
an accurate wall energy. For a multi-site string with `q` close to one,
the trace and Hamiltonian contractions can round differently. Subtracting
the large bulk contributions can then leave a spurious energy and phase.
For example, permuting the three scalar factors `(1-d, 1-d, 1+d)` with
`d = 2^-27` can change the computed wall energy even though the product
is unchanged. This tail decays over about 400 million sites.

Where possible, express a uniform field directly as an on-site term.
For very long tails, check the excess energy and complex overlap against
an equivalent representation of the interaction. The decay length alone
does not give a reliable error bound.

### Undamped strings

An intermediate identity channel has a free constant. The solver sets
it to zero at the cell boundary. With nonzero local polarization, moving
that boundary can change the answer even at equal bulk densities.

For example, take `sum_string_inner(Sz(0),r*I(0),Sz(0))` on the Néel
wall `ud|du`. The wall reverses the sign of the `d` pairs crossing
it at distance `d`. For `0 < r < 1`, the energy at either cut is

```text
E(r) = -1/2 sum_{d >= 1} d (-1)^d r^(d-1) = 1 / (2 (1+r)^2).
```

The limit as `r` approaches one is 1/8. At `r = 1` the series diverges.
Setting `r = 1` directly gives 0 at this cut and 1/2 when the origin
moves one site left on the same physical chain. To study the limit
from below, use resolved decays and extrapolate.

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
