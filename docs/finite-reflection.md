# Reflecting a finite wavefunction

By default, `mp-reflect` reverses the order of the physical sites. It
preserves the total quantum numbers and the complex amplitude. It does
not conjugate the coefficients or insert fermionic exchange signs.

```sh
mp-reflect psi reversed
mp-overlap --real psi reversed
mp-overlap --reflect --real psi psi
```

The last two commands give the same real part of the overlap.
`mp-overlap --reflect` reflects its **second** argument in memory.
To measure reflection parity, divide the signed overlap by the ordinary
self-overlap. Using the magnitude alone loses the distinction between
even and odd states.

Omitting the output file in `mp-reflect psi` replaces `psi` in place.

## Applying the model's local reflection

Pass `-l` or `--lattice` to apply the local operator `R` at each input
site before reversing the chain. The input length must be a multiple
of the lattice unit cell size. Each site must define a scalar, unitary
`R` on the corresponding input basis.

```sh
hubbard-u1su2 -o lat
mp-construct -l lat --finite -o left double:empty
mp-construct -l lat --finite -o right empty:double
mp-overlap --reflect --real right left
mp-overlap --reflect --lattice lat --real right left
mp-reflect -l lat left reflected
mp-overlap --real right reflected
```

The three overlaps are $+1$, $-1$ and $-1$. In the
[Hubbard site model](../models/fermion-u1su2.h), `R` changes the sign
of double occupancy. The fermion parity operator `P` changes the sign
of single occupancy.

## Fixed-particle-number phase

Take Fock-space reflection to fix the vacuum and send
$c^\dagger_{j,\sigma}$ to $c^\dagger_{L+1-j,\sigma}$, preserving the
ordering of modes within each site. Reversing sites exchanges every
pair of fermions on different sites. For occupations $n_j$ and
$N=\sum_j n_j$ the sign factors as

$$
(-1)^{\sum_{i<j} n_i n_j}
= (-1)^{N(N-1)/2} \prod_j (-1)^{n_j(n_j-1)/2}.
$$

When the model defines $R_j=(-1)^{n_j(n_j-1)/2}$, the lattice option
supplies the product on the right. For a fixed $N$, **multiply the
returned state or signed overlap by** $(-1)^{N(N-1)/2}$ **to obtain
Fock-space reflection**. Both tools leave this factor to the caller.
It is $+1$ for $N=0,1\pmod 4$ and $-1$ for $N=2,3\pmod 4$.

In the example, $N=2$ so the additional minus sign restores $+1$.
With one fermion on each site, both local factors are $+1$ and the
additional minus sign accounts for exchanging the two fermions.

The distinction matters even for the magnitude of an overlap. The
two-site, two-electron ground state of the hopping Hamiltonian has
equal weights in the spin singlet and the symmetric doublon-hole pair.
Their contributions to the plain reflection overlap cancel. Including
`R` gives $-1$ and the fixed-$N$ phase gives physical parity $+1$.

If a state mixes sectors with different phases, apply the correction
sector by sector. For other definitions of `R`, check the model's
convention before interpreting the sign.
