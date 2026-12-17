# Mixed canonicalization of an infinite MPS

`mixed_canonicalize` takes a nonzero, possibly ungauged unit cell and returns
both canonical forms with the same Schmidt bases. It is experimental and
intended for states with a simple dominant transfer fixed point. The existing
constructors and the default behaviour of `mp-iapply` are unchanged.

## Try it

Run this in a scratch directory with the tools and models on the search path.

```sh
spinchain-u1 -o lat
mp-construct -l lat -o uud -r 2 0.5:0.5:-0.5
mp-iapply --mixed-canonical -v \
    'lat:prod_unit(cells=3,I(2)+1e-10*i*Sp(2)*Sm(3))' uud tiny
mp-check-ortho tiny
mp-expectation tiny 'lat:Sm(5)*Sp(6)'
```

The boundary pair is proportional to
$|\downarrow\uparrow\rangle+i\epsilon|\uparrow\downarrow\rangle$ with
$\epsilon=10^{-10}$. The small probability is about $10^{-20}$, yet the
coherence is $i\epsilon/(1+\epsilon^2)$. This is a direct check on the state
that complements the orthogonality diagnostics. To reorthogonalize an existing
state, apply `'lat:prod_unit(I(0))'` with the appropriate lattice.

The CLI writes the left-canonical result and keeps the input log amplitude
per extended cell, as in the usual `mp-iapply` path. The C++ interface
returns both forms and measures the log amplitude of the supplied tensors.

```cpp
#include "wavefunction/mixed_canonical.h"

// psi is a LinearWavefunction and shift is the unit-cell QuantumNumber.
MixedCanonicalOptions options;
auto pair = mixed_canonicalize(psi, shift, options);
auto const& left = pair.Left;
auto const& right = pair.Right;
```

## Why the centre is enough

For sites $j=1,\ldots,p$, write the original matrices as $M_j^s$. Seek
column isometries $A_j^s$ and row isometries $B_j^s$ obeying

$$
\sum_s A_j^{s\dagger} A_j^s = I,\qquad
\sum_s B_j^s B_j^{s\dagger}=I,\qquad
A_j^s C_j = C_{j-1} B_j^s .
$$

Multiplying the last identity by $A_j^{s\dagger}$ and summing gives the
mixed transfer equation

$$
C_j = \mathcal T_j(C_{j-1})
    = \sum_s A_j^{s\dagger} C_{j-1} B_j^s,\qquad
C_0=\Delta_Q(C_p).
$$

Here $\Delta_Q$ is the toolkit's `delta_shift` from the right boundary
back to the left. The bra is left canonical and the ket is right canonical.
In independent virtual bases the eigenmatrix is a general matrix $C$.
Its **singular values** are the Schmidt values. In common Schmidt bases the
eigenmatrix itself is $\Lambda$. A density fixed point would instead have
eigenvalues $\lambda_i^2$, so an absolute error in that fixed point can
obscure small but observable amplitudes.

There is a useful converse. Stack $C_{j-1} B_j^s$ vertically over $s$.
The map onto the columns of the stacked $A_j$ is an orthogonal projection.
For $C_j=\mathcal T_j(C_{j-1})$, Pythagoras gives

$$
\sum_s \|C_{j-1}B_j^s-A_j^s C_j\|_F^2
= \|C_{j-1}\|_F^2-\|C_j\|_F^2.
$$

In exact arithmetic the right side telescopes to zero over a closed cell.
In floating point, a cell closure error of order $\delta$ could still hide a
local error of order $\sqrt{\delta}$. The implementation evaluates each
difference on the left directly.

## Obtaining both isometries from the input

1. Sweep from the left and from the right, starting with normalized identities
   on the two boundary bases. At each site use a symmetry-resolved thin SVD
   of the corresponding reshaped tensor to factor

   $$
   L_{j-1} M_j^s = a_j A_j^s L_j,\qquad
   M_j^s R_j = b_j R_{j-1} B_j^s .
   $$

   For an SVD $U D V^\dagger$ in a forward sweep, keep $U$ as the isometry
   and pass $D V^\dagger$ along the cell. In a backward sweep, keep
   $V^\dagger$ and pass $U D$. The positive scalars $a_j,b_j$ normalize
   the factors in the Frobenius norm with the symmetry degrees included.

2. At the last cut of each sweep take the polar isometry $U V^\dagger$.
   The outgoing boundary factors are $V D V^\dagger$ and $U D U^\dagger$
   respectively. Transport them by $\Delta_Q$ and $\Delta_{Q^\dagger}$,
   then repeat until the factors close in the input bases. Check that
   $\sum_j\log a_j$ and $\sum_j\log b_j$ agree. Their mean gives the
   log amplitude per cell.

   These are iterations on **factors**. In exact arithmetic their Gram
   matrices would follow normalized transfer power iterations. The code
   never forms these density matrices. It uses short Anderson extrapolation
   with a fallback to a plain sweep. Redirect large backward extrapolations
   along the ordinary sweep direction to reduce the risk of selecting a
   subdominant block. Near convergence, try a scalar extrapolation along
   the last change to reduce the residual further. For a poorly
   conditioned boundary factor, repeat in its preliminary singular basis.
   Applying the same unitary at both ends with the correct charge shift
   preserves the cell and reduces cancellation in small rows or columns.

3. The two factorizations imply
   $a_j A_j^s L_j R_j=b_j L_{j-1} R_{j-1} B_j^s$.
   Taking norms gives $a_j\|L_jR_j\|_F=b_j\|L_{j-1}R_{j-1}\|_F$.
   Thus the normalized product of the two factors already solves the
   intertwining relation at convergence. Seed the mixed transfer with
   $C_0\propto L_0\Delta_Q(R_p)$. Often a single pass suffices. If needed,
   replace $C_0$ by the normalized sum of $C_0$ and $\Delta_Q(C_p)$
   and repeat. Check both the local differences and the shifted closure.

4. Factor $C_j=U_j\Lambda_j V_j^\dagger$ on every distinct cut. Reuse
   the shifted boundary decomposition at cut zero, including in a
   degenerate subspace. Rotate the two tensors into common Schmidt bases,

   $$
   A_{L,j}^s = U_{j-1}^\dagger A_j^s U_j,\qquad
   A_{R,j}^s = V_{j-1}^\dagger B_j^s V_j .
   $$

   The result satisfies $A_{L,j}^s\Lambda_j=\Lambda_{j-1}A_{R,j}^s$.
   This uses only changes of basis on the retained support. Even a
   pseudoinverse of $\Lambda$ is unnecessary.

## Numerical support and diagnostics

| Option | Default | Meaning |
| --- | --- | --- |
| `Tolerance` | $10^{-13}$ | Absolute residual budget for normalized tensors and discarded norm |
| `RankTolerance` | $8\epsilon_{\rm double}$ | Retain normalized singular values strictly above this amplitude |
| `MaxSweeps` | 512 | Limit per gauge direction and separately for the mixed iteration |
| `History` | 5 | Extrapolation history length. Zero disables extrapolation |

A $10^{-14}$ amplitude can survive a $10^{-13}$ convergence tolerance.
Setting `RankTolerance` to zero retains every positive computed singular
value. An exact zero is always removed. The discarded norm on each cut is

$$
\left(\sum_{q,k\ {\rm discarded}} \deg(q)\,\lambda_{qk}^2\right)^{1/2}.
$$

If the support changes, renormalize the retained spectrum. Restore each
isometry using the polar factor of the corresponding **weighted** tensor
$A_L\Lambda$ or $\Lambda A_R$. Map the new centre tensor back into the
original bases and check its change. This guards against a numerically
small projection that leads to a large change of state.

`GaugeResidual` is the larger boundary factor mismatch and `MixedResidual`
combines all local defects and the shifted closure in quadrature.
`MaxDiscardedNorm` and `MaxSupportError` track support reduction.
`MaxIsometryError` and `MaxCentreError` check both Gram identities and
the local intertwining relation on the returned tensors. A failed check
or an exhausted iteration budget raises an exception.

## Limits

* The factor sweeps retain the convergence dependence on the transfer gap.
  A small residual alone does not bound the error in a Schmidt value or
  guarantee relative accuracy in a very weak direction.
* Dense gauge rotations and roundoff can turn a mathematical zero into a
  small positive singular value. The support threshold is a numerical
  choice. Test sensitivity to it when the rank itself matters.
* A degenerate dominant eigenspace needs a prescription for its boundary
  state. This routine neither determines that prescription nor certifies
  dominance. Sectors with smaller growth rates can disappear in the
  thermodynamic limit, changing finite-ring amplitudes for such inputs.

The [C++ regressions](../tests/helpers/test-mixed-canonical.cpp) cover
known spectra, nonunitary gauges, finite-ring amplitudes and rejection
paths. The [symmetry tests](../tests/helpers/mixed-canonical-symmetry.cpp)
cover a shifted U(1) cell and SU(2) multiplets. The
[CLI regression](../tests/suites/spinchain-mixed-canonical.yaml) checks
the boundary coherence and the stored amplitude.
