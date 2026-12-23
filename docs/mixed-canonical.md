# Mixed canonicalization of an infinite MPS

`mixed_canonicalize` takes a nonzero, possibly ungauged unit cell and returns
both canonical forms with the same Schmidt bases. It is intended for states
with a simple dominant transfer fixed point. In this implementation
`mp-iapply` uses it by default. The general iMPS constructors and iDMRG
still use the density-matrix algorithm.

## Try it

Run this in a scratch directory with the tools and models on the search path.

```sh
spinchain-u1 -o lat
mp-construct -l lat -o uud -r 2 0.5:0.5:-0.5
mp-iapply -v \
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
per extended cell. The C++ interface returns both forms and measures the
log amplitude of the supplied tensors.

```cpp
#include "wavefunction/mixed_canonical.h"

// psi is a LinearWavefunction and shift is the unit-cell QuantumNumber.
MixedCanonicalOptions options;
auto pair = mixed_canonicalize(psi, shift, options);
auto const& left = pair.Left;
auto const& right = pair.Right;
```

## Choosing an algorithm in mp-iapply

* The default, also selected by `--mixed-canonical`, starts with inverse-free
  gauge sweeps. Each direction can switch to frozen mixed-transfer solves
  if progress stays slow. Use `--max-sweeps N` to set the trial budget per
  direction and for the final centre iteration. The default is 512.
* Use `--max-gauge-updates 0` to stay with ordinary sweeps. An explicit
  positive value, e.g. `--max-gauge-updates 24`, requests early eigensolves
  where eligible and sets their limit per direction. Use `-v` to compare
  sweep counts, eigensolves and transfer applications.
* `--legacy-canonical` uses the density-matrix algorithm explicitly.
  It can be faster. Computing $\lambda$ from a density eigenvalue
  $\lambda^2$ limits the accuracy of small amplitudes.
* `--assume-orthogonal` skips the solve. Use it only when the applied
  operator preserves the isometries and boundary Schmidt values.

When the operator has a single scalar right boundary and the virtual basis
is unchanged, the mixed routine starts the right sweep with the stored
Schmidt matrix. For a left-canonical input, the left factor is proportional
to the identity and the right factor is $\Lambda$. After a local change the
old $\Lambda$ can still give a useful first iterate. Even a nearly closed
factor is refined, since a small residual can hide a poorly resolved weak
direction. Even if the sweep preserves the relative weights of two
orthogonal product branches, a second scalar fixed point on the final
support prevents the single-state interface from returning that mixture.

An all-zero seed contributes no information, so the solver restarts
with a normalized identity. If the supplied factor has full support, it can continue from
its first image. The independently computed left growth rate checks that the
two iterations agree. If the seed is annihilated, fails to close with
deficient support or converges to a different growth rate, the solver
retries with a normalized identity within the same sweep budget.

### Closing the cell in the density-matrix algorithm

The left sweep in `InfiniteWavefunctionLeft::Construct` and
`ConstructPreserveAmplitude` can discard columns in the final SVD.
Write the retained part of the reshaped tensor as $U D V^\dagger$.
When $V^\dagger$ has fewer rows than columns, using $U V^\dagger$
as the final isometry gives a Gram matrix $V V^\dagger$, a projector
on the old bond. Discarding $k$ ordinary dimensions gives a Frobenius
error $\sqrt{k}$ even if the density has zero weight there.

The constructors now keep $U$ at the last site, carry
$\Delta_Q(V^\dagger)$ around to the first site, and transform a compatible
right density guess to $V^\dagger\rho V$. This places the same contraction
on the reduced boundary. If the first site loses isometry, the sweep runs
again on the smaller cell. The standalone `left_orthogonalize` function
continues to preserve the original boundary bases.

This correction avoids adding zero columns back. It cannot recover a
small amplitude already discarded during the sweep. For an older file, use
an identity application as above and write the result to a new file.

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

## Accelerating the gauge sweeps

The transfer equation for the centre assumes that both sets of isometries
are known. To obtain them, we can also solve a mixed transfer problem
**during** the gauge iteration. This time only one leg is isometric.

For example, hold the trial row isometries $B$ fixed and keep the original
tensors $M$ on the other leg. For a cell with zero shift the right gauge
equation is

$$
\sum_s M^s Y B^{s\dagger} = \lambda Y.
$$

Here $s$ labels the physical indices of the whole cell. At closure,
$M^s Y = \lambda Y B^s$, so the row isometry gives the equation above.
The opposite direction uses $\sum_s A^{s\dagger} X M^s$ with trial column
isometries $A$. In practice the solver contracts one site at a time,
rescales at each site, and shifts the result back to the starting cut.

Take the positive factor of the eigenmatrix by SVD and sweep the original
tensors again. This refreshes the isometries and measures the actual
closure error. A small residual for the frozen problem alone is insufficient.
The closure error can increase temporarily, so the routine keeps the best
checked factor while allowing further updates. If the eigensolver fails
or uses its budget, ordinary gauge refinement continues.

* A cold start uses up to four preliminary QR/LQ sweeps. The eigensolver
  is skipped when the factor already closes, the packed scalar sector has
  fewer than 32 entries or fewer than 16 trial sweeps remain.
* A caller with a boundary split $Z=U\Sigma V^\dagger$ can supply one
  of `RightSplit` for $A_p Z$ or `LeftSplit` for $Z B_1$. The respective
  guesses are $U\Sigma U^\dagger$ on the right cut and
  $V\Sigma V^\dagger$ on the left. Supply a scalar split in the native
  basis of the cut. Leave `RightBoundary` unset when supplying a split.
* In the C++ interface, `MaxGaugeUpdates` defaults to 24 frozen solves per
  direction. Set it to zero for ordinary factor sweeps. `History=0` disables
  both the eigensolves and the sweep extrapolation.

### When is it cheaper to keep sweeping?

A sweep updates the gauge and implicitly changes the isometries. A frozen
solve uses the same isometries for many transfer applications. It can
resolve a slow direction quickly, but the new gauge can also change those
isometries enough to require another solve. For example, on one two-site
SU(2) Heisenberg MPO application a limit of two solves per direction
reduced the maximum sweep count from 161 to 107. The four solves took
164 transfer applications and the growth check took another 50. The call
was slower overall. On some critical Ising cells the sweeps alone would
exhaust the default budget before closing the gauge.

The CLI enables `AdaptiveGaugeUpdates` unless a fixed limit is supplied.
For each direction, record the best normalized gauge residual $e_k$ at
intervals of at least 16 trial sweeps. For two successive measurements
$e_j,e_k$ with $j<k$, estimate the logarithmic decrease per sweep

$$
r = \frac{\log e_j-\log e_k}{k-j}.
$$

With tolerance $\tau$, count the interval as slow if $e_k>\tau$ and
$r\min(256, N_{\rm remaining}) < \log(e_k/(0.1\tau))$. This estimates
whether continued geometric decay would reach the refinement target.
Two consecutive slow intervals trigger a switch from the best factor,
provided at least 16 sweeps remain. Changing the seam basis restarts the
measurement. At most one switch occurs per gauge attempt. The initial
sweeps, updates and refinement share the sweep budget.

The window and forecast length are cost heuristics. They have no role
in accepting a solution. The closure and growth tests below still apply.
Explicit boundary splits and retries after a growth mismatch use their
own starting procedures.

### Checking growth before discarding support

Both frozen solves can close on the same weaker invariant block. Then
the growth rates agree and the returned tensors can be perfectly
orthogonal even though an entire physical component is missing.

One full-rank closed gauge suffices in exact arithmetic. For example,
if $T(X^\dagger X)=a^2 X^\dagger X$ for the original norm transfer
$T$, pair this with a positive leading eigenmatrix $P$ of $T^\dagger$.
Then $(a^2-\rho(T))\operatorname{tr}(P X^\dagger X)=0$. Full rank
makes this trace strictly positive.

After a frozen solve or a supplied split, inspect the normalized singular
values from the two seam SVDs. If both minima are at most the square root
of the tolerance, or closure, growth or common support checks fail, start
a separate norm-transfer solve from the identity on the original bond.
Scale each tensor before contracting either leg and include the cell shift.
Check that the Ritz value is positive and real to numerical precision and
recompute its residual on the full scaled transfer. Only the estimated
log growth is used to select gauges. This numerical check cannot certify
dominance for every ill-conditioned transfer.

Keep compatible gauges. Retry from the identity with up to 16 then 64
preliminary sweeps before freezing, then try ordinary sweeps alone.
Retries share the original per-direction budgets. An inconclusive check
or failed recovery returns the input with a warning.

## Obtaining both isometries from the input

1. Sweep from the left and from the right. Start with a normalized identity
   when no estimate is available. Factor the reshaped site tensors as

   $$
   L_{j-1} M_j^s = a_j A_j^s L_j,\qquad
   M_j^s R_j = b_j R_{j-1} B_j^s .
   $$

   On an interior cut of a trial sweep, use thin QR going forward and
   LQ going backward. Pass only the triangular factor, leaving $Q$
   unconstructed. If $X=Q R$ then $X^\dagger X=R^\dagger R$, so the
   next site sees the same incoming metric as with an SVD. The reverse
   identity is $X X^\dagger=L L^\dagger$ for $X=LQ$. Neither Gram matrix
   is formed. The positive scalars $a_j,b_j$ normalize the factors in the
   Frobenius norm with the symmetry degrees included.

2. At the last cut of each trial sweep, a one-sided SVD gives the positive
   factors $V D V^\dagger$ going forward and $U D U^\dagger$ going backward.
   Transport them by $\Delta_Q$ and $\Delta_{Q^\dagger}$,
   then repeat until the factors close in the input bases. Check that
   $\sum_j\log a_j$ and $\sum_j\log b_j$ agree. Their mean gives the
   log amplitude per cell.

   These are iterations on **factors**. In exact arithmetic their Gram
   matrices would follow normalized transfer power iterations. The code
   never forms these density matrices. It uses short Anderson extrapolation
   with a fallback to a plain sweep. Redirect large backward extrapolations
   along the ordinary sweep direction to reduce the risk of selecting a
   subdominant block. When two growth rates nearly coincide, consecutive
   changes in the factor can agree to roundoff. If the displacement itself
   remains measurable, try a bounded step in its direction and keep it only
   if the residual improves. In a slow iteration after the basis change,
   cap the amplification of very small residuals to avoid magnifying
   roundoff without limit. Near convergence, try a scalar extrapolation along
   the last change to reduce the residual further. For a poorly
   conditioned boundary factor $X=U d U^\dagger$, rotate both ends of the
   cell by the same unitary with the appropriate charge shift. In the new
   basis the initial estimate is $U^\dagger X U=d$. Take $d$ directly
   from the decomposition to avoid cancellation. It approximates a gauge
   factor. Its entries are Schmidt values only in a compatible canonical
   gauge. If progress stalls away from closure, restart once from the
   identity so slow directions can become visible again.

   The final refinement runs once in the chosen basis. If the boundary
   needs a rotation, this saves refining the preliminary estimate twice.
   Finally, repeat a single sweep in each direction with full thin SVDs.
   For $U D V^\dagger$, pass $D V^\dagger$ forward and $U D$ backward,
   keeping weak rows or columns scaled separately. Retain $U$ or
   $V^\dagger$ as the interior isometry and $U V^\dagger$ at the boundary.
   Check closure again with the reconstructed tensors.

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
| `MaxSweeps` | 512 | Trial sweep budget per direction, also used separately for the mixed iteration. Final reconstruction is separate |
| `History` | 5 | Extrapolation history length. Zero disables extrapolation |
| `MaxGaugeUpdates` | 24 | Maximum frozen solves per direction. Zero disables them |
| `AdaptiveGaugeUpdates` | false | Defer solves until progress stays slow. Enabled by default in the CLI |
| `RightBoundary` | unset | Initial right Schmidt matrix in the input basis |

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

On large bonds the Frobenius norm of accumulated roundoff can exceed the
isometry tolerance. For a left Gram defect $E=I-A^\dagger A$ above tolerance
but below $\sqrt{\epsilon_{\rm double}}$, try one polar iteration
$A\gets A+AE/2$. The right update uses $E=I-BB^\dagger$ and
$B\gets B+EB/2$. Accept a correction only when its Schmidt-weighted norm
is within tolerance. Recompute the Gram and centre residuals on the final
tensors.

`GaugeSolves` and `GaugeMatvecs` count the frozen solves and their cell
transfer applications across both directions. `GrowthMatvecs` counts
the separate norm-transfer applications, including the residual check.
`MixedIterations` counts only the subsequent centre iteration.
`GaugeResidual` is the larger boundary factor mismatch and `MixedResidual`
combines all local defects and the shifted closure in quadrature.
`MaxDiscardedNorm` and `MaxSupportError` track support reduction.
`MaxIsometryError` and `MaxCentreError` check both Gram identities and
the local intertwining relation on the returned tensors.

## Checking the scalar fixed point

After support reduction and isometry repair, `mixed_canonicalize` checks
the full retained left-canonical cell. Callers with an existing
`InfiniteWavefunctionLeft` can use `check_scalar_fixed_point(psi)` directly.
`mp-iapply` also checks the result of `--legacy-canonical` and
`--assume-orthogonal` before saving.

For left isometries $A_j$, propagate $X_j=\sum_s A_j^{s\dagger} X_{j-1} A_j^s$
and close the cell with $T(X_0)=\Delta_Q(X_N)$. The scalar operator space
contains the known fixed point $I$. With $P$ the orthogonal projection off
$I$, the restriction of $PTP$ to its complement retains all the other
eigenvalues of $T$. This follows by writing the transfer in block triangular
form with $I$ first. The test gives each retained direction a chance to
contribute even when its Schmidt weight is tiny.

The search targets the largest real part of $PTP+2P$. The shift keeps
the discarded direction below the spectrum on the complement. A scalar
$-1$, a resolved gap below $+1$, and a $+1$ confined to another symmetry
sector are all allowed. A candidate second $+1$ must satisfy the original
fixed-point equation and the local relations $X_{j-1}A_j^s=A_j^s X_j$.
The latter can resolve a small coupling even when its square is below
the precision of the eigenvalue. A complex phase can tie $+1$ in real
part. On retry, inspect up to four eigenvalues with the largest real
parts and validate the candidate nearest $+1$ in the complex plane. If
the tie extends beyond this group, a missing $+1$ remains possible.
The extra cell applications are separate from the gauge and growth counters.

A confirmed second scalar $+1$ raises `DegenerateScalarFixedPoint`, derived
from `std::runtime_error`. It bypasses the ordinary recovery path. The check
does not choose a branch. If a second start with a larger Krylov space still
leaves the spectrum unresolved, the check warns and allows saving. It also
warns if the identity is too inaccurate a fixed point, as can happen on a
raw cell returned for recovery. The identity defect limits how small a gap
the projected solve can resolve. It never increases the tolerance for
confirming degeneracy. Both the normalized identity and the candidate must
satisfy the original fixed-point equation to roundoff. This warning leaves
`Converged` unchanged.

For in-place updates and forced replacements of an existing destination,
`mp-iapply` uses a temporary heap during the calculation. A rejected state
leaves existing files unchanged. Replacement begins only after the checks pass.
This does not protect against an I/O error during the final export.

## Recovering an unconverged state

If a finite result misses the tolerance, the solver warns on standard error
and returns `Converged == false`. The command writes the wavefunction and records
the warning in its history and the `Canonicalization` attribute shown by
`mp-info`. Its heading identifies a file saved for recovery. Detailed reports
such as `mp-info --entropy` also print the warning on standard error.
A successful exit means the file was written. Check the reported
residuals before relying on its canonical form.

* If the gauges close but the mixed or final residuals are too large, the
  output contains the approximate canonical tensors.
* If the gauges fail to close, the growth check fails, or the
  support projection would change the state beyond tolerance, closing
  the cell could change its physical amplitudes. In this case
  `StoredInput == true`. Both orientations contain the original tensors
  supplied to the solver, with normalized identity matrices as provisional
  bond weights. For `mp-iapply` these tensors already include the operator.
  Reorthogonalize before measuring observables or truncating.

For example, apply the identity to the saved cell with a larger sweep budget
and check the resulting file.

```sh
mp-iapply --max-sweeps 1024 'lat:prod_unit(I(0))' saved recovered
mp-check-ortho recovered
```

An excessive rank cutoff also preserves the applied cell, even if it
would discard every Schmidt value. Retry with a lower `RankTolerance`.
Invalid input, a zero wavefunction and nonfinite results still raise exceptions.

## Limits

* The factor sweeps retain the convergence dependence on the transfer gap.
  A small residual alone does not bound the error in a Schmidt value or
  guarantee relative accuracy in a very weak direction.
* Dense gauge rotations and roundoff can turn a mathematical zero into a
  small positive singular value. The support threshold is a numerical
  choice. Test sensitivity to it when the rank itself matters.
* The stored iMPS keeps its overall scale in `LogAmplitude`. An arbitrary
  raw cell can still have a huge entry on one site that a later site
  annihilates. The intermediate norm transfer can overflow before reaching
  that site, even when the whole cell has unit amplitude. An inconclusive
  growth check warns and preserves the input. In this case try ordinary
  sweeps with `--max-gauge-updates 0`.
* The scalar check probes the retained support. It cannot recover a block
  already discarded during canonicalization or certify dominance on the
  original cell. Sectors with smaller growth rates can disappear in the
  thermodynamic limit, changing finite-ring amplitudes for such inputs.

The [C++ regressions](../tests/helpers/test-mixed-canonical.cpp) cover
known spectra, stale boundaries, nonunitary gauges, extreme scales,
finite-ring amplitudes and rejection paths. The
[symmetry tests](../tests/helpers/mixed-canonical-symmetry.cpp) cover
a shifted U(1) cell, SU(2) multiplets and the trial factorizations
on irregular bases. The
[CLI regression](../tests/suites/spinchain-mixed-canonical.yaml) checks
the boundary coherence and the stored amplitude.
