# Comparing states with mp-trace-distance

`mp-trace-distance` prints one real number between zero and one. Overall
phases and nonzero normalizations cancel. Both inputs must use the same
symmetries and physical bases, with corresponding sites in the same order.

```sh
mp-trace-distance psi1 psi2
mp-trace-distance --per-site psi1 psi2
```

## Finite pure states

For equal-length finite MPS the result is the trace distance between
the normalized pure states,

$$
D = \tfrac12\|\rho_1-\rho_2\|_1 =
\sqrt{1-\frac{|\langle\psi_1|\psi_2\rangle|^2}
{\|\psi_1\|^2\|\psi_2\|^2}}.
$$

Different total charges give $D=1$. For matching charges the tool
factors the two columns $[\psi_1,\psi_2]=QR$ by a sequence of local
QR factorizations. The component of the second state orthogonal to the
first has magnitude $|R_{22}|$. Dividing by the norm of the second
column of $R$ gives $D$ without subtracting two nearly equal numbers.

## Infinite MPS

Distinct bulk states typically have global trace distance one. For
canonical iMPS the tool reports a **modified trace distance per common
unit cell**. Let $p$ be the least common multiple of the two cell lengths
and $F$ the spectral radius of the mixed transfer matrix over $p$ sites.
The two output conventions are

$$
D_{\rm cell}=\sqrt{1-F^2},\qquad
D_{\rm site}=\sqrt{1-F^{2/p}}.
$$

Use `--per-site` to compare runs with different cell sizes. For example,
the following two states have a common cell of six sites. The overlap
factor is $3/5$ for each group of three sites, so $F=9/25$.

```sh
spinchain-u1 -o lat
mp-construct -l lat -o uud 0.5:0.5:-0.5
mp-construct -l lat -o doubled -r 2 0.5:0.5:-0.5
mp-iapply 'lat:prod_unit(cells=3,(3*I(2)+4i*Sp(2)*Sm(3))/5)' doubled rotated
mp-trace-distance uud rotated             # 0.9329523031752481
mp-trace-distance --per-site uud rotated  # 0.5372349012322146
```

The calculation accepts either canonical orientation. It converts
right-canonical inputs to left-canonical form in memory, checks the
isometries and stored Schmidt densities, and accumulates the quantum
number shifts over the common cell. Unequal U(1) charge densities give
$F=0$. A cyclic shift difference may close after $k$ cells. In that case
the tool takes the $k$th root of the spectral radius on the longer cell.
It searches all allowed mixed sectors, since a constant offset of the
virtual charges can move the leading eigenvector out of the scalar sector.

### Resolving small distances

For left-canonical tensors $A,B$, start with a dominant mixed eigenmatrix
$X_0$ and propagate it through the cell. The final matrix returns to
$\lambda X_0$ after the common quantum number shift. At each site form

$$
X_j=\sum_s A_j^{s\dagger}X_{j-1}B_j^s,\qquad
R_j^s=X_{j-1}B_j^s-A_j^sX_j.
$$

With $C_j$ the Schmidt matrix of $B$ on the outgoing bond, orthogonality
of the residual gives a telescoping sum,

$$
1-|\lambda|^2 =
\frac{\sum_{j,s}\|R_j^s C_j\|_F^2}{\|X_0 C_0\|_F^2}.
$$

Near unit fidelity the tool evaluates this sum directly. For a small
overlap it uses the eigenvalue magnitude so the per-site result retains
precision even when the cell distance rounds to one. If the transfer
eigenvalue itself underflows to zero, both outputs are one.

The interpretation assumes injective iMPS. For a non-injective state
the largest eigenvalue can describe just one shared block. The
`--tol` option sets the mixed eigensolver tolerance (default `1e-14`).
The accuracy of small distances also depends on canonical form and
conditioning of the dominant eigenspace. Use `mp-check-ortho` to inspect
a left-canonical file. The built-in consistency checks reject canonical
residuals above `1e-10` and do not certify accuracy to that many digits.
