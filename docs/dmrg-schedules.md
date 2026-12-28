# DMRG sweep schedules

Use `-m` (or `--states`) to set the maximum number of states to keep at each
step of a DMRG run. In finite DMRG each entry covers one half-sweep, from
one end of the chain to the other. The actual number kept can be smaller.

To increase the number of states by 50% per step up to 50, then do two
more sweeps at 50, use `-m '10,10*1.5..50x2'`. Quote the schedule so the
shell leaves the `*` alone. The program prints the expanded list at startup.

```text
Number of states at each sweep: 10 15 23 34 50 50 50
```

The first `10` requests a sweep at 10 states. The range `10*1.5..50` starts
with the **first multiplication** and stops at 50. Each step uses the
original starting value and rounds up independently. For example, the
third product is `10 × 1.5³ = 33.75`, so the next count after 23 is 34.

In `mp-dmrg` and `mp-dmrg-3s`, `-s` repeats a schedule that expands to a
single entry. For example, `-m 100 -s 6` and `-m 100x6` both give six
half-sweeps. If the list already has several entries, its length determines
the number of half-sweeps.

## Choosing a schedule

Use `N*F..M` when you know the factor `F` and the target `M`. Use `N..M^S`
when you know the target and the number of steps `S`. In both forms `N`
is the starting value. Write it separately to include a step at the start.
Separate schedules with commas or spaces.

| Form | Meaning | Example | State counts |
| --- | --- | --- | --- |
| `N*F..M` | Multiply until reaching the target | `10*1.5..30` | 15, 23, 30 |
| `N*F..M` | Decrease using a factor below one | `40*0.5..10` | 20, 10 |
| `N*F^S` | Multiply for a fixed number of steps | `10*1.5^4` | 15, 23, 34, 51 |
| `N..M^S` | Space steps geometrically | `10..40^2` | 20, 40 |
| `N..MxS` | Space steps linearly | `10..40x2` | 25, 40 |
| `N+I..M` | Add an increment until reaching the target | `10+6..25` | 16, 22, 25 |
| `N+IxS` | Add an increment for a fixed number of steps | `10+6x3` | 16, 22, 28 |
| `NxS` or `N^S` | Repeat a count | `10x3` | 10, 10, 10 |
| `N` | Use one count | `10` | 10 |

For `N..M^S`, step `i` has `N × (M/N)^(i/S)` states rounded up, with
`i` running from 1 through `S`. The last step is exactly `M`. For example,
`10..30^2` gives 18 and 30. Rounding can give adjacent steps the same
count. Use positive counts and a positive, finite factor. When specifying
a target, choose a factor that moves towards it.

## Finishing at a fixed number of states

Appending `xS` to `N*F..M` or `N+I..M` adds **S extra steps** at `M`.
For example, `10*2..40x2` is equivalent to `10*2..40,40x2`.

Use a trailing `z` to finish without expansion in `mp-dmrg` or without
mixing in `mp-dmrg-3s`. It marks the whole directive unless `xS` follows
a target, in which case it marks only the extra steps. For example,
`10*2..40x2z` expands to `20 40 40z 40z`.

Each consecutive run of marked half-sweeps tapers independently. The
factor is the number of marked steps **remaining after this one** divided
by the length of the run. An unmarked step always has factor 1.

| Schedule | Factors in sweep order |
| --- | --- |
| `100x2,100z` | 1, 1, 0 |
| `100x3z` | 2/3, 1/3, 0 |
| `100z,100z,200,200x2z` | 1/2, 0, 1, 1/2, 0 |

The taper leaves the SVD limit unchanged. Both steps in `100x2z` may
keep 100 states. The expansion target falls to 50 and then to zero.

## How many states does `mp-dmrg` use?

The schedule sets the maximum **retained** count `m` for the current
half-sweep. A site update has three stages. The log reports a different
count for each one.

| Log field | Stage | What it counts |
| --- | --- | --- |
| `Env` | Before the local solve | States in the environment after optional pre-expansion |
| `States` | After the solve | States retained by the SVD of the optimized tensor |
| `Extra` | After truncation | Additional directions supplied by post-expansion |

The expanded basis can be larger than `m`. To finish at the retained
dimension, end the schedule with a `z` sweep.

### What stops truncation?

Order the states by decreasing weight and normalize the weights to sum
to one. With non-Abelian symmetries a state is a multiplet and its weight
includes its degeneracy. Keep at least one state, then stop as soon as
any of the following holds.

| Condition | Meaning |
| --- | --- |
| `-m` | The retained count has reached `m`. |
| `-r` or `--trunc` | The remaining total weight is at most `r`. The default `-1` disables this test. |
| `-d` or `--eigen-cutoff` | The next individual weight is at most `d`. The default is `1e-30`. |
| End of spectrum | There are no more states to retain. |

Choose `-r` to control the **sum** of discarded weights at each bond.
Use `-d` to filter **individual** weights that you regard as numerical
zeros. Many small weights can add up to more than `r`. Either `-m` or
`-d` can therefore stop truncation before the accuracy goal is met.

The toolkit sums discarded weights from the small end of the spectrum.
For a direct SVD, a singular value of `1e-9` has weight `1e-18` in an
Abelian sector. It survives `-r 0 -d 1e-24` if there is room under the cap,
even when adding its weight to the leading weight rounds back to one.
If the cap forces it out, it still contributes to the reported loss.

With `-r 0 -d 0` even positive roundoff weights can fill the bond.
`mp-dmrg-3s` defaults to `-r 0 -d 1e-30` to filter these weights
after the direct SVD. The IBC wavepacket tools diagonalize a density
matrix, where small eigenvalues can lose precision before selection.
Both `mp-ibc-wavepacket` and `mp-ibc-wavepacket-2d` therefore default
to `-r 0 -d 1e-16`. Pass `-d 0` to keep all positive weights that
the decomposition resolves, subject to the other limits.

### When should a small bond grow?

Post-expansion serves two purposes. The proportional allowance gives the
next solve new directions to explore. Scheduled growth lets a small basis
catch up with the requested count and prepare for a larger next sweep.

**Skip scheduled growth when a positive `-r` goal is met and the SVD
discards at least one positive weight.** This rule also applies if `-m`
or `-d` is reached at the same time. A basis with no weight left to
discard can still grow, as often happens on the first sweep from a
product state. Raising `-d` alone can reduce `States` while leaving
`Env` and the saved bond dimension large.

For example, take `-m 300,400 --post-factor 0.1 --post-sector 0` with
the default RSVD method. If the first sweep retains 20 states, the full
request is 30 proportional states, 280 to reach 300 and 100 for the next
sweep. The available space may supply fewer directions.

| Why the SVD stopped | Extra states requested |
| --- | ---: |
| Spectrum exhausted or only exact zeros discarded | 410 |
| `-r 1e-6` with total discarded weight `8e-7` | 30 |
| `-d 1e-10` with next weight `6e-11`, no `-r` | 410 |
| Same `-d`, total discarded weight `6e-11`, `-r 1e-12` | 410 |
| Same `-d`, total discarded weight `6e-11`, `-r 1e-6` | 30 |

### Trying a truncation tolerance

Start with pre-expansion off so that you can see how `-r` affects each
bond. This example runs a 60-site Heisenberg chain from a Néel state.
Run it in an empty directory.

```bash
spinchain-u1 -o lat
pair=0.5:-0.5
ten=$pair:$pair:$pair:$pair:$pair
mp-construct -l lat -o psi --finite "$ten:$ten:$ten:$ten:$ten:$ten"
mp-dmrg -w psi -H lat:H_J1 -m '100x6,100x2z' -r 1e-6 \
  --pre none --post rsvd --post-factor 0.1 --post-sector 0
mp-info -s psi
```

The first six half-sweeps request ten extra directions at bonds where
the tolerance stops truncation. The two marked sweeps reduce that to
five and zero. Setting `--post-sector 0` makes these numbers easy to
see. With the default sector minimum, `Extra` can be larger.

Here is one run at site 30. The exact counts can vary.

| Half-sweep | `Env` | `States` | `Extra` | Discarded fraction (`Truncrror`) |
| ---: | ---: | ---: | ---: | ---: |
| 6 | 29 | 22 | 10 | 8.35e-7 |
| 7 | 32 | 22 | 5 | 8.15e-7 |
| 8 | 27 | 21 | 0 | 7.97e-7 |

If the discarded fraction exceeds `r`, check whether `States` reached
`m` or `-d` filtered the remaining states. If the solve is expensive
despite a small `States` count, inspect `Env`. Pre-expansion happens
before the SVD. With `--pre rsvd`, try `--pre-increment 0` to avoid
filling the shortfall to `m` before each solve.

The tolerance applies to one truncation. Check convergence of the energy
or observable of interest by repeating the calculation with a smaller
`-r` and enough states and sweeps.

### Calculating an expansion request

Let `t` be the taper factor, `k` the retained count, and `n` the next
scheduled count. On the last sweep or with `--nogreedy`, use `n = m`.

| Contribution | Requested states before rounding |
| --- | --- |
| Proportional allowance | `t × --post-factor × m` |
| Advance increase | `t × --post-increment × max(n − m, 0)` |
| Shortfall | `max(round(t × m) − k, 0)` |

If scheduled growth is suppressed, omit both the advance increase and the
shortfall. Otherwise add the advance increase to the proportional allowance
and round their sum up once. A zero request disables post-expansion.
For a positive request, `rsvd`, `range` and `mixing` also add the shortfall.
`fullsvd` and `random` use the explicit request without a shortfall.
`--post none` always disables post-expansion.

Pre-expansion occurs before the current spectrum is known. If enabled,
with `e` states in the incoming environment it requests
`t × (--pre-factor × m + --pre-increment × max(m − e, 0))` additional
directions, rounded up. The cutoff decision applies only to post-expansion.

By default `--pre` is `none` and `--post` is `rsvd`. Both factors default
to 0.1 and both increments to 1. The per-sector minima `--pre-sector`
and `--post-sector` default to one for `fullsvd` and `rsvd`, zero otherwise.
Multiply each minimum by `t` and round to the nearest integer, with halves
rounded up. Sector minima can increase the count. The available space and
the symmetry sectors can limit it.
