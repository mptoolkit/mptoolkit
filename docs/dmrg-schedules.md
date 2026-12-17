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

In `mp-dmrg` and `mp-dmrg-3s`, a trailing `z` tapers basis expansion or
mixing to zero. It applies to the whole directive unless `xS` follows a
target, in which case it applies only to the extra steps. For example,
`10*2..40x2z` expands to `20 40 40z 40z`. Support for flags varies by
program.

## Truncation and expansion in `mp-dmrg`

The current sweep's `-m` value limits how many states the SVD retains.
Post-expansion adds directions for the next solve, so the environment can
be larger than the retained basis. With RSVD, range finding or mixing, a
bond that runs out of states can use the shortfall to grow toward the
sweep target. A `z` taper reduces this growth target while leaving the SVD
limit unchanged.

When a positive `-r` cutoff discards weight, post-expansion skips both the
shortfall and the advance increase for the next sweep. For example, with
`-m 300x6 -r 1e-6 --post-factor 0.1`, a step that reaches the cutoff
requests 30 extra states. The `--post-sector` minimum can add more, and
the available space can limit how many are added. The log reports the
retained and additional counts as `States` and `Extra`.
