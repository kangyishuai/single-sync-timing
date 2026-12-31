# Rigorous interval verifier: proof notes

## Reduction used by `verify.cpp`

Let `M_t` be the number of globally unseen items after `t` complete
unsynchronised rounds, and `s=n-t`.  The immediate-sync cost is

`F_t(m) = m * (1 - (b-t)/m)^K` for `m>0`, with `F_t(0)=0`, and in
particular `F_b(m)=m`.

Given `M_t=m`, the model itself specifies the within-round law: after `j`
new items have been hit, the next person hits another new item with
probability `(m-j)/s`.  Writing `m'=m-j`, one person therefore acts on
functions by the nonnegative bidiagonal operator

`(B_s f)(m) = (m/s) f(m-1) + ((s-m)/s) f(m)`,   `0 <= m <= s`.

Thus one complete round of `K` people is exactly `B_s^K`; no information
from future rounds (or even within-round stopping) is used by the observer.
For reachable states `lo_t = n-Kt <= M_t <= n-t = hi_t`:

* `P_0(n)=1`, `P_{t+1}` is the adjoint update `(B_s^K)^T P_t`;
* `fixed = min_{0<=t<=b} sum_m P_t(m) F_t(m)`;
* `D_b(m)=F_b(m)`, `D_t(m)=min(F_t(m), (B_s^K D_{t+1})(m))`;
* `dynamic = D_0(n)`, `G = fixed - dynamic`.

Here `fixed` is the paper’s `V_0`, and `dynamic` is its `V_*`.
The functions `D_t` denote backward costs in this note only.

Because `n >= Kb`, `lo_t = n-Kt >= K(b-t) >= b-t`; hence `F_t` is only
evaluated at `m >= r=b-t`, including the endpoint `m=r=0` at `t=b`.

## Interval arithmetic and error proof

Scale `Q = 12,000,000,000,000`.  Each interval `[l/Q,u/Q]` is stored as two
unsigned integers `(l,u)`, `0<=l<=u`.  All operations are monotone on
nonnegative numbers and are rounded outward:

* addition: exact integer addition;
* multiply by integer `c`, divide by `s`: `(floor(l*c/s), ceil(u*c/s))`;
* product of two intervals: `(floor(l1*l2/Q), ceil(u1*u2/Q))`;
* `F_t`: base `(m-r)/m` is rounded outward, then binary exponentiation uses
  outward products; multiplying by integer `m` is exact;
* `min` of two intervals uses `(min(Fl,Cl), min(Fu,Cu))`;
* final `G` uses `(fixedLo-dynHi, fixedHi-dynLo)`, with the lower endpoint
  clamped to 0 because `G >= 0` (every deterministic fixed stopping time is
  available to the optimal stopping rule).

By induction on every operation, the stored lower endpoint is `<=` the true
scaled value and the upper endpoint is `>=` it.  No floating point is used
and no probability mass is truncated: every reachable `m` and all `K`
one-person steps are retained.

The decision uses the actual endpoints for each triple. No uniform bound
on interval width is needed. The second program checks every case sent to
the direct recursion, including the small range. For the exceptional triple
it checks inclusion of the exact rational answer. For each other triple the
upper endpoint must be strictly below the separator, tested by squaring
integers. The two programs must also give overlapping intervals.

## Boundary cases

* `t=0` and `t=b` are both included in `fixed`; they have equal exact
  expectation `n(1-b/n)^K`, but are computed through separate paths.
* `m=0`: `compute_F(0,r,K)=0`; `t=b,r=0,m=0` returns the agreed convention
  `F=0`.  Index 0 is included in forward and backward sweeps.
* `r=0` (`t=b`): `F_b(m)=m` is returned exactly as `mQ`.
* `m=r>0`: base is 0 and `F=0`.
* `n=Kb` (so `lo_b=0`) and `b=1,K<=n` were exercised by the exact small
  test, including `(6,3,2)`, `(9,3,3)`, and `(30,10,3)`.

## Integer ranges in this implementation

The wrapper runs `team/verify.py`. The direct input is generated and checked by `team/reconcile.py` and `team/paired.py`. Thus
`3 <= K <= n <= 1200`, `1 <= b <= n/K` and `1 <= s <= n` in all updates.
These bounds refer to the checked inputs, not arbitrary data passed to the
standalone executable. Let `Q = 12,000,000,000,000`.

- Products for the base and the final cost are at most `nQ`. The base is
  in [0,1] even after rounding up. Its powers have the same property since
  the scaled upper endpoint of a product is at most `ceil(Q^2/Q) = Q`.
  A rounded product numerator never exceeds `Q^2 + Q`, within 128 bits.
- A forward transition preserves total mass before rounding. At most
  `n+1` cells are rounded up per person. In scaled integers the total of
  all upper endpoints is at most `A = Q + Kb(n+1) < Q + 1,500,000`.
  The upper boundary cell at m=s has coefficient zero for a stay and
  receives no inflow. Dropping it after the round loses no mass. Each
  forward numerator, including the ceiling adjustment, is at most
  `s(A+1) < 1.5 * 10^16`, within 64 bits.
- A backward weighted average of values in [0,nQ] stays in that interval,
  including a ceiling. Its numerator with the ceiling adjustment is at
  most `s(nQ+1) <= 1200(1200Q+1) < 2^64`. Taking a minimum preserves
  these bounds.
- Each expectation product before division, with the rounding adjustment,
  is at most `A nQ + Q < 2^128`. Summing the rounded terms gives at most
  `n A + n + 1 < 1.5 * 10^16` using the total mass bound. All terms are
  nonnegative. The checked differences and their truncated lower
  endpoints therefore fit in 64 bits. Loop indices fit in signed int.

The extra units in the forward and expectation bounds include all ceiling
operations. A sum of rounded upper probabilities need not equal one.
