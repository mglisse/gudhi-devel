# Archived experiment in proving optimality of Wasserstein matchings

This branch preserves a research prototype for future reference. It starts
at GUDHI `8c89a079c`, before the native Wasserstein solver was introduced.
Keep it separate from the maintained implementation. Its first commit
contains the original experiment. The second adds this guide and the
[mathematical arguments](OPTIMALITY.md).

## What the proof buys

A distance tolerance permits several matchings of slightly different costs.
The experiment asks a stronger question. Given the input doubles, can we
prove that **no feasible matching costs less** than the one we are about
to return? This can matter when a subsequent computation uses the actual
pairs, or when checking a heuristic on a nearly tied example.

Use `Wasserstein_method::optimal` in [C++](include/gudhi/Wasserstein.h)
or `method="optimal"` in [Python](../python/gudhi/_wasserstein.py).
The proof is internal. A successful finite call returns ordinary distance
bounds and, on request, one minimizing matching. There is no separate
proof object. The distance may be irrational and the minimizer may be
nonunique. If the solver cannot establish optimality within its precision
or work limits, it can throw even when the distance is already accurate.

This branch uses the **old Python entry point**. Here the function in
`gudhi.wasserstein` still uses POT. To exercise the proof, run

```python
import gudhi

t = 2.0**-55
x = [[-1., 1.], [0., 2.]]
y = [[t, 1.]]
lo, hi, pairs = gudhi.wasserstein_distance(
    x, y, order=2, internal_p=2, delta=1e-8,
    method="optimal", matching=True, return_bounds=True,
)
assert set(map(tuple, pairs)) == {(0, -1), (1, 0)}
```

Pairing the first row with `y[0]` costs $3+2t+t^2$ in squared units,
including the deletion. Pairing the second costs $3+t^2$. The difference
$2^{-54}$ disappears when the totals are rounded to the nearest double.
A refined search can legitimately return the first plan. The proof must
distinguish them. Changing the sign of `t` reverses the choice. At zero
both choices are optimal.

## Where to look

* [The sparse solver](include/gudhi/Wasserstein/sparse.h) proposes a
  matching and checks a dual bound against all possible pairs. If the
  bounds leave a gap, every edge whose dual slack exceeds the gap can
  be excluded from an optimum.
* [The proof code](include/gudhi/Wasserstein/optimal.h) constructs the
  remaining exchanges, including deletions. A cheaper plan would give a
  negative cycle. The solver either proves that none exists, finds a cycle
  and repairs the matching, or reports an inconclusive comparison.
  Start with `prove_optimal`, `prove_general` and `resolve`. The code uses
  Boost.Multiprecision integers, cancellation of equal or proportional
  radicals, and directed bounds for more general costs.
* [Shared endpoints](include/gudhi/Wasserstein/common.h),
  [integer grids](include/gudhi/Wasserstein/grid.h) and
  [repeated locations](include/gudhi/Wasserstein/repeated.h) have
  specialized checks. Copying `optimal.h` alone misses those paths.
* The [C++ tests](test/wasserstein_unit_test.cpp) include a deliberately
  suboptimal assignment repaired by a negative cycle. The
  [Python tests](../python/test/test_native_wasserstein.py) cover ties,
  perturbations, multiplicities and comparisons with dense assignments.

## Why this stayed separate

The extra machinery is useful as a reference when an application really
requires a minimizing plan. For ordinary distance queries the primal and
dual bounds already control the relative error. In the later barycenter
implementation, refinement and a descent check on the recentered grouping
proved sufficient for the examples we studied. Even optimal pairwise
matchings leave tie choices open and cannot ensure a globally optimal
barycenter.

## Before reviving the code

The [proof notes](OPTIMALITY.md) describe the intended mathematics under
the stated rounding assumptions. This prototype predates the subsequent
floating-point fixes. Reuse the maintained arithmetic and solver checks
if porting the proof. In particular, the old GCC build can accept a
distance interval wider than requested. With `x=[[0., 2.]]`, `y=[]`,
`internal_p=2` and `delta=1.5e-16`, the two adjacent doubles enclosing
$\sqrt{2}$ have a relative gap of about $1.57\times10^{-16}$. The
matching is forced in this example. The defect is in the width check.

The [old arithmetic](include/gudhi/Wasserstein/geometry.h) also relies
on directed `scalbn` for subnormal bounds, which fails with some Microsoft
runtimes. Review rounding across compiler optimizations, restoration on
exceptions and any pruning that could discard a useful exchange. Start
from the proof logic and tests if there is renewed demand for this feature.
