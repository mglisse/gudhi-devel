/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 */

/** \defgroup wasserstein_distance Wasserstein distance
 *
 * \section wasserstein_definition Distance between diagrams
 *
 * Choose a partial matching between the diagrams. Each real pair costs its
 * \f$L^p\f$ distance raised to power \f$q\f$. Each unmatched point pays the
 * corresponding cost to the diagonal. The distance is the \f$q\f$-th root
 * of the minimum total cost. The experimental CPU solver supports
 * \f$1\le q<\infty\f$ and \f$1\le p\le\infty\f$. Bounds refer to the
 * coordinates and exponents after conversion to double precision.
 *
 * \ref Gudhi::persistence_diagram::wasserstein_distance returns an upper bound.
 * \ref Gudhi::persistence_diagram::wasserstein_distance_with_bounds returns
 * both bounds and can include a matching. For finite results the endpoints
 * satisfy \f$L\le W_q\le U\le (1+\delta)L\f$. Matching indices refer to
 * the original inputs, with -1 for the diagonal. Several different matchings
 * may meet the requested accuracy.
 *
 * \code{.cpp}
 * #include <gudhi/Wasserstein.h>
 * #include <utility>
 * #include <vector>
 *
 * int main() {
 *   std::vector<std::pair<double,double>> x{{0,3}, {0,10}}, y{{0,3}, {0,1}};
 *   auto r = Gudhi::persistence_diagram::wasserstein_distance_with_bounds(
 *       x, y, 2, 2, 0.01, true);
 *   // The squared optimum is 50.5. Both diagrams have one deletion.
 *   return r.matching.size() == 3 ? 0 : 1;
 * }
 * \endcode
 *
 * \warning Use IEEE arithmetic with dynamic rounding in all translation units
 * instantiating the solver. Use \c -frounding-math \c -ffp-contract=off with GCC,
 * \c -ffp-model=strict with Clang or \c /fp:strict with MSVC. Keep gradual
 * underflow enabled. The solver throws if the available precision, range or
 * work budget prevents it from establishing the requested bound.
 *
 * \section wasserstein_algorithms Algorithms
 *
 * Essential intervals are matched by type and sorted finite endpoint. The
 * multiplicities of each type must agree for a finite distance. Points on
 * the diagonal have zero deletion cost.
 *
 * For finite points with a common birth or death, sorting suffices when
 * \f$p=1\f$. At order one a linear pass after sorting solves independent
 * chains of alternating crossings of the signed prefix count. At larger
 * orders the solver proposes a matching by refining a path on successively
 * finer subsequences. A separate pass checks a lower bound using the Monge
 * inequality. The solver can widen the search and try the general algorithm.
 * At order two with the Euclidean or maximum norm it can also solve a
 * pruned dynamic program with quadratic worst-case time. For selected
 * exponents on small exact grids the solver can aggregate repeated bars
 * into integer supplies and demands without perturbing coordinates.
 *
 * If nearest neighbors form a bijection, a comparison with the next
 * neighbor and the diagonal can certify it immediately. Otherwise the
 * general solver uses a sparse auction or shortest augmenting paths.
 * A feasible matching gives an upper bound. Rechecking the dual inequalities
 * against the complete pair set gives a lower bound, including constraints
 * absent from the sparse graph. This design draws on Baptiste Genest and
 * David Coeurjolly, [Scalable Exact Optimal Transport Assignments](https://arxiv.org/abs/2612.22399v1),
 * Sections 4, 5 and 8.3. GUDHI implements the algorithms independently.
 *
 * \section wasserstein_optimal Optimal matching
 *
 * Use \ref Gudhi::persistence_diagram::Wasserstein_method::optimal when
 * a downstream calculation requires an optimal plan. This mode uses
 * shortest augmenting paths for the general finite problem, sometimes
 * initialized by a few auction passes. It requires
 * proof of optimality even for a loose distance tolerance. A bound on
 * dual slack excludes pairs that cannot occur in an optimum. The remaining
 * exchanges form a directed graph. Nonnegative cycle costs certify that
 * no change of matching can improve the cost. For the standard exponents
 * the check uses integer arithmetic from Boost.Multiprecision. When
 * individual bounds are inconclusive the solver compares entire paths.
 * Equal displacements can cancel exactly, as can proportional square
 * roots in the Euclidean order-one case. An improving cycle changes the
 * matching and triggers another proof.
 *
 * For general exponents, library powers can guide the search. Only
 * directed arithmetic contributes to the final bounds. Each finite
 * binary exponent is a sum of powers of two, so repeated squaring,
 * multiplication and square roots suffice. Reciprocal exponents are
 * rounded in the opposite direction for bases smaller than one.
 * Large exponents can exhaust the available floating-point range.
 *
 * The common-coordinate algorithms also support this mode. At order one,
 * with the Euclidean norm, comparisons on each chain reduce to the
 * sign of a + b sqrt(2) for integer a and b. At order two, a linear dual check tests each constraint
 * needed for tightness. Inconclusive cases can retry with integer costs.
 * For repeated points the solver can work with integral flows on distinct
 * sites, expanding the result to the original indices.
 *
 * Precision or work limits can still prevent a proof. In that case the
 * function throws. The distance remains an enclosure in floating point
 * and optimal matchings need not be unique.
 */
