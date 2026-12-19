/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 */

#ifndef GUDHI_WASSERSTEIN_GEOMETRY_H_
#define GUDHI_WASSERSTEIN_GEOMETRY_H_

#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#if defined(__SSE2__) || defined(_M_X64)
#include <xmmintrin.h>
#endif

namespace Gudhi::persistence_diagram {

/** \ingroup wasserstein_distance
 * \brief Solver selection for wasserstein_distance().
 */
enum class Wasserstein_method {
  automatic, /**< Specialize common births or deaths and small grids, then choose a sparse solver. */
  auction,   /**< Force the sparse auction for the finite part. */
  paths,     /**< Force shortest augmenting paths for the finite part. */
  optimal    /**< Require a proof of matching optimality. May throw even if the distance is accurate. */
};

/** \ingroup wasserstein_distance
 * \brief Bounds on the distance, optionally accompanied by a matching.
 */
struct Wasserstein_result {
  double lower_bound = 0; /**< Lower bound on the optimal distance. */
  double upper_bound = 0; /**< Upper bound, also valid for the returned matching. */
  std::vector<std::array<int, 2>>
      matching; /**< Original indices, with -1 for the diagonal. Empty if not requested or infinite. */
};

}  // namespace Gudhi::persistence_diagram
/// \cond
namespace Gudhi::persistence_diagram::wasserstein_detail {

using std::max;
using std::min;
using std::vector;
inline constexpr double inf = std::numeric_limits<double>::infinity();

inline void rounding(int mode) {
  if (std::fesetround(mode) != 0) throw std::runtime_error("Cannot set Wasserstein rounding mode");
}

// The environment is thread-local. In particular, restore the caller's mode
// when validation or a budget check throws.
struct Restore_rounding {
  int previous = std::fegetround();
  Restore_rounding() {
#if defined(__FAST_MATH__) || defined(_M_FP_FAST)
    throw std::runtime_error("Wasserstein bounds require strict floating-point arithmetic");
#endif
#if defined(__SSE2__) || defined(_M_X64)
    if (_mm_getcsr() & ((1u << 15) | (1u << 6)))
      throw std::runtime_error("Wasserstein bounds require gradual underflow");
#endif
    if (previous < 0 || !std::numeric_limits<double>::is_iec559) throw std::runtime_error("IEEE rounding unavailable");
  }
  ~Restore_rounding() { std::fesetround(previous); }
};

struct Point {
  double x, y;
  int index = -1;
};
using Diagram = vector<Point>;
struct Costs {
  double lo = 0, hi = 0;
};

template <int Q>
inline double power(double r) {
  return Q == 1 ? r : r * r;
}
// Use nonnegative subtractions so directed rounding also bounds absolute differences.
inline double diff(double x, double y) { return max(x, y) - min(x, y); }
template <int P, int Q>
struct Metric {
  Metric certified() const { return {}; }
  static double cost(double dx, double dy) {
    if constexpr (P == 2) {
      double s = dx * dx + dy * dy;
      return Q == 2 ? s : std::sqrt(s);
    } else {
      double d = P == 1 ? dx + dy : max(dx, dy);
      return Q == 2 ? d * d : d;
    }
  }
  static double pair(Point a, Point b) { return cost(diff(a.x, b.x), diff(a.y, b.y)); }
  static double diag(Point a) {
    double h = diff(a.x, a.y);
    if constexpr (P == 2) {
      double s = (h * 0.5) * h;
      return Q == 2 ? s : std::sqrt(s);
    } else {
      if (P == 0) h *= 0.5;
      return Q == 2 ? h * h : h;
    }
  }
};

// Nonnegative base and finite positive binary64 exponent. Evaluate the
// integer bits by squaring and the fractional bits by successive square
// roots. Every operation is monotone in its nonnegative operands.
inline double real_power(double x, double exponent) {
  if (x == 0 || x == 1 || exponent == 1) return x;
  if (exponent == 2) return x * x;
  if (exponent == .5) return std::sqrt(x);
  double whole = std::floor(exponent);
  double fraction = exponent - whole;
  double result = 1;
  for (double base = x; whole > 0;) {
    double half = std::floor(.5 * whole);
    if (whole != 2 * half) result *= base;
    whole = half;
    if (whole > 0) base *= base;
  }
  while (fraction > 0) {
    x = std::sqrt(x);
    fraction *= 2;
    if (fraction >= 1) {
      result *= x;
      fraction -= 1;
    }
  }
  return result;
}

// Keep the division in the current rounding mode, including across
// repeated calls with the same denominator. Below 1 the power decreases
// with its exponent, so divide a negative numerator for the opposite bound.
inline double inverse(double exponent, bool reverse = false) {
  volatile double numerator = reverse ? -1. : 1.;
  return std::abs(numerator / exponent);
}

// P = -1 and Q = 0 mark the general case. A metric is local to a
// single call, even when Python runs several distances concurrently.
template <>
struct Metric<-1, 0> {
  double p, q;
  bool directed;
  double root, diagonal;

  Metric(double p, double q, bool directed = false)
      : p(p), q(q), directed(directed), root(inverse(p)), diagonal(.5 * raise(2., root)) {}

  // libm powers are only proposals. Construct a fresh metric under the
  // requested rounding direction for every pass that contributes a bound.
  double raise(double x, double e) const {
    if (e == 0) return 1.;
    if (directed || e == 1 || e == 2 || e == .5) return real_power(x, e);
    return std::pow(x, e);
  }
  Metric certified() const { return {p, q, true}; }
  double cost(double dx, double dy) const {
    if (p == 1) return raise(dx + dy, q);
    if (p == inf) return raise(max(dx, dy), q);
    if (p == q) return raise(dx, q) + raise(dy, q);
    if (p == 2) return raise(std::sqrt(dx * dx + dy * dy), q);
    // Taking the ratio after bounding both differences is valid: the
    // norm is monotone in both input differences. The outer base is >=1.
    double large = max(dx, dy), small = min(dx, dy);
    if (small == 0) return raise(large, q);
    return raise(large * raise(1 + raise(small / large, p), root), q);
  }
  double pair(Point a, Point b) const { return cost(diff(a.x, b.x), diff(a.y, b.y)); }
  double diag(Point a) const {
    double h = diff(a.x, a.y);
    if (p == q) return 2 * raise(.5 * h, q);
    return raise(h * diagonal, q);
  }
};

// All solvers return powered costs in the same scaled coordinate system.
// Round the essential contribution, root, inverse scaling and test outwards too.
struct Problem {
  double delta;
  bool matching;
  int shift;
  Costs essential;
  Wasserstein_result result;
  double order = 1, ground = inf;  // Runtime exponents for Metric<-1, 0> only.

  void pair(int i, int j) {
    if (matching) result.matching.push_back({i, j});
  }

  template <int Q>
  bool accept(Costs finite) {
    rounding(FE_UPWARD);
    double hi = finite.hi + essential.hi;
    if constexpr (Q == 2) hi = std::sqrt(hi);
    if constexpr (Q == 0) hi = real_power(hi, inverse(order, hi < 1));
    hi = std::scalbn(hi, -shift);
    rounding(FE_DOWNWARD);
    double lo = max(0., finite.lo) + essential.lo;
    if constexpr (Q == 2) lo = std::sqrt(lo);
    if constexpr (Q == 0) lo = real_power(lo, inverse(order, lo < 1));
    lo = std::scalbn(lo, -shift);
    double limit = (1. + delta) * lo;
    rounding(FE_TONEAREST);
    if (!std::isfinite(hi) || !std::isfinite(lo) || lo > hi || hi > limit) return false;
    result.lower_bound = lo;
    result.upper_bound = hi;
    return true;
  }
};

}  // namespace Gudhi::persistence_diagram::wasserstein_detail
/// \endcond

#endif  // GUDHI_WASSERSTEIN_GEOMETRY_H_
