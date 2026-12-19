/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 */
#ifndef GUDHI_WASSERSTEIN_H_
#define GUDHI_WASSERSTEIN_H_

#include <gudhi/Wasserstein/common.h>
#include <gudhi/Wasserstein/grid.h>
#include <gudhi/Wasserstein/repeated.h>
#include <gudhi/Wasserstein/sparse.h>
#include <tuple>

namespace Gudhi::persistence_diagram {
/// \cond
namespace wasserstein_detail {

struct Parts {
  Diagram finite;
  // (-inf,y), (x,+inf), (-inf,+inf). Each type must match its own type.
  std::array<Line, 3> essential;
  double magnitude = 0;
};

template <class Range>
Parts split(const Range& diagram, bool right, Problem& problem) {
  Parts parts;
  int i = 0;
  for (auto&& pt : diagram) {
    if (i == std::numeric_limits<int>::max()) throw std::length_error("Too many Wasserstein points");
    double x = std::get<0>(pt), y = std::get<1>(pt);
    if (!(x <= y)) throw std::invalid_argument("Expected birth <= death and no NaN");
    if (x == y)
      problem.pair(right ? -1 : i, right ? i : -1);
    else if (x == -inf && y == inf)
      parts.essential[2].push_back({0, i});
    else if (x == -inf)
      parts.essential[0].push_back({y, i});
    else if (y == inf)
      parts.essential[1].push_back({x, i});
    else
      parts.finite.push_back({x, y, i});
    if (x != y) {
      if (std::isfinite(x)) parts.magnitude = max(parts.magnitude, std::abs(x));
      if (std::isfinite(y)) parts.magnitude = max(parts.magnitude, std::abs(y));
    }
    ++i;
  }
  return parts;
}

// Avoid overflow and underflow of squared distances without rounding
// coordinates to a new grid. Refuse an inexact conversion.
inline void scale(Parts& parts, int shift) {
  auto change = [shift](double& t) {
    double v = std::scalbn(t, shift);
    if (std::scalbn(v, -shift) != t) throw std::runtime_error("Wasserstein coordinate range too wide to rescale");
    t = v;
  };
  for (auto& p : parts.finite) {
    change(p.x);
    change(p.y);
  }
  for (auto& line : parts.essential)
    for (auto& p : line) change(p.t);
}

template <int Q>
[[gnu::noinline]] double essential_cost(const Parts& a, const Parts& b, double order) {
  double c = 0;
  for (int type = 0; type < 2; ++type)
    for (std::size_t i = 0; i < a.essential[type].size(); ++i) {
      double d = diff(a.essential[type][i].t, b.essential[type][i].t);
      c += Q == 0 ? real_power(d, order) : power<Q>(d);
    }
  return c;
}

template <int Q>
void essentials(Parts& a, Parts& b, Problem& problem) {
  for (int type = 0; type < 3; ++type) {
    auto &x = a.essential[type], &y = b.essential[type];
    sort_line(x);
    sort_line(y);
    if (problem.matching)
      for (std::size_t i = 0; i < x.size(); ++i) problem.pair(x[i].index, y[i].index);
  }
  rounding(FE_DOWNWARD);
  problem.essential.lo = essential_cost<Q>(a, b, problem.order);
  rounding(FE_UPWARD);
  problem.essential.hi = essential_cost<Q>(a, b, problem.order);
  rounding(FE_TONEAREST);
}

inline bool less(Point a, Point b) { return a.x == b.x ? a.y < b.y : a.x < b.x; }
inline bool same(Point a, Point b) { return a.x == b.x && a.y == b.y; }

// Cancellation is valid under a metric (q=1). For q>1 only recognize
// exact equality of the entire multiset. Sample before paying for sorting.
inline void cancel(Diagram& a, Diagram& b, Problem& problem, bool metric) {
  if (!metric && a.size() != b.size()) return;
  bool ordered = a.size() == b.size() && std::equal(a.begin(), a.end(), b.begin(), same);
  if (!ordered) {
    // Look for overlap, including when a rare feature happens to come first.
    auto sample_end = a.begin() + min<std::size_t>(metric ? 4 : 1, a.size());
    if (std::none_of(b.begin(), b.end(),
                     [&](Point p) { return std::any_of(a.begin(), sample_end, [&](Point q) { return same(p, q); }); }))
      return;
    std::sort(a.begin(), a.end(), less);
    std::sort(b.begin(), b.end(), less);
    if (!metric && !std::equal(a.begin(), a.end(), b.begin(), same)) return;
  }
  std::size_t i = 0, j = 0, n = 0, m = 0;
  while (i < a.size() || j < b.size()) {
    if (i < a.size() && j < b.size() && same(a[i], b[j]))
      problem.pair(a[i++].index, b[j++].index);
    else if (j == b.size() || (i < a.size() && less(a[i], b[j])))
      a[n++] = a[i++];
    else
      b[m++] = b[j++];
  }
  a.resize(n);
  b.resize(m);
}

template <class M>
[[gnu::noinline]] double deletions(const Diagram& d, M metric) {
  double cost = 0;
  for (auto p : d) cost += metric.diag(p);
  return cost;
}

template <int P, int Q>
void solve(Diagram& a, Diagram& b, Problem& problem, Wasserstein_method method, Metric<P, Q> metric = {}) {
  if (!a.empty() && !b.empty()) {
    bool optimal = method == Wasserstein_method::optimal;
    if (method == Wasserstein_method::automatic || optimal) {
      if constexpr (Q == 0) {
        if (metric.p == 1 ? common<1, 0>(a, b, problem, optimal) : common<-1, 0>(a, b, problem, optimal)) return;
      } else {
        if (common<P, Q>(a, b, problem, optimal)) return;
        if constexpr (P == 0 || Q == 2)
          if (grid<P, Q>(a, b, problem, optimal)) return;
        if (optimal && repeated<P, Q>(a, b, problem)) return;
      }
    }
    cancel(a, b, problem, problem.order == 1);
  }
  if (a.empty() || b.empty()) {
    const auto& d = a.empty() ? b : a;
    rounding(FE_DOWNWARD);
    double lo = deletions(d, metric.certified());
    rounding(FE_UPWARD);
    double hi = deletions(d, metric.certified());
    if (problem.accept<Q>({lo, hi})) {
      if (problem.matching)
        for (auto p : d) problem.pair(a.empty() ? -1 : p.index, b.empty() ? -1 : p.index);
      return;
    }
  } else {
    bool automatic = method == Wasserstein_method::automatic;
    if (sparse<P, Q>(a, b, problem, method, metric)) return;
    if (automatic) {
      method = method == Wasserstein_method::paths ? Wasserstein_method::auction : Wasserstein_method::paths;
      if (sparse<P, Q>(a, b, problem, method, metric)) return;
    }
  }
  throw std::runtime_error("Could not certify the requested Wasserstein relative error");
}

template <int Q>
void dispatch(Parts& a, Parts& b, Problem& problem, double p, Wasserstein_method method) {
  essentials<Q>(a, b, problem);
  if (p == inf)
    solve<0, Q>(a.finite, b.finite, problem, method);
  else if (p == 1)
    solve<1, Q>(a.finite, b.finite, problem, method);
  else
    solve<2, Q>(a.finite, b.finite, problem, method);
}

}  // namespace wasserstein_detail
/// \endcond

/** \ingroup wasserstein_distance
 * \brief Experimental CPU Wasserstein distance with lower and upper bounds.
 *
 * \param x,y Two ranges of pairs (birth, death) convertible to double. Birth must be at most death.
 * \param order Finite Wasserstein exponent at least 1.
 * \param internal_p Ground norm exponent at least 1, including positive infinity.
 * \param delta Finite positive relative tolerance on the distance.
 * \param matching Include pairs of original indices, with -1 for the diagonal.
 * \param method Choice of finite solver. The default specializes common births, deaths and small grids.
 * Wasserstein_method::optimal requires proof that the plan minimizes the cost.
 *
 * \returns A Wasserstein_result satisfying lower_bound <= distance <= upper_bound
 * <= (1+delta) * lower_bound. A requested matching costs at most upper_bound.
 * Incompatible counts of essential intervals give two infinities and an empty matching.
 * \throws std::invalid_argument on invalid parameters or points.
 * \throws std::runtime_error if precision or the solver budget prevents certification.
 * \pre IEEE floating-point operations honoring dynamic rounding, including square root.
 * Use -frounding-math -ffp-contract=off with GCC, -ffp-model=strict with Clang
 * or /fp:strict with MSVC. Fast math and flushing subnormals to zero are unsupported.
 */
template <class Diagram1, class Diagram2>
Wasserstein_result wasserstein_distance_with_bounds(const Diagram1& x, const Diagram2& y, double order = 1,
                                                    double internal_p = std::numeric_limits<double>::infinity(),
                                                    double delta = .01, bool matching = false,
                                                    Wasserstein_method method = Wasserstein_method::automatic) {
  namespace w = wasserstein_detail;
  w::Restore_rounding guard;
  w::rounding(FE_TONEAREST);
  if (!(std::isfinite(order) && order >= 1) || !(internal_p >= 1) || !(std::isfinite(delta) && delta > 0))
    throw std::invalid_argument("Expected finite q >= 1, p >= 1 and finite delta > 0");
  bool general = (order != 1 && order != 2) || (internal_p != 1 && internal_p != 2 && internal_p != w::inf);
  w::Problem problem{delta, matching, 0, {}, {}, order, internal_p};
  auto a = w::split(x, false, problem);
  auto b = w::split(y, true, problem);
  for (int i = 0; i < 3; ++i)
    if (a.essential[i].size() != b.essential[i].size()) return {w::inf, w::inf, {}};
  if (a.finite.size() + b.finite.size() > std::size_t(std::numeric_limits<int>::max() / 4))
    throw std::length_error("Too many finite Wasserstein points");
  double span = std::max(a.magnitude, b.magnitude);
  if (span > 0 && (general || span < 0x1p-300 || span > 0x1p300)) {
    // All ground distances are at most four times the largest coordinate.
    // Leave room for summation and prices, especially at high orders.
    problem.shift = (general ? std::min(40, int(480 / order) - 3) : 0) - std::ilogb(span);
    w::scale(a, problem.shift);
    w::scale(b, problem.shift);
  }
  if (general) {
    w::essentials<0>(a, b, problem);
    w::solve<-1, 0>(a.finite, b.finite, problem, method, {internal_p, order});
  } else if (order == 1)
    w::dispatch<1>(a, b, problem, internal_p, method);
  else
    w::dispatch<2>(a, b, problem, internal_p, method);
  return std::move(problem.result);
}

/** \ingroup wasserstein_distance
 * \brief Return the upper endpoint of wasserstein_distance_with_bounds(), with the same arithmetic
 * requirements.
 */
template <class Diagram1, class Diagram2>
double wasserstein_distance(const Diagram1& x, const Diagram2& y, double order = 1,
                            double internal_p = std::numeric_limits<double>::infinity(), double delta = .01,
                            Wasserstein_method method = Wasserstein_method::automatic) {
  return wasserstein_distance_with_bounds(x, y, order, internal_p, delta, false, method).upper_bound;
}
}  // namespace Gudhi::persistence_diagram
#endif
