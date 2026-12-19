/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 */

#ifndef GUDHI_WASSERSTEIN_OPTIMAL_H_
#define GUDHI_WASSERSTEIN_OPTIMAL_H_

#include <gudhi/Wasserstein/geometry.h>
#include <boost/multiprecision/cpp_int.hpp>
#include <deque>
#include <type_traits>

/// \cond
namespace Gudhi::persistence_diagram::wasserstein_detail {

// Exclude any alternative with slack greater than the certified gap.
// An optimal plan has total slack at most that gap, and all slacks are
// nonnegative. Candidate costs alone need the exact calculation below.
struct Eligible {
  double threshold;
  vector<int> columns;
  double worst() const { return threshold; }
  void offer(int j, double value) {
    if (value < threshold) columns.push_back(j);
  }
};

// Represent all coordinates as even integers in a common power-of-two
// unit. For the Euclidean ground metric at order one, we also enclose
// square roots on a finer integer lattice.
using Integer = boost::multiprecision::cpp_int;
struct Exact_point {
  Integer x, y;
};
template <class Side>
int unit_exponent(const Side& a, const Side& b) {
  int least = 1024;
  for (auto s : {&a, &b})
    for (auto& v : *s)
      for (double x : {v.p.x, v.p.y})
        if (x != 0) least = min(least, std::ilogb(std::abs(x)));
  return least - 53;
}

inline Integer ticks(double x, int unit) {
  if (!x) return 0;
  int exponent;
  auto t = static_cast<std::int64_t>(std::scalbn(std::frexp(x, &exponent), 53));
  return Integer(t) << (exponent - 53 - unit);
}

template <int P, int Q>
Integer measured_cost(const Exact_point& a, const Exact_point* b) {
  Integer dx, dy;
  if (b) {
    dx = abs(a.x - b->x);
    dy = abs(a.y - b->y);
  } else
    dx = dy = (a.y - a.x) / 2;
  // Keep the radicand for Euclidean distances at order one, so
  // identical lengths can cancel exactly before enclosing the root.
  if constexpr (P == 2) return dx * dx + dy * dy;
  Integer d = P == 1 ? Integer(dx + dy) : std::max(dx, dy);
  if constexpr (Q == 1) return d;
  return d * d;
}

template <int P, int Q>
Integer cost_bound(const Integer& value, bool upper) {
  if constexpr (P == 2 && Q == 1) {
    Integer z = value << 128;
    Integer t = sqrt(z);
    if (t * t > z || (t + 1) * (t + 1) <= z) throw std::logic_error("Invalid integer square root");
    if (upper && t * t < z) ++t;
    return t;
  }
  return value;
}

struct Exchange {
  int from, to, row;  // Original row (-1 for a column deletion) or shipment index.
  Integer weight;     // Exact or rounded down in units of 2^-64 ticks.
};
using Exchanges = vector<vector<Exchange>>;

enum class Proof { optimal, improved, undecided };

// The fast certificate uses lower bounds on individual arcs. At order
// one in L2, their sum can be strictly negative on a zero-cost cycle.
// In that case compare entire path costs before rounding the radicals.
struct Radical_sum {
  // Each group contributes numerator / sqrt(r).
  // sqrt(t) is a rational multiple of sqrt(r) iff r*t is a square.
  // Then sqrt(t) = sqrt(r*t) / sqrt(r). No integer factorization needed.
  struct Group {
    Integer r, numerator;
  };
  vector<Group> groups;
  void add(const Integer& t, int sign) {
    if (t == 0) return;
    for (auto& g : groups) {
      if (g.r == t) {
        g.numerator += sign * t;
        return;
      }
      Integer product = g.r * t;
      Integer k = sqrt(product);
      if (k * k == product) {
        g.numerator += sign * k;
        return;
      }
    }
    groups.push_back({t, sign * t});
  }

  // Test whether sum(numerator / sqrt(r)) is negative. Only strict
  // improvements can change the matching. Never round a near tie to zero.
  bool negative() const {
    for (int bits : {128, 512, 2048, 4608}) {
      Integer lo = 0, hi = 0;
      for (auto& g : groups) {
        if (g.numerator == 0) continue;
        Integer z = (g.numerator * g.numerator) << (2 * bits);
        Integer q = z / g.r;
        Integer k = sqrt(q);
        if (k * k > q || (k + 1) * (k + 1) <= q) throw std::logic_error("Invalid integer square root");
        Integer u = k + (k * k * g.r != z ? 1 : 0);
        if (g.numerator > 0) {
          lo += k;
          hi += u;
        } else {
          lo -= u;
          hi -= k;
        }
      }
      if (lo >= 0) return false;
      if (hi < 0) return true;
    }
    throw std::runtime_error("Could not separate Wasserstein path costs");
  }
};

// An ambiguous cycle can exchange identical costs on different arcs.
// Compare the whole exchange, grouping equal absolute displacements on
// the exact input lattice. This also handles permutations of duplicates.
struct Power_sum {
  struct Term {
    Integer dx, dy;
    Costs cost;
    int count;
  };
  vector<Term> terms;
  double p = 1, q = 1;
  void add(Point a, const Point* b, int sign, int unit, const Metric<-1, 0>& metric) {
    p = metric.p;
    q = metric.q;
    Integer dx, dy;
    if (b) {
      dx = abs(ticks(a.x, unit) - ticks(b->x, unit));
      dy = abs(ticks(a.y, unit) - ticks(b->y, unit));
    } else {
      dx = dy = (ticks(a.y, unit) - ticks(a.x, unit)) / 2;
    }
    if (dx < dy) dx.swap(dy);
    if (dx == 0) return;
    if (p == 1) dx += dy;
    if (p == 1 || p == inf) dy = 0;
    for (auto& t : terms) {
      if (t.dx == dx && t.dy == dy) {
        t.count += sign;
        return;
      }
    }
    rounding(FE_UPWARD);
    auto upper = metric.certified();
    double hi = b ? upper.pair(a, *b) : upper.diag(a);
    rounding(FE_DOWNWARD);
    double lo = b ? metric.pair(a, *b) : metric.diag(a);
    terms.push_back({std::move(dx), std::move(dy), {lo, hi}, sign});
  }

  bool negative() const {
    // All terms are in the same power-of-two coordinate system.
    double lo = 0, neg_hi = 0;
    for (auto& t : terms) {
      if (!t.count) continue;
      lo += t.count * (t.count > 0 ? t.cost.lo : t.cost.hi);
      neg_hi += -t.count * (t.count > 0 ? t.cost.hi : t.cost.lo);
    }
    if (lo >= 0) return false;
    if (neg_hi > 0) return true;
    // At order one proportional displacements have proportional costs,
    // including the two half-lifetimes of a deletion versus a real pair.
    if (q == 1) {
      vector<Exact_point> net;
      for (auto& t : terms) {
        if (!t.count) continue;
        auto it = std::find_if(net.begin(), net.end(),
                               [&](const Exact_point& r) { return r.x != 0 && r.x * t.dy == r.y * t.dx; });
        if (it == net.end())
          net.push_back({t.count * t.dx, t.count * t.dy});
        else {
          it->x += t.count * t.dx;
          it->y += t.count * t.dy;
        }
      }
      if (std::all_of(net.begin(), net.end(), [](const Exact_point& r) { return r.x == 0; })) return false;
    }
    // With very large p even a strict difference can be below the
    // representable range. A componentwise comparison still proves its
    // sign. For the infinity norm dy has already been set to zero.
    vector<const Term*> positive, negative;
    for (auto& t : terms) {
      auto& side = t.count > 0 ? positive : negative;
      side.insert(side.end(), std::abs(t.count), &t);
    }
    if (positive.size() == negative.size()) {
      auto less = [](const Term* a, const Term* b) { return a->dx == b->dx ? a->dy < b->dy : a->dx < b->dx; };
      std::sort(positive.begin(), positive.end(), less);
      std::sort(negative.begin(), negative.end(), less);
      bool le = true, ge = true;
      for (std::size_t i = 0; i < positive.size(); ++i) {
        auto& a = *positive[i];
        auto& b = *negative[i];
        le &= a.dx <= b.dx && a.dy <= b.dy;
        ge &= a.dx >= b.dx && a.dy >= b.dy;
      }
      if (ge) return false;
      if (le) return true;
    }
    // If twice the order is a small integer multiple of the ground
    // exponent, the squared powered cost is an integer in lattice units.
    // The infinity norm reduces to the larger coordinate difference.
    double power = p == inf ? 1 : p;
    if (q <= 8 && 2 * q == std::floor(2 * q) && power <= 2 * q && power == std::floor(power) &&
        int(2 * q) % int(power) == 0) {
      unsigned exponent = unsigned(power);
      Radical_sum total;
      for (auto& t : terms) {
        if (!t.count) continue;
        Integer sum = pow(t.dx, exponent) + pow(t.dy, exponent);
        total.add(pow(sum, unsigned(2 * q) / exponent), t.count);
      }
      return total.negative();
    }
    throw std::runtime_error("Could not separate Wasserstein path costs");
  }
};

// Used after the fast price test, or directly for small flows. Each label retains the
// actual path that gave it its price, even if a predecessor later moves.
// A strict decrease revisiting a vertex gives an improving simple cycle.
// Apply it, then require a fresh proof on the updated matching.
template <bool Irrational, class Sum = Radical_sum, class Collect>
Proof resolve(const Exchanges& graph, Collect collect, vector<const Exchange*>& cycle) {
  struct Label {
    Integer lo;
    vector<const Exchange*> path;
  };
  vector<Label> labels(graph.size());
  vector<bool> queued(graph.size(), true);
  std::deque<int> queue;
  for (int j = 0; j < int(graph.size()); ++j) queue.push_back(j);

  std::uint64_t work = 0;
  constexpr std::uint64_t limit = 8000000;
  while (!queue.empty()) {
    int u = queue.front();
    queue.pop_front();
    queued[u] = false;
    const auto& src = labels[u];
    for (const auto& e : graph[u]) {
      if (++work > limit) return Proof::undecided;
      auto& dst = labels[e.to];
      Integer next = src.lo + e.weight;
      if constexpr (Irrational) {
        // In the radical solver each arc loses less than two units.
        // For general powers there is no such estimate, always compare.
        constexpr bool radical = std::is_same_v<Sum, Radical_sum>;
        if (radical && next >= dst.lo + 2 * dst.path.size()) continue;
        if (!radical || next + 2 * (1 + src.path.size()) > dst.lo) {
          std::uint64_t count = src.path.size() + dst.path.size() + 1;
          work += count * count;
          if (work > limit) return Proof::undecided;
          Sum total;
          collect(total, e, 1);
          for (auto p : src.path) collect(total, *p, 1);
          for (auto p : dst.path) collect(total, *p, -1);
          if (!total.negative()) continue;
        }
      } else if (next >= dst.lo) {
        continue;
      }
      work += src.path.size() + 1;
      if (work > limit) return Proof::undecided;
      auto first = std::find_if(src.path.begin(), src.path.end(), [&](auto p) { return p->from == e.to; });
      if (first != src.path.end()) {
        cycle.assign(first, src.path.end());
        cycle.push_back(&e);
        return Proof::improved;
      }
      dst.lo = std::move(next);
      dst.path = src.path;
      dst.path.push_back(&e);
      if (!queued[e.to]) {
        queue.push_back(e.to);
        queued[e.to] = true;
      }
    }
  }
  return Proof::optimal;
}

template <int P, int Q, class Side>
Proof resolve_matching(const Exchanges& graph, Side& a, Side& b, int unit, const vector<Exact_point>& cols) {
  int diagonal = b.size();
  auto collect = [&](Radical_sum& total, const Exchange& e, int sign) {
    if (e.row < 0) {
      if (e.from == diagonal)
        total.add(measured_cost<2, 1>(cols[e.to], nullptr), sign);
      else
        total.add(measured_cost<2, 1>(cols[e.from], nullptr), -sign);
    } else {
      auto p = a[e.row].p;
      Exact_point pt{ticks(p.x, unit), ticks(p.y, unit)};
      auto length = [&](int j) { return measured_cost<2, 1>(pt, j == diagonal ? nullptr : &cols[j]); };
      total.add(length(e.to), sign);
      total.add(length(e.from), -sign);
    }
  };

  vector<const Exchange*> cycle;
  auto result = resolve<(P == 2 && Q == 1)>(graph, collect, cycle);
  for (auto move : cycle) {
    if (move->row >= 0) a[move->row].mate = move->to == diagonal ? -1 : move->to;
    if (move->to != diagonal) b[move->to].mate = move->row;
  }
  return result;
}

// For arbitrary exponents certify the residual graph using directed
// arithmetic. Decreases are rounded down, so stable finite labels prove
// all inequalities. An ambiguous cycle can prevent stabilization.
template <class Side, class Tree, class Winners>
Proof prove_general(Side& a, Side& b, const Tree& tree, const Winners& winners, double hi, double lo) {
  const int m = b.size(), n = a.size(), diagonal = m;
  struct Change {
    int to, row;
    double cost;
  };
  vector<vector<Change>> arcs(m + 1);
  vector<double> current(n), deletion(m);
  rounding(FE_UPWARD);
  auto upper = tree.metric.certified();
  for (int i = 0; i < n; ++i) {
    auto& x = a[i];
    current[i] = x.mate < 0 ? upper.diag(x.p) : upper.pair(x.p, b[x.mate].p);
  }
  for (int j = 0; j < m; ++j)
    if (b[j].mate < 0) deletion[j] = upper.diag(b[j].p);
  rounding(FE_DOWNWARD);
  double gap = lo > 0 ? -(lo - hi) : inf;
  for (auto& item : tree.items) {
    int j = item.j;
    if (b[j].mate < 0)
      arcs[j].push_back({diagonal, -1, -deletion[j]});
    else {
      double d = tree.metric.diag(item.p);
      if (d - item.v <= gap) arcs[diagonal].push_back({j, -1, d});
    }
  }
  Eligible possible;
  std::uint64_t edges = 0;
  for (int i = 0; i < n; ++i) {
    auto& x = a[i];
    int k = x.mate < 0 ? diagonal : x.mate;
    double u = winners[i].a[0].val;
    possible.columns.clear();
    possible.threshold = std::nextafter(-(-u - gap), inf);
    tree.search(x.p, possible, 1, 0, m);
    edges += possible.columns.size();
    if (edges > 128ULL * (n + m)) return Proof::undecided;
    if (k != diagonal) {
      double d = tree.metric.diag(x.p);
      if (d - u <= gap) arcs[k].push_back({diagonal, i, d - current[i]});
    }
    for (int j : possible.columns) {
      if (j == k) continue;
      bool same_site = k != diagonal && b[k].p.x == b[j].p.x && b[k].p.y == b[j].p.y;
      arcs[k].push_back({j, i, same_site ? 0. : tree.metric.pair(x.p, b[j].p) - current[i]});
    }
  }
  vector<double> price(m + 1);
  std::deque<int> queue;
  vector<bool> active(m + 1, true);
  for (int j = 0; j <= m; ++j) queue.push_back(j);
  std::uint64_t work = 0;
  while (!queue.empty()) {
    int u = queue.front();
    queue.pop_front();
    active[u] = false;
    work += arcs[u].size();
    if (work > 100 * (edges + n + m)) {
      // Preserve the actual arc endpoints so the slow pass can cancel
      // terms before enclosing the difference between paths.
      Exchanges graph(m + 1);
      for (int j = 0; j <= m; ++j)
        for (auto e : arcs[j]) graph[j].push_back({j, e.to, e.row, 0});
      int unit = unit_exponent(a, b);
      auto collect = [&](Power_sum& total, const Exchange& e, int sign) {
        auto term = [&](int j, int s) {
          if (e.row >= 0)
            total.add(a[e.row].p, j == diagonal ? nullptr : &b[j].p, s, unit, tree.metric);
          else if (j != diagonal)
            total.add(b[j].p, nullptr, s, unit, tree.metric);
        };
        term(e.to, sign);
        term(e.from, -sign);
      };
      vector<const Exchange*> cycle;
      auto result = resolve<true, Power_sum>(graph, collect, cycle);
      for (auto move : cycle) {
        if (move->row >= 0) a[move->row].mate = move->to == diagonal ? -1 : move->to;
        if (move->to != diagonal) b[move->to].mate = move->row;
      }
      return result;
    }
    for (auto e : arcs[u]) {
      double next = price[u] + e.cost;
      if (!std::isfinite(next)) return Proof::undecided;
      if (price[e.to] <= next) continue;
      price[e.to] = next;
      if (!active[e.to]) {
        queue.push_back(e.to);
        active[e.to] = true;
      }
    }
  }
  return Proof::optimal;
}

// A residual arc from k to j replaces the current mate k of a row
// by j. The extra vertex represents deletions on either side. Every
// alternative matching gives a circulation, hence a sum of cycles.
// Feasible node prices certify nonnegative cost for every such cycle.
template <int P, int Q, class Side, class Tree, class Winners>
Proof prove_optimal(Side& a, Side& b, const Tree& tree, const Winners& winners, double hi, double lo) {
  using M = Metric<P, Q>;
  const int m = b.size(), n = a.size(), diagonal = m;
  Exchanges arcs(m + 1);
  int unit = unit_exponent(a, b);
  vector<Exact_point> coords(m);
  vector<double> v(m);
  rounding(FE_DOWNWARD);
  double gap = lo > 0 ? -(lo - hi) : inf;
  for (auto item : tree.items) v[item.j] = item.v;
  for (int j = 0; j < m; ++j) {
    auto p = b[j].p;
    coords[j] = {ticks(p.x, unit), ticks(p.y, unit)};
    if (b[j].mate < 0)
      arcs[j].push_back({j, diagonal, -1, -cost_bound<P, Q>(measured_cost<P, Q>(coords[j], nullptr), true)});
    else if (M::diag(p) - v[j] <= gap)
      arcs[diagonal].push_back({diagonal, j, -1, cost_bound<P, Q>(measured_cost<P, Q>(coords[j], nullptr), false)});
  }
  std::uint64_t edges = 0;
  Eligible possible;
  for (int i = 0; i < n; ++i) {
    auto& x = a[i];
    int k = x.mate < 0 ? diagonal : x.mate;
    double u = winners[i].a[0].val;
    possible.columns.clear();
    possible.threshold = std::nextafter(-(-u - gap), inf);
    tree.search(x.p, possible, 1, 0, m);
    edges += possible.columns.size();
    if (edges > 128ULL * (m + n)) return Proof::undecided;
    bool deletion = k != diagonal && M::diag(x.p) - u <= gap;
    if (!deletion && possible.columns.size() == std::size_t(k != diagonal) &&
        (k == diagonal || possible.columns[0] == k))
      continue;
    Exact_point pt{ticks(x.p.x, unit), ticks(x.p.y, unit)};
    Integer current = measured_cost<P, Q>(pt, k == diagonal ? nullptr : &coords[k]);
    Integer upper = cost_bound<P, Q>(current, true);
    auto add = [&](int j) {
      auto next = measured_cost<P, Q>(pt, j == diagonal ? nullptr : &coords[j]);
      Integer change = 0;
      if (next != current) change = cost_bound<P, Q>(next, false) - upper;
      arcs[k].push_back({k, j, i, std::move(change)});
    };
    if (deletion) add(diagonal);
    for (int j : possible.columns)
      if (j != k) add(j);
  }
  // Relax difference constraints until all are satisfied or the work
  // budget is exhausted. No negative cycle can pass this test.
  vector<Integer> price(m + 1);
  std::deque<int> queue;
  vector<bool> active(m + 1, true);
  for (int j = 0; j <= m; ++j) queue.push_back(j);
  std::uint64_t work = 0;
  while (!queue.empty()) {
    int u = queue.front();
    queue.pop_front();
    active[u] = false;
    work += arcs[u].size();
    if (work > 100 * (edges + n + m)) {
      // Paths in the slow pass also retain the original radicals.
      return resolve_matching<P, Q>(arcs, a, b, unit, coords);
    }
    for (const auto& e : arcs[u]) {
      if (price[e.to] <= price[u] + e.weight) continue;
      price[e.to] = price[u] + e.weight;
      if (!active[e.to]) {
        queue.push_back(e.to);
        active[e.to] = true;
      }
    }
  }
  return Proof::optimal;
}

}  // namespace Gudhi::persistence_diagram::wasserstein_detail
/// \endcond
#endif
