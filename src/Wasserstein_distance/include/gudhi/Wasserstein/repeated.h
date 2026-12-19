/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 */
#ifndef GUDHI_WASSERSTEIN_REPEATED_H_
#define GUDHI_WASSERSTEIN_REPEATED_H_

#include <gudhi/Wasserstein/optimal.h>

/// \cond
namespace Gudhi::persistence_diagram::wasserstein_detail {

// Even the set of tight pairs can be quadratic in the number of copies.
// For a small number of distinct locations solve directly on those sites.
// No quantization. Keep original indices to expand the integral flow.
struct Location {
  Point p;
  vector<int> copies;
};
using Locations = vector<Location>;

inline bool group_locations(const Diagram& d, Locations& sites) {
  // Reject varied inputs before allocating a vector of indices per site.
  sites.reserve(16);
  auto find = [&](Point p) {
    return std::find_if(sites.begin(), sites.end(), [&](const Location& s) { return s.p.x == p.x && s.p.y == p.y; });
  };
  for (auto p : d)
    if (find(p) == sites.end()) {
      if (sites.size() == 16) return false;
      sites.push_back({p, {}});
    }
  for (auto p : d) find(p)->copies.push_back(p.index);
  return true;
}

struct Shipment {
  int from, to, flow;
  Integer value, lo, hi;
};

template <class M>
[[gnu::noinline]] double shipment_cost(const vector<Shipment>& edges, const Locations& x, const Locations& y) {
  int n = x.size(), diagonal = n + int(y.size());
  double sum = 0;
  for (const auto& e : edges) {
    if (!e.flow) continue;
    double cost = e.from == diagonal ? M::diag(y[e.to - n].p)
                  : e.to == diagonal ? M::diag(x[e.from].p)
                                     : M::pair(x[e.from].p, y[e.to - n].p);
    sum += e.flow * cost;
  }
  return sum;
}

template <int P, int Q>
bool repeated(const Diagram& a, const Diagram& b, Problem& problem) {
  if (a.size() + b.size() < 128) return false;
  Locations x, y;
  if (!group_locations(a, x) || !group_locations(b, y)) return false;
  int n = x.size(), m = y.size(), diagonal = n + m;
  int unit = unit_exponent(x, y);
  auto point = [unit](Point p) { return Exact_point{ticks(p.x, unit), ticks(p.y, unit)}; };
  vector<Shipment> edges;
  auto add = [&](int u, int v, int flow, Integer cost) {
    edges.push_back({u, v, flow, cost, cost_bound<P, Q>(cost, false), cost_bound<P, Q>(cost, true)});
  };
  // Start with all mass deleted. Each site has a fixed supply or
  // demand. A cycle in the residual graph preserves all these balances.
  for (int i = 0; i < n; ++i) {
    auto p = point(x[i].p);
    add(i, diagonal, x[i].copies.size(), measured_cost<P, Q>(p, nullptr));
    for (int j = 0; j < m; ++j) {
      auto q = point(y[j].p);
      add(i, j + n, 0, measured_cost<P, Q>(p, &q));
    }
  }
  for (int j = 0; j < m; ++j) add(diagonal, j + n, y[j].copies.size(), measured_cost<P, Q>(point(y[j].p), nullptr));

  for (int step = 0;; ++step) {
    if (step > 4 * (n * m + n + m)) return false;
    Exchanges graph(diagonal + 1);
    for (int k = 0; k < int(edges.size()); ++k) {
      const auto& e = edges[k];
      graph[e.from].push_back({e.from, e.to, k, e.lo});
      if (e.flow) graph[e.to].push_back({e.to, e.from, k, -e.hi});
    }
    auto collect = [&](Radical_sum& total, const Exchange& move, int sign) {
      const auto& e = edges[move.row];
      total.add(e.value, move.from == e.from ? sign : -sign);
    };
    vector<const Exchange*> cycle;
    auto status = resolve<(P == 2 && Q == 1)>(graph, collect, cycle);
    if (status == Proof::undecided) return false;
    if (status == Proof::optimal) break;
    // The forward graph is acyclic, so every cycle undoes some flow.
    int amount = std::numeric_limits<int>::max();
    for (auto move : cycle) {
      const auto& e = edges[move->row];
      if (move->from != e.from) amount = min(amount, e.flow);
    }
    for (auto move : cycle) {
      auto& e = edges[move->row];
      e.flow += move->from == e.from ? amount : -amount;
    }
  }
  using M = Metric<P, Q>;
  rounding(FE_DOWNWARD);
  double lo = shipment_cost<M>(edges, x, y);
  rounding(FE_UPWARD);
  double hi = shipment_cost<M>(edges, x, y);
  if (!problem.accept<Q>({lo, hi})) return false;
  if (problem.matching) {
    auto take = [](Location& s) {
      int i = s.copies.back();
      s.copies.pop_back();
      return i;
    };
    for (const auto& e : edges)
      for (int i = 0; i < e.flow; ++i)
        problem.pair(e.from == diagonal ? -1 : take(x[e.from]), e.to == diagonal ? -1 : take(y[e.to - n]));
  }
  return true;
}

}  // namespace Gudhi::persistence_diagram::wasserstein_detail
/// \endcond
#endif
