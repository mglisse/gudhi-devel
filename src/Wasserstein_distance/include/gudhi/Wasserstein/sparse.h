/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 */

#ifndef GUDHI_WASSERSTEIN_SPARSE_H_
#define GUDHI_WASSERSTEIN_SPARSE_H_

#include <gudhi/Wasserstein/geometry.h>
#include <type_traits>
#include <gudhi/Wasserstein/optimal.h>

/// \cond
namespace Gudhi::persistence_diagram::wasserstein_detail {

// Sparse optimization followed by a dual check on the whole diagram,
// inspired by Baptiste Genest and David Coeurjolly, Scalable Exact Optimal
// Transport Assignments, arXiv:2612.22399, especially Sections 4, 5 and 8.3.
// This independent implementation uses nearest neighbors and deterministic
// median partitions. No bid or augmenting path queries the kd-tree.
struct Edge {
  int j;
  double cost;
};
struct Vertex {
  Point p;
  double diag, price;
  int mate = -1;
  vector<Edge> adj;
  Vertex(Point pt, double a, double value) : p(pt), diag(a), price(value) {}
};
using Side = vector<Vertex>;

struct Box {
  double x0 = inf, x1 = -inf, y0 = inf, y1 = -inf, vmax = 0;
};
struct Item {
  Point p;
  double v;
  int j;
};
struct Neighbor {
  int j = -1;
  double val = inf;
};
template <int K>
struct Neighbors {
  Neighbor a[K];
  double worst() const { return a[K - 1].val; }
  void offer(int j, double value) {
    if (value >= worst()) return;
    int k = K - 1;
    while (k > 0 && value < a[k - 1].val) {
      a[k] = a[k - 1];
      --k;
    }
    a[k] = {j, value};
  }
};

// Retain the last three record improvements during the
// ordinary minimum query. Only the best value controls pruning.
struct Recent {
  Neighbor a[4];
  double worst() const { return a[0].val; }
  void offer(int j, double value) {
    if (value >= a[0].val) return;
    for (int k = 3; k > 0; --k) a[k] = a[k - 1];
    a[0] = {j, value};
  }
};
// Cheap lower bound on ||(dx,dy)||_p^q for tree pruning. For a costly
// fractional exponent, tabulate powers of two and eight tangents of
// t^q on [1,2). All positive coefficients are constructed downwards.
// Only the full cost routine supplies edge weights.
template <class M>
struct Screen {
  Screen(const M&, int) {}
};

template <>
struct Screen<Metric<-1, 0>> {
  double q;
  vector<double> scale;
  std::array<double, 8> value, slope;
  static constexpr int base = 1074;
  Screen(const Metric<-1, 0>& metric, int size) : q(metric.q) {
    if (q == 1 || q == 2 || q == 3 || q == 4 || q == 1.5 || q > 32 || size < 48) return;
    rounding(FE_DOWNWARD);
    scale.resize(base + 64);
    scale[base] = 1;
    double up = real_power(2., q), down = real_power(.5, q);
    // Generic inputs are scaled so differences are less than 2^43.
    for (int i = 1; i < 64 && i * q <= 1000; ++i) scale[base + i] = scale[base + i - 1] * up;
    for (int i = 1; i <= base; ++i) {
      scale[base - i] = scale[base - i + 1] * down;
      if (scale[base - i] == 0) break;
    }
    for (int i = 0; i < 8; ++i) {
      double t = 1. + i * .125;
      value[i] = real_power(t, q);
      slope[i] = (value[i] / t) * q;
    }
    rounding(FE_TONEAREST);
  }
  double bound(double x) const {
    if (q == 1) return x;
    if (q == 2) return x * x;
    if (q == 3) return x * x * x;
    if (q == 4) return (x * x) * (x * x);
    if (q == 1.5) return x * std::sqrt(x);
    if (x == 0 || scale.empty()) return real_power(x, q);
    int k;
    double t = std::frexp(x, &k) * 2;
    int i = int((t - 1) * 8);
    double v = value[i] + slope[i] * (t - (1 + i * .125));
    return k > 64 ? real_power(x, q) : v * scale[base + k - 1];
  }
};

// Static geometry. Recompute just the price bounds between separation passes.
template <class M>
struct Tree {
  static constexpr int leaf = 12;
  vector<Item> items;
  vector<Box> boxes;
  M metric;
  Screen<M> screen;
  static constexpr bool general = std::is_same_v<M, Metric<-1, 0>>;
  Tree(const Side& side, M metric = {})
      : boxes(4 * side.size() / leaf + 4), metric(metric), screen(metric, side.size()) {
    items.reserve(side.size());
    for (int j = 0; j < int(side.size()); ++j) items.push_back({side[j].p, 0, j});
    if (!items.empty()) build(1, 0, items.size());
  }
  void build(int t, int l, int r) {
    Box& b = boxes[t];
    for (int k = l; k < r; ++k) {
      Point p = items[k].p;
      b.x0 = min(b.x0, p.x);
      b.x1 = max(b.x1, p.x);
      b.y0 = min(b.y0, p.y);
      b.y1 = max(b.y1, p.y);
    }
    if (r - l <= leaf) return;
    int h = (l + r) / 2;
    bool use_x = b.x1 - b.x0 >= b.y1 - b.y0;
    std::nth_element(items.begin() + l, items.begin() + h, items.begin() + r,
                     [use_x](Item a, Item b) { return use_x ? a.p.x < b.p.x : a.p.y < b.p.y; });
    build(2 * t, l, h);
    build(2 * t + 1, h, r);
  }
  double refresh(const Side& side, int t, int l, int r) {
    double v = -inf;
    if (r - l <= leaf) {
      for (int k = l; k < r; ++k) {
        Item& a = items[k];
        a.v = min(side[a.j].price, metric.diag(a.p));
        v = max(v, a.v);
      }
    } else {
      int h = (l + r) / 2;
      v = max(refresh(side, 2 * t, l, h), refresh(side, 2 * t + 1, h, r));
    }
    return boxes[t].vmax = v;
  }
  double bound(Point p, int t) const {
    const Box& b = boxes[t];
    double dx = max(0., max(b.x0 - p.x, p.x - b.x1));
    double dy = max(0., max(b.y0 - p.y, p.y - b.y1));
    if constexpr (general)
      return screen.bound(max(dx, dy)) - b.vmax;
    else
      return metric.cost(dx, dy) - b.vmax;
  }
  template <class Collector>
  void search(Point p, Collector& result, int t, int l, int r) const {
    if (r - l <= leaf) {
      for (int k = l; k < r; ++k) {
        const Item& a = items[k];
        if constexpr (general) {
          double d = max(diff(p.x, a.p.x), diff(p.y, a.p.y));
          if (screen.bound(d) - a.v >= result.worst()) continue;
        }
        result.offer(a.j, metric.pair(p, a.p) - a.v);
      }
      return;
    }
    int h = (l + r) / 2;
    double left = bound(p, 2 * t), right = bound(p, 2 * t + 1);
    if (left < right) {
      if (left < result.worst()) search(p, result, 2 * t, l, h);
      if (right < result.worst()) search(p, result, 2 * t + 1, h, r);
    } else {
      if (right < result.worst()) search(p, result, 2 * t + 1, h, r);
      if (left < result.worst()) search(p, result, 2 * t, l, h);
    }
  }
};

inline void connect(Side& a, int i, Side& b, int j, double c) {
  if (!(c < a[i].diag + b[j].diag)) return;
  for (Edge e : a[i].adj)
    if (e.j == j) return;
  a[i].adj.push_back({j, c});
  b[j].adj.push_back({i, c});
}

// Median splits give cheap additional candidates even when transport is
// nonlocal. The augmented lists contain projections only for this step.
struct Entry {
  double x, y;
  int i;
};
template <class M>
void partition_pairs(Side& a, Side& b, vector<Entry>& x, vector<Entry>& y, int l, int r, int axis, const M& metric) {
  if (r - l <= 2) {
    for (int k = l; k < r; ++k)
      for (int t = l; t < r; ++t) {
        int i = x[k].i, j = y[t].i;
        if (i >= 0 && j >= 0) connect(a, i, b, j, metric.pair(a[i].p, b[j].p));
      }
    return;
  }
  auto compare = [=](const Entry& a, const Entry& b) {
    auto u = a, v = b;
    switch (axis) {
      case 0:
        return u.x < v.x;
      case 1:
        return u.y < v.y;
      case 2:
        return u.y + u.x < v.y + v.x;
      default:
        return u.y - u.x < v.y - v.x;
    }
  };
  int h = (l + r) / 2;
  for (auto s : {x.data(), y.data()}) std::nth_element(s + l, s + h, s + r, compare);
  partition_pairs<M>(a, b, x, y, l, h, axis ^ 1, metric);
  partition_pairs<M>(a, b, x, y, h, r, axis ^ 1, metric);
}
template <class M>
void seed(Side& a, Side& b, int axis, const M& metric) {
  vector<Entry> x, y;
  x.reserve(a.size() + b.size());
  y.reserve(a.size() + b.size());
  auto insert = [](Side& side, vector<Entry>& pts, vector<Entry>& diag) {
    for (int i = 0; i < int(side.size()); ++i) {
      Point p = side[i].p;
      double t = p.x * .5 + p.y * .5;
      pts.push_back({p.x, p.y, i});
      diag.push_back({t, t, -1});
    }
  };
  insert(a, x, y);
  insert(b, y, x);
  partition_pairs<M>(a, b, x, y, 0, x.size(), axis, metric);
  if (a.size() == b.size()) {
    x.clear();
    y.clear();
    for (int i = 0; i < int(a.size()); ++i) {
      x.push_back({a[i].p.x, a[i].p.y, i});
      y.push_back({b[i].p.x, b[i].p.y, i});
    }
    partition_pairs<M>(a, b, x, y, 0, x.size(), axis, metric);
  }
}

struct Bid_limit {};
struct Bid_budget {
  long long bids = 0, limit = 0;
};
// An unowned vertex can always pay its diagonal cost. With the sign convention
// u+v<=c, a winning bid decreases the opposite price and makes the edge tight.
inline void bid(Side& a, int i, Side& b, double eps, Bid_budget& stats) {
  while (i >= 0) {
    if (++stats.bids > stats.limit) throw Bid_limit{};
    Vertex& x = a[i];
    double best = x.diag, second = x.diag, cost = 0;
    int j = -1;
    for (Edge e : x.adj) {
      double z = e.cost - b[e.j].price;
      if (z < best) {
        second = best;
        best = z;
        j = e.j;
        cost = e.cost;
      } else if (z < second)
        second = z;
    }
    if (best + eps >= x.diag || j < 0) {
      x.mate = -1;
      x.price = x.diag;
      break;
    }
    // Limit overshooting when only one edge has been discovered so far.
    x.price = min(x.diag, min(second + eps, best + 256 * eps));
    x.mate = j;
    b[j].price = cost - x.price;
    std::swap(i, b[j].mate);
  }
}
// Keep the old matching. Only re-bid rows that violate a restricted
// constraint by more than eps. Repair free columns in the reverse auction.
inline void phase(Side& a, Side& b, double eps, Bid_budget& stats) {
  for (int i = 0; i < int(a.size()); ++i) {
    Vertex& x = a[i];
    for (Edge e : x.adj) {
      if (x.price > (e.cost - b[e.j].price) + eps) {
        if (x.mate >= 0) {
          b[x.mate].mate = -1;
          x.mate = -1;
        }
        bid(a, i, b, eps, stats);
        break;
      }
    }
  }
  for (int j = 0; j < int(b.size()); ++j)
    if (b[j].mate < 0 && b[j].price < b[j].diag) bid(b, j, a, eps, stats);
}
// Minimum reduced cost alternating paths, with a terminal for deletions at
// each vertex. No epsilon scaling. This only optimizes the restricted graph.
struct PathSolver {
  struct Node {
    double d = inf;
    int parent = -1;
    bool closed = false;
  };
  struct Arc {
    double d;
    int j;
    bool operator<(const Arc& rhs) const { return d > rhs.d; }
  };
  vector<Arc> heap;
  vector<Node> nodes;
  vector<int> visited, touched;
  explicit PathSolver(int n) : nodes(n) {}
  // Raise the dual of an unmatched root until an alternating path can
  // end at a free vertex or a deletion arc. All edge lengths are slacks.
  void augment(Side& a, int root, Side& b) {
    double end = inf, dist = 0;
    int last = -1, free_j = -1, i = root;
    heap.clear();
    visited.clear();
    touched.clear();
    for (;;) {
      auto& x = a[i];
      double offset = dist - x.price;
      double to_diag = offset + x.diag;
      if (to_diag < end) {
        end = to_diag;
        last = i;
        free_j = -1;
      }
      if (end > dist) {
        for (auto e : x.adj) {
          int j = e.j;
          auto& v = nodes[j];
          if (v.closed) continue;
          double nd = max(dist, offset + (e.cost - b[j].price));
          if (nd >= end || nd >= v.d) continue;
          if (b[j].mate < 0) {
            end = nd;
            last = i;
            free_j = j;
            if (nd == dist) break;
          } else {
            if (v.d == inf) touched.push_back(j);
            v.d = nd;
            v.parent = i;
            heap.push_back({nd, j});
            std::push_heap(heap.begin(), heap.end());
          }
        }
      }
      int j = -1;
      while (!heap.empty() && heap.front().d < end) {
        auto h = heap.front();
        std::pop_heap(heap.begin(), heap.end());
        heap.pop_back();
        if (!nodes[h.j].closed) {
          j = h.j;
          dist = h.d;
          break;
        }
      }
      if (j < 0) break;
      nodes[j].closed = true;
      visited.push_back(j);
      i = b[j].mate;
    }
    if (last < 0 || !std::isfinite(end)) throw std::runtime_error("path range");
    a[root].price += end;
    for (int j : visited) {
      double adjustment = end - nodes[j].d;
      b[j].price -= adjustment;
      a[b[j].mate].price += adjustment;
    }
    for (;;) {
      int old = a[last].mate;
      a[last].mate = free_j;
      if (free_j >= 0) b[free_j].mate = last;
      if (old < 0) break;
      free_j = old;
      last = nodes[old].parent;
    }
    for (int j : touched) nodes[j] = Node{};
  }

  void solve(Side& a, Side& b, bool initial) {
    if (initial) {
      for (auto& col : b) {
        col.price = col.diag;
        for (auto e : col.adj) col.price = min(col.price, e.cost);
      }
    }
    // Clip row potentials after insertion. Release a pair if it ceases
    // to be tight. A free vertex with slack to the diagonal has to augment.
    for (int i = 0; i < int(a.size()); ++i) {
      auto& x = a[i];
      double d = x.diag, old = inf;
      int arg = -1;
      for (auto e : x.adj) {
        double r = e.cost - b[e.j].price;
        if (e.j == x.mate) old = r;
        if (r < d || (r == d && b[e.j].mate < 0 && (arg < 0 || b[arg].mate >= 0))) {
          d = r;
          arg = e.j;
        }
      }
      x.price = d;
      if (x.mate >= 0 && old > d) {
        b[x.mate].mate = -1;
        x.mate = -1;
      }
      if (x.mate < 0 && arg >= 0 && b[arg].mate < 0) {
        x.mate = arg;
        b[arg].mate = i;
      }
    }
    for (int i = 0; i < int(a.size()); ++i)
      if (a[i].mate < 0 && a[i].price < a[i].diag) augment(a, i, b);
    for (int j = 0; j < int(b.size()); ++j)
      if (b[j].mate < 0 && b[j].price < b[j].diag) augment(b, j, a);
  }
};
// Upper bound from the actual assignment, lower bound from a feasible dual.
// Acceptance depends only on this pass. It never uses rounded savings or
// assumes that the sparse graph contains an optimum.
template <class M>
[[gnu::noinline]] double plan_cost(const Side& a, const Side& b, const M& metric) {
  double c = 0;
  for (int i = 0; i < int(a.size()); ++i) {
    auto& x = a[i];
    if (x.mate < 0)
      c += metric.diag(x.p);
    else {
      auto& y = b.at(x.mate);
      if (y.mate != i) throw std::runtime_error("bad pair");
      c += metric.pair(x.p, y.p);
    }
  }
  for (int j = 0; j < int(b.size()); ++j) {
    auto& y = b[j];
    if (y.mate < 0)
      c += metric.diag(y.p);
    else if (a.at(y.mate).mate != j)
      throw std::runtime_error("bad pair");
  }
  return c;
}
template <class M>
[[gnu::noinline]] double lower(const Side& a, const Side& b, Tree<M>& tree, vector<Recent>& winners) {
  const auto& metric = tree.metric;
  tree.refresh(b, 1, 0, b.size());
  long double total = 0;
  for (auto& y : tree.items) total += y.v;
  for (int i = 0; i < int(a.size()); ++i) {
    auto& x = a[i];
    Recent r;
    r.a[0].val = metric.diag(x.p);
    tree.search(x.p, r, 1, 0, b.size());
    winners[i] = r;
    total += r.a[0].val;
  }
  return max(0., double(total));
}

// When corresponding diagrams are close, the individual nearest choices
// may already form a bijection. Zero column prices and the row minima
// are then an optimal dual. Verify the second choice and deletion too.
template <int Q, class M>
bool nearest_plan(const Side& a, const Side& b, Tree<M>& tree, Problem& problem) {
  vector<Neighbor> nearest;
  nearest.reserve(a.size());
  vector<bool> seen(b.size());
  rounding(FE_DOWNWARD);
  tree.metric = tree.metric.certified();
  double lo = 0;
  for (auto& row : a) {
    Neighbors<2> r;
    tree.search(row.p, r, 1, 0, b.size());
    auto [j, cost] = r.a[0];
    double next = min(r.a[1].val, tree.metric.diag(row.p));
    if (j < 0 || seen[j] || cost > next || (nearest.size() < 4 && cost > .25 * next)) return false;
    seen[j] = true;
    nearest.push_back({j, next});
    lo += cost;
  }
  rounding(FE_UPWARD);
  auto upper = tree.metric.certified();
  double hi = 0;
  for (int i = 0; i < int(a.size()); ++i) {
    auto [j, next] = nearest[i];
    double cost = upper.pair(a[i].p, b[j].p);
    if (cost > next) return false;
    hi += cost;
  }
  if (!problem.accept<Q>({lo, hi})) return false;
  if (problem.matching)
    for (int i = 0; i < int(a.size()); ++i) problem.pair(a[i].p.index, b[nearest[i].j].p.index);
  return true;
}

// Group nearby queries and adjacency lists for cache locality.
// The order within each small block has no geometric significance.
inline void spatial_order(Diagram::iterator begin, Diagram::iterator end, bool axis = false) {
  if (end - begin <= 16) return;
  auto mid = begin + (end - begin) / 2;
  std::nth_element(begin, mid, end, [axis](const Point& a, const Point& b) { return axis ? a.y < b.y : a.x < b.x; });
  spatial_order(begin, mid, !axis);
  spatial_order(mid, end, !axis);
}

template <int P, int Q>
bool sparse(Diagram& x, Diagram& y, Problem& problem, Wasserstein_method& method, Metric<P, Q> metric) {
  using M = Metric<P, Q>;
  const int n = x.size(), m = y.size();
  if (min(n, m) >= 2048) {
    spatial_order(x.begin(), x.end());
    spatial_order(y.begin(), y.end());
  }
  Side a, b;
  a.reserve(n);
  b.reserve(m);
  for (auto p : x) {
    double d = metric.diag(p);
    a.emplace_back(p, d, d);
  }
  for (auto p : y) b.emplace_back(p, metric.diag(p), 0.);

  Tree<M> tree(b, metric);
  if (n == m && n >= 64 && (method == Wasserstein_method::automatic || method == Wasserstein_method::optimal)) {
    if (nearest_plan<Q>(a, b, tree, problem)) return true;
    rounding(FE_TONEAREST);
    tree.metric = metric;
  }
  vector<Recent> winners(n);
  double sum = 0;
  vector<bool> seen(m);
  int unique = 0;
  long long density = 0;
  for (int i = 0; i < n; ++i) {
    Neighbors<6> r;
    tree.search(a[i].p, r, 1, 0, m);
    sum += min(a[i].diag, r.a[0].val);
    int j = r.a[0].j;
    if (j >= 0 && r.a[0].val < a[i].diag && !seen[j]) {
      ++unique;
      seen[j] = true;
    }
    for (auto e : r.a)
      if (e.j >= 0) connect(a, i, b, e.j, e.val);
  }
  for (auto& col : b) {
    density += col.adj.size();
    double best = col.diag;
    for (Edge e : col.adj) best = min(best, e.cost);
    sum += best;
  }
  // Zero nearest-neighbor cost need not mean equal multiplicities.
  if (n && m && sum == 0) {
    for (auto& row : a) sum += row.diag;
    for (auto& col : b) sum += col.diag;
    sum *= .0625;
  }
  // Most rows may already have useful, distinct nearest neighbors.
  // Also avoid median cuts on sparse or highly unbalanced instances.
  bool seed_now = 100LL * unique < 98LL * max(n, m) && density >= 3LL * n && max(n, m) <= 2 * min(n, m);
  if (seed_now) {
    seed<M>(a, b, 0, metric);
    seed<M>(a, b, 2, metric);
  }

  // On sparse instances shortest paths often finish in just one pass.
  bool optimal = method == Wasserstein_method::optimal;
  bool use_paths =
      optimal || method == Wasserstein_method::paths || (method == Wasserstein_method::automatic && density < 2LL * n);
  method = use_paths ? Wasserstein_method::paths : Wasserstein_method::auction;
  PathSolver path(use_paths ? max(n, m) : 0);
  Bid_budget stats{0, 10000LL * (n + m + 1)};
  double eps = sum / (n + m);
  // In dense balanced problems a few auction passes cheaply move
  // prices close to their final values before any shortest paths.
  bool warming = optimal && seed_now && n >= 512 && density >= 5LL * n;
  for (int step = 0; step < 100; ++step) {
    if (use_paths && !warming) {
      path.solve(a, b, step == 0);
    } else {
      try {
        if (!(eps > 0 && std::isfinite(eps))) throw Bid_limit{};
        phase(a, b, eps, stats);
      } catch (const Bid_limit&) {
        if (!warming) return false;
        // A bid may have been interrupted. Reset to an empty plan.
        for (auto& row : a) row.mate = -1;
        for (auto& col : b) col.mate = -1;
        warming = false;
        path.solve(a, b, true);
      }
    }
    for (auto& col : b)
      if (!std::isfinite(col.price)) return false;
    double lo, hi;
    auto certify = [&]() {
      rounding(FE_UPWARD);
      hi = plan_cost(a, b, metric.certified());
      rounding(FE_DOWNWARD);
      tree.metric = metric.certified();
      lo = lower<M>(a, b, tree, winners);
      rounding(FE_TONEAREST);
    };
    bool checked = true;
    if constexpr (Q == 0) {
      // Untrusted libm costs suffice for proposing new edges. Repeat
      // both passes with directed arithmetic before accepting a result.
      tree.metric = metric;
      hi = plan_cost(a, b, metric);
      lo = lower<M>(a, b, tree, winners);
      double target = optimal ? 1.e-10 : 1.01 * metric.q * problem.delta;
      checked = !warming && hi - lo <= target * hi;
    }
    if (checked) certify();
    bool ready = checked && !warming && (optimal ? hi - lo <= 1.e-10 * hi : problem.accept<Q>({lo, hi}));
    if (!ready) {
      bool changed = false;
      for (int i = 0; i < n; ++i) {
        auto& list = winners[i].a;
        int j = list[0].j;
        if (j < 0) continue;
        auto count = a[i].adj.size();
        connect(a, i, b, j, metric.pair(a[i].p, b[j].p));
        if (a[i].adj.size() == count) continue;
        changed = true;
        for (int k = 1; k < 4; ++k) {
          int t = list[k].j;
          if (t >= 0) connect(a, i, b, t, metric.pair(a[i].p, b[t].p));
        }
      }
      if (warming) {
        warming = step < 9 && hi - lo > (problem.order == 1 ? .06 : .02) * hi;
      } else if (use_paths && !changed) {
        if (!checked) certify();
        ready = optimal || problem.accept<Q>({lo, hi});
        if (!ready) return false;
      }
    }
    if (ready) {
      if (optimal) {
        for (int attempt = 0; lo != hi; ++attempt) {
          Proof proof;
          if constexpr (Q == 0)
            proof = prove_general(a, b, tree, winners, hi, lo);
          else
            proof = prove_optimal<P, Q>(a, b, tree, winners, hi, lo);
          if (proof == Proof::optimal) break;
          if (proof == Proof::undecided || attempt >= 16)
            throw std::runtime_error("Could not prove Wasserstein matching optimality");
          // A cycle changed the primal plan. The same dual remains feasible.
          rounding(FE_UPWARD);
          hi = plan_cost(a, b, metric.certified());
        }
        // Now both bounds can use the same plan.
        rounding(FE_DOWNWARD);
        if (!problem.accept<Q>({plan_cost(a, b, metric.certified()), hi})) return false;
      }
      if (problem.matching) {
        for (auto& row : a) problem.pair(row.p.index, row.mate < 0 ? -1 : b[row.mate].p.index);
        for (auto& col : b)
          if (col.mate < 0) problem.pair(-1, col.p.index);
      }
      return true;
    }
    // The full check alone controls termination. Epsilon guides bidding.
    eps = min(max(eps / 5, (hi - lo) / (5. * (n + m))), hi / (n + m));
  }
  return false;
}

}  // namespace Gudhi::persistence_diagram::wasserstein_detail
/// \endcond

#endif  // GUDHI_WASSERSTEIN_SPARSE_H_
