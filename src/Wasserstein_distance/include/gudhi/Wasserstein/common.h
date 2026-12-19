/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 */

#ifndef GUDHI_WASSERSTEIN_COMMON_H_
#define GUDHI_WASSERSTEIN_COMMON_H_

#include <gudhi/Wasserstein/optimal.h>

/// \cond
namespace Gudhi::persistence_diagram::wasserstein_detail {

struct Endpoint {
  double t;
  int index;
};
using Line = vector<Endpoint>;

inline void sort_line(Line& x) {
  auto decreasing = [](Endpoint a, Endpoint b) { return a.t > b.t; };
  if (std::is_sorted(x.begin(), x.end(), decreasing)) return;
  // Persistence intervals may already be in filtration order.
  if (std::is_sorted(x.rbegin(), x.rend(), decreasing))
    std::reverse(x.begin(), x.end());
  else
    std::sort(x.begin(), x.end(), decreasing);
}

// With ground norm 1, deletion costs exactly as much as pairing with
// a zero-length interval. An optimum pairs every point on the smaller side
// and uncrossing leaves the sorted matching, including any padding.
template <int Q>
[[gnu::noinline]] double rank_cost(const Line& x, const Line& y, double birth, double order) {
  double total = 0;
  for (std::size_t i = 0; i < max(x.size(), y.size()); ++i) {
    double a = i < x.size() ? x[i].t : birth;
    double b = i < y.size() ? y[i].t : birth;
    total += Q == 0 ? real_power(diff(a, b), order) : power<Q>(diff(a, b));
  }
  return total;
}

template <int Q>
bool by_rank(const Line& x, const Line& y, double birth, Problem& problem) {
  rounding(FE_DOWNWARD);
  double lo = rank_cost<Q>(x, y, birth, problem.order);
  rounding(FE_UPWARD);
  double hi = rank_cost<Q>(x, y, birth, problem.order);
  if (!problem.accept<Q>({lo, hi})) return false;
  if (problem.matching)
    for (std::size_t i = 0; i < max(x.size(), y.size()); ++i)
      problem.pair(i < x.size() ? x[i].index : -1, i < y.size() ? y[i].index : -1);
  return true;
}

// Order one. Merge deaths in increasing order and let S be the signed
// prefix count (+1 for X, -1 for Y). Group events by the integer level
// crossed by S. Signs alternate on each level. It suffices to delete an
// event or pair it with the preceding crossing of its own level.
//
// Indeed, any matching has a signed prefix count D of deletions. The
// transport across a gap of length h costs at least h*|S-D|. Split this
// lower bound and each change of D into unit levels. On one level, a
// mismatch between S and D starts and ends at crossings. Two crossings
// of S pay for pairing those consecutive events. A crossing of S and a
// crossing of D pay at least the deletion cost at S, since that cost is
// 1-Lipschitz. Simultaneous crossings pay for deletion directly. These
// choices give a feasible matching, so the sum of the level optima is tight.
struct Crossing {
  Endpoint point;
  int previous;
  bool right, paired;
  double lo, neg_hi;
};

// Coordinates in the same power-of-two unit, including the origin.
inline int line_unit(const Line& x, const Line& y, double birth) {
  int least = birth == 0 ? 1024 : std::ilogb(std::abs(birth));
  for (auto line : {&x, &y})
    for (auto v : *line)
      if (v.t != 0) least = min(least, std::ilogb(std::abs(v.t)));
  return least - 53;
}

// Only ambiguous comparisons need exact arithmetic. On each chain keep
// the last increment of twice the prefix optimum, in units of one tick.
// It is a + k*b with k = 1 (infinity) or sqrt(2) (Euclidean). The next
// increment is min(k*h, 2*gap - a - k*b). Since |b| <= previous height,
// h+b >= 0 and a single comparison of squares suffices.
template <int P>
bool exact_crossings(vector<Crossing>& events, const vector<int>& last, double birth, int unit, double k0, double k1) {
  Integer origin = ticks(birth, unit);
  vector<int> chain;
  for (int id : last) {
    if (id < 0 || events[id].previous < 0) continue;
    chain.clear();
    for (; id >= 0; id = events[id].previous) chain.push_back(id);
    Integer a = 0, prev = ticks(events[chain.back()].point.t, unit) - origin, b = prev;
    chain.pop_back();
    while (!chain.empty()) {
      auto& e = events[chain.back()];
      chain.pop_back();
      Integer h = ticks(e.point.t, unit) - origin;
      Integer d = 2 * (h - prev) - a, r = h + b;
      if constexpr (P == 2)
        e.paired = d <= 0 || d * d <= 2 * (r * r);
      else if constexpr (P == 0)
        e.paired = d <= r;
      else {
        // Compare d with 2*k*r using exact integer ticks for the two
        // endpoints of the interval enclosing the deletion factor k.
        e.paired = (d << 52) <= ticks(k0, -53) * r;
        if (!e.paired && (d << 52) <= ticks(k1, -53) * r) return false;
      }
      if (e.paired) {
        a = std::move(d);
        b = -b;
      } else {
        a = 0;
        b = h;
      }
      prev = std::move(h);
    }
  }
  return true;
}

template <int P>
bool path_flow(const Line& x, const Line& y, double birth, Problem& problem, bool optimal) {
  bool certain = true;
  vector<Crossing> events;
  events.reserve(x.size() + y.size());
  vector<int> last(x.size() + y.size(), -1);
  int level = y.size();  // Offset so that even a prefix entirely in Y fits.
  auto i = x.size(), j = y.size();
  // Bracket 1/sqrt(2) for the Euclidean deletion distance. Negative
  // upper bounds let us round all operations in the same direction.
  double k0 = P == 0 ? .5 : 0x1.6a09e667f3bccp-1;
  double k1 = P == 0 ? .5 : 0x1.6a09e667f3bcdp-1;
  if constexpr (P == -1) {
    rounding(FE_UPWARD);
    k1 = Metric<-1, 0>(problem.ground, 1, true).diagonal;
    rounding(FE_DOWNWARD);
    k0 = Metric<-1, 0>(problem.ground, 1, true).diagonal;
  }
  rounding(FE_DOWNWARD);
  while (i || j) {
    bool right = !i || (j && y[j - 1].t < x[i - 1].t);
    auto point = right ? y[--j] : x[--i];
    int slot = right ? --level : level++;
    int prev = last[slot];
    double lo = (point.t - birth) * k0, neg_hi = (birth - point.t) * k1;
    bool paired = false;
    if (prev >= 0) {
      const auto& p = events[prev];
      int before = p.previous;
      double l = (before < 0 ? 0 : events[before].lo) + (point.t - p.point.t);
      double u = (before < 0 ? 0 : events[before].neg_hi) + (p.point.t - point.t);
      lo += p.lo;
      neg_hi += p.neg_hi;
      paired = u >= neg_hi;
      if (optimal && (paired ? -u > lo : -neg_hi > l)) certain = false;
      lo = min(lo, l);
      neg_hi = max(neg_hi, u);
    }
    last[slot] = events.size();
    events.push_back({point, prev, right, paired, lo, neg_hi});
  }
  double lo = 0, neg_hi = 0;
  for (int id : last)
    if (id >= 0) {
      lo += events[id].lo;
      neg_hi += events[id].neg_hi;
    }
  if (!problem.accept<1>({lo, -neg_hi})) return false;
  if (!certain && !exact_crossings<P>(events, last, birth, line_unit(x, y, birth), k0, k1)) return false;
  if (problem.matching)
    for (int id : last)
      while (id >= 0) {
        auto& e = events[id];
        int v = e.point.index, w = e.paired ? events[e.previous].point.index : -1;
        problem.pair(e.right ? w : v, e.right ? v : w);
        id = e.paired ? events[e.previous].previous : e.previous;
      }
  return true;
}

// For i>j any prefix path to (i,j) has already deleted at least i-j
// points of X. The cheapest possible deletions cost sum(A[j:i]) where
// A is the decreasing list of squared deletion costs. Find the first j
// that might be affordable by advancing a single pointer across all i.
// Apply the same reasoning to Y and the two remaining suffixes.
struct Band {
  vector<double> cost, prefix;
  vector<int> first;
  int tail = 0;

  // Called with upward rounding to bound the rank plan and prefix costs.
  Band(const Line& line, double birth, double k) : cost(line.size()), prefix(line.size() + 1), first(line.size() + 1) {
    for (std::size_t i = 0; i < line.size(); ++i) {
      double h = line[i].t - birth;
      cost[i] = h * (h * k);
      prefix[i + 1] = prefix[i] + cost[i];
    }
  }

  // Called with downward rounding. Only exclude a state if a lower
  // bound on its unavoidable deletions exceeds a feasible upper bound.
  [[gnu::noinline]] void narrow(const Line& line, double birth, double k, double cap) {
    double sum = 0;
    int j = 0;
    for (int i = 1; i <= int(line.size()); ++i) {
      double h = line[i - 1].t - birth;
      cost[i - 1] = h * (h * k);
      sum += cost[i - 1];
      while (j < i && sum - prefix[j] > cap) ++j;
      first[i] = j;
    }
    sum = 0;
    for (auto it = cost.rbegin(); it != cost.rend(); ++it) {
      sum += *it;
      if (sum > cap) break;
      ++tail;
    }
  }
};

struct Row {
  int first, last;
  std::size_t start;
};

// The same recurrence and dual check run on doubles first, with an
// integer retry for ambiguous decisions. Both use decreasing endpoints.
struct Rounded_squares {
  using Value = double;
  const Line &x, &y;
  double birth, k;
  double unreachable = inf;

  double deletion(double t) const {
    double h = t - birth;
    return h * (h * k);
  }
  double pair(double a, double b) const { return power<2>(diff(a, b)); }

  // With downward rounding this is a lower bound on -(a-b)^2.
  double negative(double a, double b) const {
    double t = min(a, b) - max(a, b);
    return t * -t;
  }
  double neg_deletion(double t) const { return k * negative(t, birth); }

  // Minimize (x-y)^2 - k*(y-birth)^2 over deleted y. The two
  // neighbors of the continuous minimizer suffice. When rounding
  // obscures the bracket, use the continuous minimum as a lower bound.
  double cap(const vector<double>& deleted, std::size_t& pos, double t, bool pairs_only = false) const {
    double h = t - birth, top = -(birth - t);
    double best = pairs_only ? inf : deletion(t);
    auto edge = [&](double u) { return pair(t, u) + neg_deletion(u); };
    while (pos < deleted.size() && (1 - k) * (deleted[pos] - birth) > top) ++pos;
    if (pos) best = min(best, edge(deleted[pos - 1]));
    if (pos < deleted.size()) {
      double u = deleted[pos];
      if (-((1 - k) * (birth - u)) > h) return ((-top * k) * top) / (1 - k);
      best = min(best, edge(u));
    }
    return best;
  }
};

// Work in integer lifetimes. Multiply all squared costs by 1/k.
// A path of n+m moves costs at most (n+m)*factor*max_height^2.
struct Integer_squares {
  using Value = Integer;
  struct Height {
    Integer t;
  };
  vector<Height> x, y;
  int factor;
  Integer unreachable;

  explicit Integer_squares(const Rounded_squares& c) : factor(c.k == .5 ? 2 : 4) {
    int unit = line_unit(c.x, c.y, c.birth);
    auto origin = ticks(c.birth, unit);
    auto convert = [&](const Line& line, vector<Height>& out) {
      out.reserve(line.size());
      for (auto v : line) out.push_back({ticks(v.t, unit) - origin});
    };
    convert(c.x, x);
    convert(c.y, y);
    const auto& h = max(x.front().t, y.front().t);
    unreachable = h * h * factor * (x.size() + y.size()) + 1;
  }
  Integer deletion(const Integer& t) const { return t * t; }
  Integer pair(const Integer& a, const Integer& b) const {
    Integer d = a - b;
    return d * d * factor;
  }
  Integer negative(const Integer& a, const Integer& b) const { return -pair(a, b); }
  Integer neg_deletion(const Integer& t) const { return -deletion(t); }
  Integer cap(const vector<Integer>& deleted, std::size_t& pos, const Integer& t, bool pairs_only = false) const {
    Integer best = pairs_only ? unreachable : deletion(t);
    auto edge = [&](const Integer& u) {
      Integer cost = pair(t, u) - deletion(u);
      if (cost < best) best = std::move(cost);
    };
    while (pos < deleted.size() && (factor - 1) * deleted[pos] > factor * t) ++pos;
    if (pos) edge(deleted[pos - 1]);
    if (pos < deleted.size()) edge(deleted[pos]);
    return best;
  }
};

// Sorted real pairs are optimal by the Monge inequality. Each cell has
// just three predecessors (two possible deletions or a real pair).
// The retained row endpoints never decrease, so a single row suffices.
template <bool Trace, bool Normalize = false, class Costs>
[[gnu::noinline]] typename Costs::Value prefix_cost(const Costs& c, const vector<Row>& rows,
                                                    vector<unsigned char>& trace) {
  using T = typename Costs::Value;
  int n = c.x.size(), m = c.y.size();
  vector<T> row(m + 1, c.unreachable), cost(m);
  for (int j = 0; j < m; ++j) cost[j] = c.deletion(c.y[j].t);
  int start = 0;
  for (int i = 0; i <= n; ++i) {
    auto [lo, hi, offset] = rows[i];
    double least = inf;
    T prev = lo > start ? row[lo - 1] : c.unreachable;
    start = lo;
    T left = c.unreachable;
    T dx2 = i ? c.deletion(c.x[i - 1].t) : T(0);
    for (int j = lo; j <= hi; ++j) {
      T cur = std::move(row[j]);
      unsigned char move = 0;
      T next = cur + dx2;
      if (j == 0) {
        if (i == 0) next = 0;
      } else {
        T across = left + cost[j - 1];
        if (across < next) {
          next = across;
          move = 1;
        }
        if (i) {
          T paired = prev + c.pair(c.x[i - 1].t, c.y[j - 1].t);
          if (paired < next) {
            next = paired;
            move = 2;
          }
        }
      }
      if constexpr (Trace) trace[offset + (j - lo)] = move;
      if constexpr (Normalize) least = min(least, next);
      prev = std::move(cur);
      row[j] = left = std::move(next);
    }
    // Every continuation crosses the current row. A common shift of
    // its entries preserves comparisons and removes large past costs.
    // The shifted total is only for traceback, never a distance bound.
    if constexpr (Normalize)
      if (least > 0 && least < inf)
        for (int j = lo; j <= hi; ++j) row[j] -= least;
  }
  return row[m];
}

// An ordered matching is a path through the prefix table. In row i, the
// horizontal run deletes Y[first:last]. Compared with the previous row,
// reaching 'first' consumes one X and either zero or one Y.
inline Line coarsen(const Line& line) {
  Line a;
  a.reserve((line.size() + 1) / 2);
  for (std::size_t i = 0; i < line.size(); i += 2)
    a.push_back({i + 1 == line.size() ? line[i].t : line[i].t * .5 + line[i + 1].t * .5, 0});
  return a;
}

inline constexpr std::size_t trace_limit = 64000000;

inline std::size_t widen(int n, int m, int radius, const vector<Row>& path, vector<Row>& rows) {
  rows.resize(n + 1);
  std::size_t count = 0;
  for (int i = 0; i <= n; ++i) {
    int l = max(0, 2 * path[max(0, i - radius) / 2].first - radius);
    int r = min(m, 2 * path[(min(n, i + radius) + 1) / 2].last + radius);
    rows[i] = {l, r, count};
    count += r - l + 1;
    if (count > trace_limit) break;
  }
  return count;
}

inline void traceback(vector<Row>& rows, const vector<unsigned char>& trace, int m) {
  int n = int(rows.size()) - 1;
  int j = m;
  for (int i = n; i >= 0; --i) {
    auto r = rows[i];
    int end = j;
    auto move = [&]() { return trace[r.start + (j - r.first)]; };
    while (move() == 1) --j;
    rows[i] = {j, end, 0};
    if (move() == 2) --j;
  }
}

// Guess a path on half-size inputs. Double its row and column indices,
// widen by 'radius' in both directions and solve inside that corridor.
// The guess has no effect on the validity of the eventual certificate.
// Return an upper bound and overwrite the corridor by the chosen path.
// Save the top-level corridor only for a possible exact retry.
inline double refine(const Line& x, const Line& y, double birth, double k, int radius, vector<Row>& rows,
                     vector<Row>* corridor = nullptr) {
  int n = x.size(), m = y.size();
  std::size_t count = 0;
  if (min(n, m) <= 2 * radius) {
    if (std::size_t(n + 1) > trace_limit / std::size_t(m + 1)) return inf;
    rows.resize(n + 1);
    for (auto& row : rows) {
      row = {0, m, count};
      count += m + 1;
    }
  } else {
    vector<Row> path;
    if (!std::isfinite(refine(coarsen(x), coarsen(y), birth, k, radius, path))) return inf;
    count = widen(n, m, radius, path, rows);
    if (count > trace_limit) return inf;
  }
  if (corridor) *corridor = rows;
  vector<unsigned char> trace(count);
  double cost = prefix_cost<true>(Rounded_squares{x, y, birth, k}, rows, trace);
  if (!std::isfinite(cost)) return inf;
  traceback(rows, trace, m);
  return cost;
}

// Linear-time dual bound for *any* sorted partial matching. Number the
// real pairs in order and first seek tight prices u_i + v_i = c_ii.
// A deleted Y fixes an upper bound on each u_i. Also impose
//   u_i <= u_j + c_ij - c_jj
// for neighboring pairs j. Monge implies the inequalities for all pairs
// by telescoping. Adjacent two-cycles have nonnegative length, so forward
// and backward relaxation suffice. Finally lower each v_i as needed to
// respect deletions. The contribution of a real pair then becomes
// min(c_ii, u_i + cap_i). This expression is monotone, so we only need
// lower bounds on the exact relaxed u_i, even in floating point.
//
// Strict mode checks each contribution for tightness instead of comparing
// two long rounded sums. Return -1 if a constraint could be violated.
template <bool Strict, class Costs>
[[gnu::noinline]] typename Costs::Value ordered_dual(const Costs& c, const vector<Row>& rows) {
  using T = typename Costs::Value;
  struct Pair {
    T a, b, u, neg;
  };
  vector<Pair> matched;
  vector<T> dx, dy;
  matched.reserve(min(c.x.size(), c.y.size()));
  T lo = 0;
  for (int i = 0; i < int(rows.size()); ++i) {
    if (i) {
      const auto& a = c.x[i - 1].t;
      int j = rows[i - 1].last;
      if (rows[i].first == j) {
        lo += c.deletion(a);
        dx.push_back(a);
      } else {
        const auto& b = c.y[j].t;
        matched.push_back({a, b, 0, c.negative(a, b)});
      }
    }
    for (int j = rows[i].first; j < rows[i].last; ++j) dy.push_back(c.y[j].t);
  }
  std::size_t pos = 0;
  auto relax = [&](Pair& p, const Pair& q) {
    T next = q.u + (c.pair(p.a, q.b) + q.neg);
    if (next < p.u) p.u = std::move(next);
  };
  for (int i = 0; i < int(matched.size()); ++i) {
    matched[i].u = c.cap(dy, pos, matched[i].a);
    if (i) relax(matched[i], matched[i - 1]);
  }
  for (int i = int(matched.size()) - 2; i >= 0; --i) relax(matched[i], matched[i + 1]);
  pos = 0;
  for (const auto& p : matched) {
    T allowed = p.u + c.cap(dx, pos, p.b);
    if constexpr (Strict) {
      if (allowed < -p.neg) return -1;
    }
    lo += min(c.pair(p.a, p.b), allowed);
  }
  pos = 0;
  for (const auto& b : dy) {
    if constexpr (Strict) {
      if (c.cap(dx, pos, b, true) < -c.neg_deletion(b)) return -1;
      lo += c.deletion(b);
    } else {
      lo += c.cap(dx, pos, b);
    }
  }
  return lo;
}

// Recompute the finest level in the same corridor with normalized
// rows or exact arithmetic. Only the full pruned band is guaranteed
// to contain an optimum without an additional dual check.
template <bool Normalize = false, class Costs>
inline void retrace(const Costs& c, vector<Row>& rows) {
  const Row& end = rows.back();
  vector<unsigned char> trace(end.start + end.last - end.first + 1);
  prefix_cost<true, Normalize>(c, rows, trace);
  traceback(rows, trace, c.y.size());
}

template <class C>
inline void emit_path(const C& c, const vector<Row>& rows, bool swap, Problem& problem) {
  auto pair = [&](int i, int j) { problem.pair(swap ? j : i, swap ? i : j); };
  for (int i = 0; i < int(rows.size()); ++i) {
    if (i) {
      int j = rows[i - 1].last;
      pair(c.x[i - 1].index, rows[i].first == j ? -1 : c.y[j].index);
    }
    for (int j = rows[i].first; j < rows[i].last; ++j) pair(-1, c.y[j].index);
  }
}

inline bool multiscale(const Rounded_squares& c, bool swap, Problem& problem, bool optimal) {
  for (int radius : {1, 4, 16, 64}) {
    if (2 * radius >= int(c.y.size())) break;
    vector<Row> rows, corridor;
    rounding(FE_UPWARD);
    double hi = refine(c.x, c.y, c.birth, c.k, radius, rows, optimal ? &corridor : nullptr);
    if (!std::isfinite(hi)) break;
    rounding(FE_DOWNWARD);
    double lo = optimal ? ordered_dual<true>(c, rows) : ordered_dual<false>(c, rows);
    if (optimal && lo < 0) {
      // A large initial deletion can swamp subsequent decisions in
      // the prefix sums. Try a more accurate proposal before big integers.
      // Only the dual check on the original endpoints certifies it.
      rows = corridor;
      rounding(FE_TONEAREST);
      retrace<true>(c, rows);
      rounding(FE_DOWNWARD);
      lo = ordered_dual<true>(c, rows);
      if (lo < 0) {
        Integer_squares precise(c);
        if (ordered_dual<true>(precise, rows) < 0) {
          retrace(precise, corridor);
          if (ordered_dual<true>(precise, corridor) < 0) continue;
          rows.swap(corridor);
        }
        // The old feasible upper bound still applies. Restrict to the
        // proven path to obtain a lower bound with directed rounding.
        vector<unsigned char> unused;
        lo = prefix_cost<false>(c, rows, unused);
      }
    }
    if (!problem.accept<2>({lo, hi})) continue;
    if (problem.matching) emit_path(c, rows, swap, problem);
    return true;
  }
  return false;
}

template <int P>
bool squared(Line& x, Line& y, double birth, Problem& problem, bool optimal) {
  bool swap = x.size() < y.size();
  if (swap) x.swap(y);
  int n = x.size(), m = y.size();
  constexpr double k = P == 0 ? .25 : .5;
  Rounded_squares c{x, y, birth, k};
  if ((m >= 24 || optimal) && multiscale(c, swap, problem, optimal)) return true;
  // Small problems and inconclusive dual checks use the exact recurrence.
  rounding(FE_UPWARD);
  Band a(x, birth, k), b(y, birth, k);
  double cap = 0;
  for (int i = 0; i < n; ++i) {
    if (i >= m)
      cap += a.cost[i];
    else
      cap += min(power<2>(diff(x[i].t, y[i].t)), a.cost[i] + b.cost[i]);
  }
  rounding(FE_DOWNWARD);
  a.narrow(x, birth, k, cap);
  b.narrow(y, birth, k, cap);
  int stop = -1;
  vector<Row> rows(n + 1);
  std::size_t count = 0;
  for (int i = 0; i <= n; ++i) {
    int lo = max(a.first[i], m - n + i - b.tail);
    int hi = min(m, m - n + i + a.tail);
    while (stop < hi && b.first[stop + 1] <= i) ++stop;
    rows[i] = {lo, stop, count};
    count += stop - lo + 1;
    // Keep traceback storage bounded. A general solver can take over.
    if ((problem.matching || optimal) && count > trace_limit) {
      rounding(FE_TONEAREST);
      return false;
    }
  }
  vector<unsigned char> trace;
  double lo = prefix_cost<false>(c, rows, trace);
  rounding(FE_UPWARD);
  if (problem.matching && !optimal) trace.resize(count);
  double hi = problem.matching && !optimal ? prefix_cost<true>(c, rows, trace) : prefix_cost<false>(c, rows, trace);
  if (!problem.accept<2>({lo, hi})) return false;
  if (optimal)
    retrace(Integer_squares(c), rows);
  else if (problem.matching)
    traceback(rows, trace, m);
  if (problem.matching) emit_path(c, rows, swap, problem);
  return true;
}

// The Monge dual applies to every convex power. Let d be the distance
// to the diagonal per unit lifetime. For h,u >= 0 the function
// |h-u|^q - (d*u)^q decreases up to u = h/(1-d^(q/(q-1))) and then
// increases. Enclose that breakpoint once, independently of h.
struct Real_costs {
  using Value = double;
  const Line &x, &y;
  double birth, q, d_lo, d_hi, slope_lo, slope_hi;
  double unreachable = inf;

  double pair(double a, double b) const { return real_power(diff(a, b), q); }
  double deletion(double t) const { return real_power((t - birth) * d_lo, q); }

  // Called by ordered_dual in downward mode.
  [[gnu::noinline]] double negative(double a, double b) const {
    rounding(FE_UPWARD);
    double v = pair(a, b);
    rounding(FE_DOWNWARD);
    return -v;
  }
  [[gnu::noinline]] double neg_deletion(double t) const {
    rounding(FE_UPWARD);
    double v = real_power((t - birth) * d_hi, q);
    rounding(FE_DOWNWARD);
    return -v;
  }
  double cap(const vector<double>& deleted, std::size_t& pos, double t, bool pairs_only = false) const {
    double h = t - birth, top = -(birth - t);
    double best = pairs_only ? inf : deletion(t);
    auto edge = [&](double u) { return pair(t, u) + neg_deletion(u); };
    while (pos < deleted.size() && slope_lo * (deleted[pos] - birth) > top) ++pos;
    if (pos) best = min(best, edge(deleted[pos - 1]));
    // Include both bracketing neighbors and all ambiguous positions.
    // If too many are ambiguous, abandon this certificate.
    for (std::size_t j = pos; j < deleted.size(); ++j) {
      if (j - pos >= 8) return -inf;
      double u = deleted[j];
      best = min(best, edge(u));
      if (-(slope_hi * (birth - u)) <= h) break;
    }
    return best;
  }
};

// Generate a corridor using the cheap squared problem, then optimize
// with the requested powers on the original endpoints. The certificate
// uses all points and is independent of the surrogate and the corridor.
inline bool ordered_real(Line& x, Line& y, double birth, Problem& problem, bool optimal) {
  if (problem.order == 1) return path_flow<-1>(x, y, birth, problem, optimal);
  bool swap = x.size() < y.size();
  if (swap) x.swap(y);
  double q = problem.order;
  rounding(FE_DOWNWARD);
  double d_lo = Metric<-1, 0>(problem.ground, q, true).diagonal;
  double denom_lo = q - 1, denom_hi = -(1 - q);
  double exp_lo = 1 + inverse(denom_hi);
  rounding(FE_UPWARD);
  double d_hi = min(1., Metric<-1, 0>(problem.ground, q, true).diagonal);
  double exp_hi = 1 + inverse(denom_lo);
  double power_hi = real_power(d_hi, exp_lo);
  rounding(FE_DOWNWARD);
  double slope_lo = 1 - power_hi, slope_hi = -(real_power(d_lo, exp_hi) - 1);
  Real_costs c{x, y, birth, q, d_lo, d_hi, slope_lo, slope_hi};
  Real_costs upper = c;
  upper.d_lo = d_hi;
  for (int radius : {1, 4, 16, 64}) {
    vector<Row> rows, corridor;
    rounding(FE_UPWARD);
    if (!std::isfinite(refine(x, y, birth, .5, radius, rows, &corridor))) break;
    const auto& end = corridor.back();
    vector<unsigned char> trace(end.start + end.last - end.first + 1);
    double hi = prefix_cost<true>(upper, corridor, trace);
    if (!std::isfinite(hi)) break;
    traceback(corridor, trace, y.size());
    rounding(FE_DOWNWARD);
    double lo = optimal ? ordered_dual<true>(c, corridor) : ordered_dual<false>(c, corridor);
    if ((!optimal || lo >= 0) && lo > -inf && problem.accept<0>({lo, hi})) {
      if (problem.matching) emit_path(c, corridor, swap, problem);
      return true;
    }
    if (2 * radius >= int(y.size())) break;
  }
  rounding(FE_TONEAREST);
  return false;
}

template <int P, int Q>
bool common(const Diagram& a, const Diagram& b, Problem& problem, bool optimal) {
  auto p = a.front();
  auto same = [&](bool birth) {
    auto test = [&](Point v) { return birth ? v.x == p.x : v.y == p.y; };
    return std::all_of(a.begin(), a.end(), test) && std::all_of(b.begin(), b.end(), test);
  };
  bool birth = same(true);
  if (!birth && !same(false)) return false;
  // Reflection (birth, death) -> (-death, -birth) preserves the distance.
  auto line = [birth](const Diagram& d) {
    Line r;
    r.reserve(d.size());
    for (auto v : d) r.push_back({birth ? v.y : -v.x, v.index});
    sort_line(r);
    return r;
  };
  Line x = line(a), y = line(b);
  double origin = birth ? p.x : -p.y;
  if constexpr (P == 1)
    return by_rank<Q>(x, y, origin, problem);
  else if constexpr (Q == 0)
    return ordered_real(x, y, origin, problem, optimal);
  else if constexpr (Q == 1)
    return path_flow<P>(x, y, origin, problem, optimal);
  else
    return squared<P>(x, y, origin, problem, optimal);
}

}  // namespace Gudhi::persistence_diagram::wasserstein_detail
/// \endcond
#endif
