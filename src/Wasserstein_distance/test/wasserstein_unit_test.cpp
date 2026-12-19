/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 */
#ifndef BOOST_TEST_DYN_LINK
#define BOOST_TEST_DYN_LINK
#endif
#define BOOST_TEST_MODULE "Wasserstein distance"
#include <boost/test/unit_test.hpp>

#include <gudhi/Wasserstein.h>
#include <list>
#include <random>

using namespace Gudhi::persistence_diagram;
using Diagram = std::vector<std::pair<double, double>>;
constexpr double infinity = std::numeric_limits<double>::infinity();

BOOST_AUTO_TEST_CASE(common_coordinate) {
  Diagram a{{0, 10}, {0, 3}};
  std::list<std::array<float, 2>> b{{0, 3}, {0, 1}};
  auto r = wasserstein_distance_with_bounds(a, b, 2, 2, .01, true);
  BOOST_CHECK_LE((long double)r.lower_bound * r.lower_bound, 50.5L);
  BOOST_CHECK_GE((long double)r.upper_bound * r.upper_bound, 50.5L);
  BOOST_CHECK_EQUAL(r.matching.size(), 3u);
  // For p=1 the sorted matching has squared cost 53.
  BOOST_CHECK_CLOSE(wasserstein_distance(a, b, 2, 1), std::sqrt(53.), 1e-10);
  // Cancelling identical points would give 4 instead of 2.
  BOOST_CHECK_CLOSE(wasserstein_distance(Diagram{{0, 10}, {0, 11}}, Diagram{{0, 11}, {0, 12}}, 2, 2), std::sqrt(2.),
                    1e-10);
}

BOOST_AUTO_TEST_CASE(repeated_coordinates) {
  Diagram a, b;
  for (int i = 0; i < 80; ++i) {
    a.insert(a.end(), {{0, 10}, {0, 11}, {1, 2}});
    b.insert(b.end(), {{0, 11}, {0, 12}, {1, 2}});
  }
  auto w1 = wasserstein_distance_with_bounds(a, b, 1, infinity, .01, true);
  BOOST_CHECK_EQUAL(w1.upper_bound, 160);
  BOOST_CHECK_EQUAL(w1.lower_bound, 160);
  // Pairing the copies of (0,11) with themselves would double the squared cost.
  for (double p : {1., 2., infinity}) {
    auto r = wasserstein_distance_with_bounds(a, b, 2, p, .01, true);
    BOOST_CHECK_LE((long double)r.lower_bound * r.lower_bound, 160.);
    BOOST_CHECK_GE((long double)r.upper_bound * r.upper_bound, 160.);
    BOOST_REQUIRE_EQUAL(r.matching.size(), a.size());
    for (auto [i, j] : r.matching) {
      BOOST_REQUIRE_GE(i, 0);
      BOOST_REQUIRE_GE(j, 0);
      BOOST_CHECK_EQUAL(i % 3, j % 3);
    }
  }
}

BOOST_AUTO_TEST_CASE(rounding_environment) {
  int previous = std::fegetround();
  for (int mode : {FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO, FE_TONEAREST}) {
    std::fesetround(mode);
    auto r = wasserstein_distance_with_bounds(Diagram{{0, 1}}, Diagram{}, 1, 2);
    BOOST_CHECK_EQUAL(std::fegetround(), mode);
    BOOST_CHECK_LT(r.lower_bound, r.upper_bound);
    BOOST_CHECK_THROW(wasserstein_distance(Diagram{{2, 1}}, Diagram{}), std::invalid_argument);
    BOOST_CHECK_EQUAL(std::fegetround(), mode);
    BOOST_CHECK_THROW(wasserstein_distance(Diagram{{0, 1}}, Diagram{}, 1, 2, 1e-20), std::runtime_error);
    BOOST_CHECK_EQUAL(std::fegetround(), mode);
  }
  std::fesetround(previous);
}

BOOST_AUTO_TEST_CASE(essential_types) {
  Diagram a{{1, infinity}, {-infinity, 3}, {1, 1}, {4, infinity}};
  Diagram b{{-infinity, 6}, {5, infinity}, {1, infinity}};
  auto r = wasserstein_distance_with_bounds(a, b, 1, 1, .01, true);
  BOOST_CHECK_EQUAL(r.lower_bound, 4.);
  BOOST_CHECK_EQUAL(r.upper_bound, 4.);
  BOOST_CHECK_EQUAL(r.matching.size(), 4u);
  b.push_back({-infinity, infinity});
  BOOST_CHECK_EQUAL(wasserstein_distance(a, b), infinity);
}

// Independent exhaustive enumeration in half-grid units for W1, infinity ground norm.
static int minimum(const Diagram& a, const Diagram& b, unsigned i, unsigned available) {
  if (i == a.size()) {
    int cost = 0;
    for (unsigned j = 0; j < b.size(); ++j)
      if (available & (1u << j)) cost += int(b[j].second - b[j].first);
    return cost;
  }
  auto [x, y] = a[i];
  int best = int(y - x) + minimum(a, b, i + 1, available);
  for (unsigned j = 0; j < b.size(); ++j)
    if (available & (1u << j)) {
      auto [s, t] = b[j];
      int cost = int(2 * std::max(std::abs(s - x), std::abs(t - y)));
      best = std::min(best, cost + minimum(a, b, i + 1, available ^ (1u << j)));
    }
  return best;
}

BOOST_AUTO_TEST_CASE(small_partial_matchings) {
  std::mt19937 gen(16);
  for (int k = 0; k < 200; ++k) {
    Diagram a(gen() % 7), b(gen() % 7);
    for (auto d : {&a, &b})
      for (auto& pt : *d) {
        pt.first = k % 2 ? 0 : gen() % 9;
        pt.second = pt.first + 1 + gen() % 10;
      }
    double optimal = .5 * minimum(a, b, 0, (1u << b.size()) - 1);
    for (auto method : {Wasserstein_method::automatic, Wasserstein_method::paths, Wasserstein_method::auction}) {
      auto r = wasserstein_distance_with_bounds(a, b, 1, infinity, .01, true, method);
      BOOST_CHECK_LE(r.lower_bound, optimal);
      BOOST_CHECK_LE(optimal, r.upper_bound);
      BOOST_CHECK_LE(r.upper_bound, 1.01 * r.lower_bound);
    }
  }
}

BOOST_AUTO_TEST_CASE(geometric_pricing) {
  // Separated clusters with an unambiguous unit shift in each coordinate.
  // This exercises internal tree bounds and the Euclidean square root.
  Diagram a, b;
  for (int i = 0; i < 53; ++i) {
    a.emplace_back(10 * i, 10 * i + 20);
    b.emplace_back(10 * i + 1, 10 * i + 21);
  }
  std::reverse(b.begin(), b.end());
  for (auto method : {Wasserstein_method::paths, Wasserstein_method::auction}) {
    for (double q : {1., 2.}) {
      auto r = wasserstein_distance_with_bounds(a, b, q, 2, .000001, true, method);
      double squared = q == 1 ? 2 * 53 * 53 : 2 * 53;
      BOOST_CHECK_LE((long double)r.lower_bound * r.lower_bound, squared);
      BOOST_CHECK_GE((long double)r.upper_bound * r.upper_bound, squared);
      BOOST_REQUIRE_EQUAL(r.matching.size(), a.size());
      for (auto [i, j] : r.matching) BOOST_CHECK_EQUAL(i + j, 52);
    }
  }
}

BOOST_AUTO_TEST_CASE(ordered_pricing) {
  // Compare to an unpruned integer recurrence on increasing deaths.
  std::mt19937 engine(40);
  for (int trial = 0; trial < 80; ++trial) {
    Diagram a(25 + engine() % 60), b(25 + engine() % 60);
    for (auto line : {&a, &b}) {
      for (auto& pt : *line) pt = {-3, double(engine() % 100)};
      std::sort(line->begin(), line->end());
    }
    for (int factor : {2, 4}) {
      auto squared = [](double t) { return int(t * t); };
      std::vector<int> row(b.size() + 1);
      for (std::size_t j = 0; j < b.size(); ++j) row[j + 1] = row[j] + squared(b[j].second + 3);
      for (auto v : a) {
        auto prev = row;
        row[0] += squared(v.second + 3);
        for (std::size_t j = 0; j < b.size(); ++j) {
          row[j + 1] = std::min({prev[j + 1] + squared(v.second + 3), row[j] + squared(b[j].second + 3),
                                 prev[j] + factor * squared(v.second - b[j].second)});
        }
      }
      for (auto method : {Wasserstein_method::automatic, Wasserstein_method::optimal}) {
        auto r = wasserstein_distance_with_bounds(a, b, 2, factor == 2 ? 2. : infinity, trial % 2 ? .01 : 1.e-7, true,
                                                  method);
        BOOST_CHECK_LE((long double)r.lower_bound * r.lower_bound * factor, row.back());
        int total = 0;
        for (auto [i, j] : r.matching) {
          if (i < 0)
            total += squared(b.at(j).second + 3);
          else if (j < 0)
            total += squared(a.at(i).second + 3);
          else
            total += factor * squared(a.at(i).second - b.at(j).second);
        }
        BOOST_CHECK_GE(total, row.back());
        if (method == Wasserstein_method::optimal) BOOST_CHECK_EQUAL(total, row.back());
        BOOST_CHECK_GE((long double)r.upper_bound * r.upper_bound * factor, total);
      }
    }
  }
}

BOOST_AUTO_TEST_CASE(optimality_repairs_negative_cycles) {
  // Supply a deliberately incorrect candidate and zero dual prices.
  // Reversing the two real pairs strictly reduces the cost.
  namespace w = Gudhi::persistence_diagram::wasserstein_detail;
  w::Restore_rounding restore;
  w::Side a, b;
  for (double x : {0., 1.}) {
    a.emplace_back(w::Point{x, x + 10}, 50., 0.);
    b.emplace_back(w::Point{x, x + 10}, 50., 0.);
  }
  w::Tree<w::Metric<2, 2>> tree(b);
  tree.refresh(b, 1, 0, 2);
  std::vector<w::Recent> rows(2);
  for (auto& r : rows) r.a[0].val = 0;
  a[0].mate = b[0].mate = 1;
  a[1].mate = b[1].mate = 0;
  BOOST_CHECK((w::prove_optimal<2, 2>(a, b, tree, rows, 4., 0.) == w::Proof::improved));
  BOOST_CHECK(a[0].mate == 0 && b[0].mate == 0);
  BOOST_CHECK(a[1].mate == 1 && b[1].mate == 1);
  BOOST_CHECK((w::prove_optimal<2, 2>(a, b, tree, rows, 0., 0.) == w::Proof::optimal));
}

BOOST_AUTO_TEST_CASE(optimality_radicals) {
  namespace w = Gudhi::persistence_diagram::wasserstein_detail;
  // sqrt(18) = sqrt(8) + sqrt(2). Perturb the sum by another radical.
  w::Radical_sum sum;
  sum.add(18, 1);
  sum.add(8, -1);
  sum.add(2, -1);
  BOOST_REQUIRE_EQUAL(sum.groups.size(), 1u);
  BOOST_CHECK(sum.groups[0].numerator == 0);
  sum.add(3, -1);
  BOOST_CHECK(sum.negative());
  sum.add(5, 1);
  BOOST_CHECK(!sum.negative());

  Diagram x{{-1, 1}, {0, 2}};
  for (double t : {0., 0x1p-55, -0x1p-55}) {
    auto r = wasserstein_distance_with_bounds(x, Diagram{{t, 1}}, 1, 2, .01, true, Wasserstein_method::optimal);
    BOOST_REQUIRE_EQUAL(r.matching.size(), 2u);
    for (auto [i, j] : r.matching)
      if (j == 0 && t != 0) BOOST_CHECK_EQUAL(i, int(t > 0));
  }
}

BOOST_AUTO_TEST_CASE(optimality_repeated_locations) {
  Diagram a(301, {-1., 1.}), b(300, {0., 1.});
  a.insert(a.end(), 300, {0., 2.});
  auto r = wasserstein_distance_with_bounds(a, b, 1, 2, .01, true, Wasserstein_method::optimal);
  BOOST_REQUIRE_EQUAL(r.matching.size(), a.size());
  BOOST_CHECK_LE(r.lower_bound, 300. + 301. * std::sqrt(2.));
  BOOST_CHECK_GE(r.upper_bound, 300. + 301. * std::sqrt(2.));
  std::vector<int> seen_a(a.size()), seen_b(b.size());
  for (auto [i, j] : r.matching) {
    ++seen_a.at(i);
    if (j >= 0) ++seen_b.at(j);
  }
  for (int count : seen_a) BOOST_CHECK_EQUAL(count, 1);
  for (int count : seen_b) BOOST_CHECK_EQUAL(count, 1);
}

BOOST_AUTO_TEST_CASE(real_exponents) {
  Diagram x{{0, 20}, {2, infinity}}, y{{1, 24}, {6, infinity}};
  for (auto method : {Wasserstein_method::automatic, Wasserstein_method::optimal}) {
    auto r = wasserstein_distance_with_bounds(x, y, 1.5, 1.5, 1.e-8, true, method);
    BOOST_CHECK_LE(std::pow(r.lower_bound, 3.), 289.);
    BOOST_CHECK_GE(std::pow(r.upper_bound, 3.), 289.);
    BOOST_CHECK_EQUAL(r.matching.size(), 2u);
    // Fractional norm, a single deletion, and a final root smaller than one.
    double d = wasserstein_distance(Diagram{{0., .125}}, Diagram{}, 3.25, 1.5, .000001, method);
    BOOST_CHECK_CLOSE(d, .125 * std::pow(2., -1. / 3.), 1.e-9);
  }
  BOOST_CHECK_THROW(wasserstein_distance(x, y, infinity, 2), std::invalid_argument);
  BOOST_CHECK_THROW(wasserstein_distance(x, y, 1.25, .875), std::invalid_argument);
}

BOOST_AUTO_TEST_CASE(real_exponents_rounding_environment) {
  int previous = std::fegetround();
  for (int mode : {FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO, FE_TONEAREST}) {
    std::fesetround(mode);
    auto r = wasserstein_distance_with_bounds(Diagram{{0., 10.}}, Diagram{{1., 11.}}, 1.7, 1.3);
    BOOST_CHECK_EQUAL(std::fegetround(), mode);
    double expected = std::pow(2., 1. / 1.3);
    BOOST_CHECK_LE(r.lower_bound, expected);
    BOOST_CHECK_GE(r.upper_bound, expected);
  }
  std::fesetround(previous);
}
