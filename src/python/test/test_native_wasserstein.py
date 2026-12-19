# This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
# See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.

from fractions import Fraction
from functools import lru_cache

import numpy as np
import pytest

from gudhi import wasserstein_distance as distance


def check_indices(x, y, pairs):
    assert pairs.ndim == 2 and pairs.shape[1] == 2
    assert np.issubdtype(pairs.dtype, np.integer)
    assert np.all(pairs >= -1)
    assert np.all(np.any(pairs >= 0, axis=1))
    for ids, dgm in zip(pairs.T, (x, y)):
        assert sorted(ids[ids >= 0]) == list(range(len(dgm)))


@pytest.mark.parametrize("method", ["auto", "auction", "paths", "optimal"])
@pytest.mark.parametrize("q", [1, 2])
@pytest.mark.parametrize("p", [1, 2, np.inf])
def test_matchings(method, q, p):
    def check(x, y):
        # Exhaust all partial matchings independently of the C++ algorithms.
        def deletion(t):
            return ((t[1] - t[0]) * 2 ** (1 / p - 1)) ** q

        def cost(i, j):
            if i == -1:
                return deletion(y[j])
            if j == -1:
                return deletion(x[i])
            return np.linalg.norm(x[i] - y[j], ord=p) ** q

        @lru_cache(None)
        def optimum(i, remaining):
            if i == len(x):
                return sum(deletion(y[j]) for j in remaining)
            return min(
                [deletion(x[i]) + optimum(i + 1, remaining)]
                + [cost(i, j) + optimum(i + 1, remaining - {j}) for j in remaining]
            )

        delta = 1e-5
        lo, hi, pairs = distance(
            x, y, q, p, delta, True, method=method, return_bounds=True
        )
        check_indices(x, y, pairs)
        opt = optimum(0, frozenset(range(len(y))))
        assert lo**q <= opt + 1e-11
        assert sum(cost(i, j) for i, j in pairs) <= hi**q + 1e-11
        if method == "optimal":
            assert sum(cost(i, j) for i, j in pairs) == pytest.approx(
                opt, abs=1e-12, rel=1e-12
            )
        assert Fraction(hi) <= (1 + Fraction(delta)) * Fraction(lo)
        left, right = distance(y, x, q, p, delta, method=method, return_bounds=True)
        assert max(left, lo) <= min(right, hi)

    gen = np.random.default_rng(42)
    for n, m in [(0, 3), (2, 4), (5, 3), (5, 5)]:
        a, b = (np.sort(gen.normal(size=(k, 2)), axis=1) for k in (n, m))
        check(a, b)
        check(np.round(a), np.round(b))
        check(a, a[::-1])
        a[:, 0] = b[:, 0] = -4
        check(a, b)
        check(-a[:, ::-1], -b[:, ::-1])


def test_common_coordinate():
    # A sorted optimum can still require skipping points on both sides.
    a = [[0, 3], [0, 10]]
    b = [[0, 3], [0, 1]]
    lo, hi, pairs = distance(
        a, b, order=2, internal_p=2, matching=True, return_bounds=True
    )
    assert Fraction(lo) ** 2 <= Fraction(101, 2) <= Fraction(hi) ** 2
    assert set(map(tuple, pairs)) == {(0, 0), (1, -1), (-1, 1)}
    # In L1 deletion is just padding at the common birth, even with unequal sizes.
    d, pairs = distance(a, [[0, 3]], order=2, internal_p=1, matching=True)
    assert d == pytest.approx(np.sqrt(58))
    assert set(map(tuple, pairs)) == {(1, 0), (0, -1)}
    assert distance([[0, 10], [0, 11]], [[0, 11], [0, 12]], order=2) == pytest.approx(
        np.sqrt(2)
    )


def test_essential_and_diagonal():
    inf = np.inf
    a = [[-inf, inf], [5, inf], [0, 2], [1, inf], [3, 3], [-inf, 4], [inf, inf]]
    b = [[-inf, 7], [2, inf], [6, inf], [0, 2], [-inf, inf]]
    d, pairs = distance(a, b, matching=True)
    assert d == 5
    assert set(map(tuple, pairs)) == {
        (0, 4),
        (1, 2),
        (2, 3),
        (3, 1),
        (4, -1),
        (5, 0),
        (6, -1),
    }
    assert distance(a, b[1:], matching=True, return_bounds=True) == (inf, inf, None)
    assert distance([], [], matching=True)[1].shape == (0, 2)
    assert distance([[1, inf]], [[-inf, 1]]) == inf


def test_repeated_levels():
    # A real pair, an odd-length deletion and repeated zero-cost matches.
    a = [[1, 7]] * 100 + [[2, 4]] * 80 + [[5, 6]] * 40
    b = [[2, 8]] * 100 + [[2, 4]] * 80
    lo, hi, pairs = distance(a, b, matching=True, return_bounds=True)
    assert lo == hi == 120
    check_indices(a, b, pairs)
    x, y = np.array(a), np.array(b)
    assert (
        sum(
            (
                (y[j, 1] - y[j, 0]) / 2
                if i == -1
                else (
                    (x[i, 1] - x[i, 0]) / 2
                    if j == -1
                    else np.linalg.norm(x[i] - y[j], ord=np.inf)
                )
            )
            for i, j in pairs
        )
        == 120
    )
    # Off-grid doubles must not be silently rounded to a grid.
    x = x.astype(float)
    x[0, 1] += 2.0**-32
    assert distance(x, a) == 2.0**-32


@pytest.mark.parametrize("factor", [2.0**-700, 1.0, 2.0**700])
def test_rescale(factor):
    lo, hi = distance([[0, factor]], [], 2, 2, return_bounds=True)
    assert Fraction(lo) ** 2 <= Fraction(factor) ** 2 / 2 <= Fraction(hi) ** 2


def test_dynamic_range():
    a = [
        [2.23201301, 2.30992361],
        [2.79212053, 3.53268734],
        [0.942383758, 4.08248747],
        [0.522799989, 1e16],
    ]
    b = [
        [5.72533791, 18.1300169],
        [3.67182222, 21.6658844],
        [14.9374957, 51.4375875],
        [2.81675603, 1e16],
    ]
    lo, hi, pairs = distance(a, b, order=2, matching=True, return_bounds=True)
    assert lo <= 21.45566786333523 <= hi
    assert (3, 3) in map(tuple, pairs)


def test_invalid_input_and_precision():
    for x in ([[2, 1]], [[0, np.nan]], [0, 1], [[]]):
        with pytest.raises(ValueError):
            distance(x, [])
    for params in (
        dict(order=0.99),
        dict(order=np.inf),
        dict(order=np.nan),
        dict(internal_p=np.nan),
        dict(internal_p=0.5),
        dict(internal_p=0),
        dict(delta=0),
        dict(delta=np.inf),
        dict(method="invalid"),
    ):
        with pytest.raises(ValueError):
            distance([], [], **params)
    with pytest.raises(RuntimeError):
        distance([[0, 1]], [], internal_p=2, delta=1e-20)


def test_proven_matching():
    # Another feasible plan costs 80 in squared units, within 1% on
    # distance. The optimal plan must use the cheaper deletion.
    x = [[4, 4], [5, 15], [11, 19]]
    y = [[7, 18], [0, 10], [10, 15]]
    lo, hi, pairs = distance(
        x, y, 2, 2, matching=True, return_bounds=True, method="optimal"
    )
    assert Fraction(lo) ** 2 <= Fraction(159, 2) <= Fraction(hi) ** 2
    assert set(map(tuple, pairs)) == {(0, -1), (1, 1), (2, 0), (-1, 2)}


def test_optimal_repeated_euclidean():
    # Equal irrational lengths cancel in the optimality test.
    a = [[0, 10]] * 40
    b = [[1, 11]] * 40
    lo, hi, pairs = distance(
        a, b, 1, 2, matching=True, return_bounds=True, method="optimal"
    )
    check_indices(a, b, pairs)
    assert len(pairs) == 40
    assert Fraction(lo) ** 2 <= 3200 <= Fraction(hi) ** 2


def test_optimal_euclidean_tie_and_perturbations():
    # The two assignments cost sqrt(2) + 1 + t and sqrt(2) + sqrt(1 + t*t).
    # At t=0 the same radical occurs on different arcs of an exchange.
    x = np.array([[-1.0, 1.0], [0.0, 2.0]])
    for offset in (0.0, 2.0**-55, 2.0**-255, np.nextafter(0.0, 1.0)):
        for t in (offset, -offset):
            y = np.array([[t, 1.0]])
            for a, b in ((x, y), (y, x)):
                lo, hi, pairs = distance(
                    a, b, 1, 2, matching=True, return_bounds=True, method="optimal"
                )
                check_indices(a, b, pairs)
                assert lo <= np.sqrt(2) + 1 <= hi
                if b is x:
                    pairs = pairs[:, ::-1]
                if t:
                    assert (int(t > 0), 0) in map(tuple, pairs)


@pytest.mark.parametrize("p", [1, 2, np.inf])
@pytest.mark.parametrize("q", [1, 2])
def test_optimal_common_coordinates(p, q):
    # Small costs follow a very large deletion. They still decide which
    # index is paired. Reflecting gives a common death instead of birth.
    x = np.array([[0.0, 2.0**80], [0.0, 1.0], [0.0, 3.0]])
    y = np.array([[0.0, 1.0], [0.0, 3.0]])
    for a, b in ((x, y), (-x[:, ::-1], -y[:, ::-1])):
        lo, hi, pairs = distance(
            a, b, q, p, matching=True, return_bounds=True, method="optimal"
        )
        check_indices(a, b, pairs)
        assert lo <= 2.0**80 * 2.0 ** (1 / p - 1) <= hi
        if p == 1:
            # At p=1 the shorter diagram is padded at the common endpoint.
            assert set(map(tuple, pairs)) == {(0, 1), (1, -1), (2, 0)}
        else:
            assert set(map(tuple, pairs)) == {(0, -1), (1, 0), (2, 1)}


def test_optimal_grouped_repetitions():
    # Unequal multiplicities and a tie involving two identical deletion costs.
    # The complete graph would contain more than 180,000 tight pairs.
    x = [[-1.0, 1.0]] * 301 + [[0.0, 2.0]] * 300
    y = [[0.0, 1.0]] * 300
    lo, hi, pairs = distance(
        x, y, 1, 2, matching=True, return_bounds=True, method="optimal"
    )
    check_indices(x, y, pairs)
    assert np.count_nonzero(pairs[:, 1] < 0) == 301
    assert len(pairs) == 601
    assert (Fraction(lo) - 300) ** 2 <= 2 * 301**2 <= (Fraction(hi) - 300) ** 2


def test_optimal_grid():
    # Distinct lattice sites. Verify the optimum, including the integer
    # lower bound on omitted pairs, against a dense expanded assignment.
    from scipy.optimize import linear_sum_assignment

    rng = np.random.default_rng(2026)
    x, y = [np.sort(rng.integers(0, 9, (n, 2))) for n in (146, 180)]
    for d in (x, y):
        d[:, 1] += d[:, 1] == d[:, 0]
    n, m = len(x), len(y)
    cost = np.zeros((n + m, n + m), dtype=int)
    cost[:n, :m] = 2 * np.sum((x[:, None, :] - y[None, :, :]) ** 2, axis=2)
    cost[:n, m:] = (x[:, 1:2] - x[:, 0:1]) ** 2
    cost[n:, :m] = (y[:, 1] - y[:, 0]) ** 2
    opt = int(cost[linear_sum_assignment(cost)].sum())
    lo, hi, pairs = distance(
        x, y, 2, 2, matching=True, return_bounds=True, method="optimal"
    )
    check_indices(x, y, pairs)
    assert cost[tuple(pairs.T)].sum() == opt
    assert 2 * Fraction(lo) ** 2 <= opt <= 2 * Fraction(hi) ** 2


@pytest.mark.parametrize(
    "p,q", [(1.5, 1), (3, 2), (1.3, 1.7), (2, 1.5), (1, 3.25), (np.inf, 3), (3, 3)]
)
def test_general_exponents(p, q):
    # Compare against a dense expanded assignment, including both
    # directions and a shared birth/death with unequal cardinalities.
    from scipy.optimize import linear_sum_assignment
    from scipy.spatial.distance import cdist

    rng = np.random.default_rng(413)
    x, y = [np.sort(rng.normal(size=(size, 2))) for size in (86, 61)]
    a, b = x.copy(), y.copy()
    a[:, 0] = b[:, 0] = -5
    for u, v in [(x, y), (y, x), (a, b), (-b[:, ::-1], -a[:, ::-1])]:
        n, m = len(u), len(v)
        c = np.zeros((n + m, n + m))
        c[:n, :m] = cdist(u, v, metric="minkowski", p=p) ** q
        k = 2 ** (1 / p - 1)
        c[:n, m:] = ((u[:, 1:2] - u[:, :1]) * k) ** q
        c[n:, :m] = ((v[:, 1] - v[:, 0]) * k) ** q
        best = c[linear_sum_assignment(c)].sum()
        for method in ("auto", "optimal"):
            lo, hi, pairs = distance(
                u, v, q, p, 1e-5, True, method=method, return_bounds=True
            )
            check_indices(u, v, pairs)
            cost = c[tuple(pairs.T)].sum()
            assert lo**q <= best * (1 + 1e-12)
            assert cost <= hi**q * (1 + 1e-12)
            assert Fraction(hi) <= (1 + Fraction(1e-5)) * Fraction(lo)
            if method == "optimal":
                assert cost == pytest.approx(best, rel=1e-12)


@pytest.mark.parametrize("factor", [2.0**-700, 1.0, 2.0**700])
def test_fractional_essential(factor):
    # Order 3/2, L^(3/2). One real pair costs 1 + 8, the essential pair costs 8.
    x = np.array([[0, 20], [2, np.inf], [4, 4], [-np.inf, 1]]) * factor
    y = np.array([[6, np.inf], [1, 24], [-np.inf, 1]]) * factor
    for method in ("auto", "auction", "paths", "optimal"):
        lo, hi, pairs = distance(
            x, y, 1.5, 1.5, 1e-8, True, method=method, return_bounds=True
        )
        assert Fraction(lo / factor) ** 3 <= 17**2 <= Fraction(hi / factor) ** 3
        assert set(map(tuple, pairs)) == {(0, 1), (1, 0), (2, -1), (3, 2)}
    assert distance(x, y[1:], 1.5, 1.5, matching=True) == (np.inf, None)


def test_common_coordinate_general_order():
    # A shared birth and the L1 ground norm give the padded rank plan for all q.
    x = [[0, 1], [0, 9], [0, 6]]
    y = [[0, 5], [0, 10]]
    lo, hi, pairs = distance(
        x, y, 2.5, 1, matching=True, return_bounds=True, method="optimal"
    )
    assert set(map(tuple, pairs)) == {(0, -1), (1, 1), (2, 0)}
    assert Fraction(lo) ** 5 <= 9 <= Fraction(hi) ** 5


def test_nearest_bijection():
    x = np.arange(128)[:, None] * 4.0 + np.array([[0, 20]])
    y = x[::-1] + [0.125, 0.0]
    for p, q in [(1.3, 1.7), (2, 2), (np.inf, 1)]:
        lo, hi, pairs = distance(
            x, y, q, p, matching=True, return_bounds=True, method="optimal"
        )
        assert lo <= 128 ** (1 / q) * 0.125 <= hi
        assert set(map(tuple, pairs)) == {(i, 127 - i) for i in range(128)}


def test_large_p_exchange():
    # The cheaper plan uses displacements (2,0), (3,1) instead of
    # (2,1), (3,2). For p=10^6 the strict inequality survives even
    # though the two costs round to the same floating-point value.
    x = np.array([[0, 3], [-4, -2], [-5, 1], [-1, 0]])
    y = np.array([[-2, 2], [-2, 3], [0, 1]])
    for a in (x, x[::-1]):
        for b in (y, y[::-1]):
            for u, v in ((a, b), (b, a)):
                d, pairs = distance(u, v, 1.125, 1.0e6, matching=True, method="optimal")
                check_indices(u, v, pairs)
                if v is a:
                    pairs = pairs[:, ::-1]
                assert {
                    (tuple(a[i]), tuple(b[j])) for i, j in pairs if i >= 0 and j >= 0
                } == {
                    ((0, 3), (-2, 3)),
                    ((-5, 1), (-2, 2)),
                }


def test_fractional_ties():
    # Deleting both unit-length intervals has the same price as
    # matching them directly, by homogeneity of the ground norm.
    for p in (1.3, 1.5, 3.0):
        lo, hi, mat = distance(
            [[-1.0, 0.0]],
            [[0.0, 1.0]],
            1,
            p,
            matching=True,
            return_bounds=True,
            method="optimal",
        )
        assert lo <= 2 ** (1 / p) <= hi
        assert len(mat) in (1, 2)
    a = [[-3, 3], [0, 5]]
    b = [[1, 4], [-2, 2], [-3, 1], [-7, -4]]
    _, pairs = distance(a, b, 1.5, 1, matching=True, method="optimal")
    check_indices(a, b, pairs)
