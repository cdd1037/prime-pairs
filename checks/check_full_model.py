"""Exact finite calculations for both full exponent models. See full_model.md."""
from fractions import Fraction as F
from math import comb, factorial

from band_model import (active_weights, background_basis, check_capacity_margin,
                        coordinates, determinant, solve_columns, verify)
from partition_model import EPS, block_interval, check_projection_tree, partition_row
from sieve_bounds import GOLDBACH, TWINS


def centers(case, e):
    # n labelled entries: m copies of x and n-m copies of (1-m*x)/(n-m).
    if case == TWINS:
        return [(9, 1, F(1, 9)-8*e), (9, 2, F(1, 9)-7*e), (10, 3, F(1, 9)+e),
                (10, 1, F(1, 10)), (10, 3, F(9, 100)), (10, 6, F(47, 500)),
                (11, 1, F(1, 11)), (11, 8, F(17, 200))]
    return [(11, 7, F(2, 21)+e), (11, 1, F(19, 200)), (11, 1, F(19, 250)),
            (11, 2, F(19, 200)), (12, 1, F(19, 200)), (12, 1, F(19, 250)),
            (12, 4, F(19, 200)), (13, 1, F(1, 13))]


def check_upper(case, rows):
    alpha, beta, _, d, _ = case.cuts
    if case == TWINS:
        assert 12*alpha == 1 and 3*F(1, 9) == d <= 4*alpha
        assert determinant([rows[i][2:4] for i in (3, 6)]) != 0
        for i in (3, 6):
            assert 10087*rows[i][7] == -25935*rows[i][2]-9000*rows[i][3]
        return
    b = F(2, 21)
    assert 13*alpha < 1 < 14*alpha and 10*b < 1 < 11*b
    assert b < beta < 2*alpha and 3*b < d < 5*alpha
    assert 1-7*b == d and 1-9*alpha < d
    # A four-label block turning large adds one two-block partition and
    # the sum over all two-block partitions of the eight remaining labels.
    pairs = sum(comb(8, k)*factorial(k-1)*factorial(7-k) for k in range(1, 8))//2
    step = (0, 0, factorial(3)*factorial(7), -factorial(3)*pairs)
    assert step == (0, 0, 30240, -78408)
    assert tuple(y-x for x, y in zip(rows[4][:4], rows[5][:4])) == tuple(165*x for x in step)
    upper = [rows[i][:4] for i in (1, 4, 7)] + [step]
    assert determinant(upper) == -1040057176561920
    coeffs = (F(118508624640000, 101327431), -F(17990429184000, 101327431),
              -F(336049560, 101327431), -F(1425664800, 1114601741))
    target = [rows[i][7] for i in (1, 4, 7)] + [0]
    assert solve_columns(list(zip(*upper)), list(map(F, target))) == list(coeffs)
    assert 1347113 < sum(map(abs, coeffs)) < 1347114


def check_projection(case):
    d, tau = case.cuts[-2:]
    n, b, sizes = ((10, F(1, 9), (4,)) if case == TWINS
                   else (12, F(2, 21), (4, 5, 6)))
    right = d
    for k in sizes:
        # Reachable block sums at the limiting cap. Only t>d is needed.
        lo, hi = block_interval(case, n, k, b)
        assert (lo <= d if k == 4 else lo < right) and right < hi
        right = hi
        check_projection_tree(n, k, n-1)
    assert tau < min(right, F(1, 2))


def check_interior(case):
    base = active_weights(case)
    verify(case, base)
    assert "E" not in base and "DE" not in base
    check_capacity_margin(case, base)
    basis = background_basis(case, full=True)
    assert len(basis) == 13 and set(basis) <= base.keys()
    assert determinant([coordinates(p) for p in basis]) != 0


def certify(case, expected):
    rows = [partition_row(case, start, end) for start, end in
            zip(centers(case, F(0)), centers(case, EPS), strict=True)]
    assert determinant(rows) == expected
    target = [F(0)]*7 + [F(1)]
    weights = solve_columns(rows, target)
    assert all(weights)
    check_upper(case, rows)
    check_projection(case)
    check_interior(case)
    print(f"{case.name}: det={expected}, exact target {tuple(map(int, target))} verified.")


if __name__ == "__main__":
    certify(TWINS, -18311203494515441664000000)
    certify(GOLDBACH, -7236498253851120707724902400000000)
