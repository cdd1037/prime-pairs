"""Exact threshold matrices and projection intervals for reduced sieve inputs."""
from fractions import Fraction as F
from math import comb, factorial

from band_model import (active_weights, background_basis, check_capacity_margin,
                        coordinates, determinant, model_limits, solve_columns, totals)
from partition_model import EPS, block_interval, check_projection_tree, partition_row
from sieve_bounds import GOLDBACH, TWINS


def gold_centers(e):
    return [(11, 1, F(1, 11)+e), (12, 1, F(9, 100)),
            (12, 1, F(19, 250)), (13, 1, F(1, 13))]


def gold_rows():
    rows = []
    for start, end in zip(gold_centers(0), gold_centers(EPS), strict=True):
        n, m, x = end
        assert m == 1
        y = (1-x)/(n-1)
        assert max(x, y) <= (F(1, 11)+EPS if n == 11 else F(24, 265))
        q = (comb(n-1, 3)*int(x+3*y > F(1, 3))
             + comb(n-1, 4)*int(4*y > F(1, 3)))
        # Formal four-label contribution. It equals the isolated DE mass
        # on these centers and is not assumed isolated at larger caps.
        four = (-1)**n*factorial(3)*factorial(n-5)*q
        c = partition_row(GOLDBACH, start, end)
        rows.append((*c[:4], four, c[-1]))
    assert rows == [
        (10, 69, -2756160, 3875256, -1425600, 3628800),
        (-11, -87, 25328160, -32446656, 4989600, -39916800),
        (-11, -87, 30317760, -45383976, 9979200, -39916800),
        (12, 107, -303937920, 409698432, 0, 479001600),
    ]
    return rows


def submatrix(rows, ids):
    return [[row[i] for i in ids] for row in rows]


def check_recovery(case, rows, ids, numerators, denominator, bound):
    mat = submatrix(rows, ids)
    coeffs = solve_columns(list(zip(*mat)), [F(row[-1]) for row in rows])
    assert coeffs == [F(a, denominator) for a in numerators]
    names = ("V2", "V11", "S", "V9", "F4") if case == GOLDBACH else ("S", "V9")
    # F4 is fixed by the DE ban. The error in S is the error in V3.
    inputs = [names[i] for i in ids]
    cost = sum(abs(c) for name, c in zip(inputs, coeffs, strict=True) if name != "F4")
    assert bound-F(1, 1000) < cost <= bound
    print(f"{case.name} ({', '.join(inputs)}): absolute error multiplier {float(cost):.6f}")


def check_counterexample(rows, ids):
    mat = submatrix(rows, (*ids, -1))
    assert determinant(mat)
    weights = solve_columns(mat, [F(0)]*len(ids)+[F(1)])
    assert sum(c*r[-1] for c, r in zip(weights, rows)) == 1


def check_matrices():
    rows = gold_rows()
    check_recovery(GOLDBACH, rows, (0, 2, 3, 4),
                   (-2022983424000, -630155400, -216266400, 69407520),
                   214821497, F("9420.984"))
    check_recovery(GOLDBACH, rows, (1, 2, 3, 4),
                   (-3034475136000, -6283230240, -2158783200, 685813800),
                   2139736379, F("1422.100"))
    check_recovery(GOLDBACH, rows[1:], (2, 3, 4), (-3103800, -1058400, 359520),
                   1064167, F("3.912"))
    for ids in ((0, 2, 3), (1, 2, 3), (2, 3, 4)):
        check_counterexample(rows, ids)
    for j in (2, 3):
        check_counterexample(rows[1:], (4, j))
    twins = []
    for n in (10, 11):
        center = (n, 1, F(1, n))
        c = partition_row(TWINS, center, center)
        twins.append((c[2], c[3], c[-1]))
    for j in (0, 1):
        check_counterexample(twins, (j,))
    check_recovery(TWINS, twins, (0, 1), (-25935, -9000), 10087, F("3.464"))


def check_isolation(case, k, b):
    alpha, _, _, d, tau = case.cuts
    assert max((k-1)*b, d) <= k*alpha < k*b == (k+1)*alpha < tau
    for n in range(1, 14):
        if not n*b > 1 > n*alpha:
            continue
        # Every entry occurs in C(n-1,k-1) k-subsets.
        weighted = comb(n, k)-comb(n-1, k-1)
        w = (-1)**n * factorial(k-1)*factorial(n-k-1)
        assert -k*w*weighted == (-1)**(n-1)*factorial(n-1)


def check_cover(case, limit, blocks, split=False):
    alpha, _, _, d, tau = case.cuts
    # All open intervals expand with b. At a touching endpoint, verify
    # that their overlap is strict for every positive increment up to EPS.
    for e in (0, EPS):
        b = limit+e
        if split:
            lo, hi = block_interval(case, 12, 4, b)
            assert lo < d < hi == 4*b < 5*alpha
            left = 5*alpha
        else:
            left = d
        for i, (n, k) in enumerate(blocks):
            lo, hi = block_interval(case, n, k, b)
            assert lo <= left <= hi and lo < hi
            if i and e:
                assert lo < left
            left = hi
        assert tau < min(left, F(1, 2))
    order = max(n for n, _ in blocks)-1
    for n, k in blocks:
        check_projection_tree(n, k, order)
    if split:
        # The isolated four-label projection has its own primitive.
        check_projection_tree(12, 4, 11)


def check_slack(case):
    base = active_weights(case)
    basis = background_basis(case, full=True)
    target = [F(i == 1, 10**6) for i in range(13)]
    change = solve_columns([coordinates(p) for p in basis], target)
    old = totals(base)
    for p, delta in zip(basis, change, strict=True):
        base[p] += delta
    values = totals(base)
    assert values == [v+x for v, x in zip(old, target)]
    assert values[1] == F(case.bounds[1], 100000)+F(1, 10**6)
    limits = model_limits(case)
    for j in (3, 8, 9, 10, 11, 12):
        assert values[j-1] < limits[j-1]
    check_capacity_margin(case, base)


if __name__ == "__main__":
    check_matrices()
    check_isolation(TWINS, 4, F(5, 48))
    check_isolation(GOLDBACH, 5, F(24, 265))
    assert 4*F(5, 53) == 5*GOLDBACH.cuts[0]
    check_cover(GOLDBACH, F(5, 53), [(12, 4), (12, 5), (12, 6)])
    check_cover(GOLDBACH, F(1, 11), [(12, 5), (12, 6)], split=True)
    check_cover(GOLDBACH, F(24, 265), [(12, 5), (13, 6), (12, 6)], split=True)
    check_cover(TWINS, F(5, 48), [(11, 4), (10, 4), (11, 5)])
    for case in (TWINS, GOLDBACH):
        check_slack(case)
    print("Isolation, projection covers, reduced counterexamples and slack verified.")
