"""Exact finite certificates for the joint-weight relaxation. No LP library needed."""
from fractions import Fraction as F
from itertools import product

from sieve_bounds import (COEFF, GOLDBACH, TWINS, band_terms, cutoff_interval,
                          enclosure, first_loss, log_bounds, odds)


# Counts in A, B, C, D, E. The second row of each list denotes a prime.
T_ROWS = "00002 00001 00210 01011 01101 02001 10002 11001 20001 22001 31001 35000 63000"
G_ROWS = "00002 00001 00120 01011 01101 02001 10101 11001 20001 21001 30001 45000 55000"


def column(pattern):
    counts = tuple(map(int, pattern))
    return [*band_terms(counts), counts[0]]


def solve(columns, target):
    """Gauss-Jordan elimination with a separate exact reconstruction check."""
    matrix = zip(*columns, strict=True)
    rows = [list(map(F, row)) + [value] for row, value in zip(matrix, target, strict=True)]
    for i in range(len(rows)):
        j = next(j for j in range(i, len(rows)) if rows[j][i])
        rows[i], rows[j] = rows[j], rows[i]
        rows[i] = [x/rows[i][i] for x in rows[i]]
        for j, row in enumerate(rows):
            if j != i and row[i]:
                rows[j] = [x-row[i]*y for x, y in zip(row, rows[i])]
    weights = [row[-1] for row in rows]
    assert all(x >= 0 for x in weights)
    assert [sum(w*x for w, x in zip(weights, row)) for row in zip(*columns)] == target
    return weights


def check_exponents(pattern, cuts, a_min, a_max, *, anywhere=False):
    if pattern == "00001":
        return
    assert cuts[0] <= a_min < a_max <= cuts[1]
    if anywhere:
        # Test the largest lower sum and smallest upper sum over all A subintervals.
        assert pattern[0] == "1"
        a_min, a_max = a_max, a_min
    # Open exponent intervals. A strict gap allows a fixed small epsilon in tau.
    lo = (a_min,) + cuts[1:]
    hi = (a_max,) + cuts[2:] + (F(1),)
    lower = sum(n*u for n, u in zip(map(int, pattern), lo))
    # For the open A-band the endpoint beta + 2*(3/7) = 1 is unattained.
    assert lower < 1 or (pattern == "10002" and a_min == cuts[1] and lower == 1)
    assert sum(n*u for n, u in zip(map(int, pattern), hi)) > 1


def certify(case, third=None):
    name, cuts, scale, raw = case
    twin = case == TWINS
    if twin:
        rows, flexible = T_ROWS.split(), "10002"
        a_limits, end = (F("3.62"), F("3.67")), F(".095")
        heavy = ("35000", "63000")
    else:
        rows, flexible = G_ROWS.split(), "10101"
        a_limits, end = (F("7.00"), F("7.13")), F(".076")
        heavy = ()
    alpha, beta = cuts[:2]
    values = [F(v, 100000) for v in raw]
    if third is not None:
        values[2] = third
    margin = sum(w*v for w, v in zip(COEFF, values, strict=True))
    assert margin == (F(".57020") if third else F(".14488") if twin else F(".00172"))
    columns = [column(row) for row in rows]
    assert column("00011") == column("00001")
    check_exponents("00011", cuts, alpha, beta)
    # The ordinary D-band bound still allows all prime mass to be replaced.
    one_third, tau = cuts[-2:]
    assert scale*log_bounds(odds(tau)/odds(one_third))[0] > margin/4
    for pattern in rows:
        if pattern in heavy:
            check_exponents(pattern, cuts, F(".09"), beta)
            check_exponents(pattern, cuts, alpha, F(".09"))
        else:
            check_exponents(pattern, cuts, end, beta)
    for pattern in (flexible, "10001"):
        # A single A-factor may be put anywhere in its band, including a short strip.
        check_exponents(pattern, cuts, alpha, beta, anywhere=True)

    # The matrix is fixed and the solution affine in the two varying masses.
    for a_total, removed in product(a_limits, (F(0), margin)):
        rhs = [x-removed*v for x, v in zip(values+[a_total], column("10001"))]
        witness = dict(zip(rows, solve(columns, rhs)))
        assert witness["00001"] == (margin-removed)/4
        assert witness[flexible] >= (F("1.29") if twin else F("2.72"))
        assert sum(witness[row]*int(row[0]) for row in heavy) <= F(".16")

    # Check the strip range against 0.56 <= exp(-gamma) F(s) <= 0.565.
    factor = F(scale, 4)/alpha
    assert factor*F(".56")*log_bounds(beta/alpha)[0] > a_limits[0]
    assert factor*F(".565")*log_bounds(beta/alpha)[1] < a_limits[1]
    assert factor*F(".565")*log_bounds(end/alpha)[1] < (1 if twin else F(".11"))
    assert factor*F(".56") > scale/(1-end)
    if twin:
        pivot = F(".09")
        assert (factor*F(".56")*log_bounds(pivot/alpha)[0]
                - scale*log_bounds(odds(pivot)/odds(alpha))[1] > F(".16"))

    low, high = cutoff_interval(case, end, margin, 30)
    left = int(low*10**10)
    right = int(high*10**10)+1
    print(f"{name}: M={float(margin):.5f}, "
          f"zero between 0.{left:010d} and 0.{right:010d}")
    if third:
        assert F(".094889388") < low < high < F(".094889390")
        for theta, keep in ((".09", ".05828"), (".094", ".01039"), (".0948", ".001")):
            assert (margin-first_loss(case, F(theta))[1])/4 > F(keep)
            print(f"  theta={theta} retained > {keep}")


def check_sieve_constants():
    # Bound exp(-gamma) F(5) by integrating log(t-1)/t from 2 to 4.
    n = 128
    upper = sum(log_bounds(1+F(2*(i+1), n))[1]/(2+F(2*i, n)) for i in range(n))*2/n
    assert F(2, 5)*(1+upper) < F(".565")
    # Euler's constant is below H_500 - log(500).
    harmonic = sum(F(1, i) for i in range(1, 501))
    assert harmonic < 9*log_bounds(F(2))[0] + log_bounds(F(500, 512)/F(".56"))[0]
    lo, hi = enclosure(F(3, 7), F(1, 2), n=10000)
    assert F(".96900") < lo < hi < F(".96904")
    print(f"Band integral: {float(lo):.10f} .. {float(hi):.10f}")


if __name__ == "__main__":
    check_sieve_constants()
    certify(TWINS)
    certify(GOLDBACH)
    certify(TWINS, F(".96904"))
