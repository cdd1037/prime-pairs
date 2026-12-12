"""Exact finite tests for the six-factor recurrence and common sieve totals."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from math import factorial

from band_model import check_background, totals
from partition_model import cycle_counts, signed_configurations
from sieve_bounds import GOLDBACH, TWINS


# Label exponents are the digits divided by 40. Positive side has no primes.
ATOMS = {
    "88888": 9275,
    "448888": 47359, "457888": -126704, "466888": -59354, "467788": 146400,
    "477778": -51210, "556888": 19372, "557788": 43656, "577777": -8148,
    "666688": 41598, "666778": -87636, "667777": 36942,
}
R = F(1, 10000)
MAX_SCALE = R**5 / 10**23


def pattern(case, group):
    return "".join("ABCDE"[sum(s >= cut*40 for cut in case.cuts)-1] for s in group)


def check_recurrence(case):
    # All labels in [4/40,9/40]. No subset hits 1/3 on this grid.
    tested = 0
    low_counts = set()
    for x in combinations_with_replacement(range(4, 10), 6):
        if sum(x) != 40:
            continue
        tested += 1
        j = sum(3*sum(pair) > 40 for pair in combinations(x, 2))
        low = sum(3*sum(triple) < 40 for triple in combinations(x, 3))
        low_counts.add(low)
        w = Counter()
        for group, c in signed_configurations(x):
            w[pattern(case, group)] += c
        t, s, v9 = w["E"], w["DE"]+w["EE"], totals(w)[8]
        f = cycle_counts(x, 40)
        assert (f[1, 0], f[2, 0], f[2, 1]) == (t, s, v9)
        assert t == -120 and s == 6*j+40-4*low
        assert v9 == 15-11*j+6*low
        assert 5*t+12*s+8*v9 == -16*j
    assert tested == 32 and min(low_counts) == 0 < max(low_counts)
    return tested


def projected_terms(case):
    # Record the smaller block's label count as well as the center of each DE term.
    de = Counter()
    j6 = 0
    sides = (Counter(), Counter())
    for digits, coeff in ATOMS.items():
        x = tuple(map(int, digits))
        assert sum(x) == 40 and max(x) <= 8
        f = cycle_counts(x, 40)
        if len(x) == 5:
            assert 5*f[1, 0] + 12*f[2, 0] + 8*f[2, 1] == 0
        if len(x) == 6:
            j6 += coeff*sum(3*sum(pair) > 40 for pair in combinations(x, 2))
        for k in range(1, len(x)):
            for block in combinations(x, k):
                v = F(sum(block), 40)
                assert all(abs(v-cut) > 8*R for cut in case.cuts)
                if case.cuts[3] < v < case.cuts[4]:
                    c = (-1)**(len(x)-2)*factorial(k-1)*factorial(len(x)-k-1)
                    de[len(x), k, sum(block)] += c*coeff
        count = 0
        for group, c in signed_configurations(x):
            count += 1
            p = pattern(case, group)
            if p not in ("E", "DE"):
                sides[int(c*coeff < 0)][p] += abs(c*coeff)
        assert count == (52 if len(x) == 5 else 203)
    assert {k: w for k, w in de.items() if w} == {
        (5, 2, 16): -185500, (6, 2, 16): 94500, (6, 3, 16): 91000}
    # Squared lengths of the projected subset indicators in zero-sum space.
    for k, prob, factor_sq in [(2, F(27, 53), F(10, 9)), (3, F(26, 53), F(5, 4))]:
        assert F(2*3, 5)*factor_sq == F(k*(6-k), 6)
        assert prob*de[5, 2, 16]+de[6, k, 16] == 0
    prime = sum(w*(-1)**(len(x)-1)*factorial(len(x)-1) for x, w in ATOMS.items())
    assert j6 == 15750 and 5*prime == -16*j6 and prime == -50400
    zero, positive = sides
    positive["E"] = -prime
    assert totals(zero) == totals(positive)
    assert totals(zero)[10:12] == [0, 0]
    return zero, positive


def check_smoothing():
    assert F(5, 4) < F(6, 5)**2
    assert F(6, 5)*R*6 < 8*R
    # Even after sorting, all projected densities use less than .01 of slack.
    norm = sum(map(abs, ATOMS.values()))
    assert norm == 677654
    assert F(100, 10**23)*factorial(6)**2*norm < F(".01")


if __name__ == "__main__":
    check_smoothing()
    for side in (TWINS, GOLDBACH):
        count = check_recurrence(side)
        a, b = projected_terms(side)
        adjust = check_background(side, a, b, MAX_SCALE)
        print(f"{side.name}: {count} grid cases, all 13 coordinates equal, "
              f"prime gap = 50400*scale, max background adjustment = {max(map(abs, adjust))}*scale")
