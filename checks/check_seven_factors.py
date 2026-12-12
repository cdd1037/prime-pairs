"""Seven-factor identities and an exact certificate shared by both sieve cases."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from math import factorial

from band_model import check_background, totals
from partition_model import cycle_counts, signed_configurations
from sieve_bounds import GOLDBACH, TWINS


SEVEN = {
    # Denominator 54, radii r and sqrt(6/5)*r respectively.
    "5679999": (-4820, 0), "5688999": (27611, 0), "5778999": (8346, 0),
    "5788899": (3119, 0), "5888889": (-19469, 0), "6669999": (12320, 0),
    "6678999": (-63568, 0), "6688899": (-36929, -3750), "6777999": (9611, 0),
    "6778899": (55920, 11250), "6788889": (54613, 0), "6888888": (-249, -3750),
    "7777899": (-13110, -11250), "7778889": (-34757, 7500), "7788888": (1842, 0),
}
SIX = {
    (-3, -3, 0, 2, 2, 2): 2, (-3, -3, 1, 1, 2, 2): -4,
    (-2, -2, -2, 0, 3, 3): 8, (-2, -2, -1, -1, 3, 3): -8,
    (-2, -2, 1, 1, 1, 1): 5, (-1, -1, -1, -1, 2, 2): -2,
}
R = F(1, 10**6)
WEIGHT = 2790
MAX_SCALE = R**6 / 10**26


def check_recurrence():
    # No exact 1/3 ties. Include low triples and pairs that can be merged below 1/5.
    seen = set()
    for x in combinations_with_replacement(range(6, 15), 7):
        if sum(x) != 71:
            continue
        j = sum(3*sum(p) > 71 for p in combinations(x, 2))
        low = sum(3*sum(p) < 71 for p in combinations(x, 3))
        key = (j, low, 5*sum(x[:2]) < 71)
        if key in seen:
            continue
        seen.add(key)
        f = cycle_counts(x, 71)
        assert f[1, 0] == 720
        assert f[2, 0] == -420-24*j+12*low
        assert f[2, 1] == 280+50*j-22*low
        assert 5*f[1, 0]+12*f[2, 0]+8*f[2, 1] == 800+112*j-32*low
    assert any(j for j, _, _ in seen) and any(low for _, low, _ in seen)
    assert {merged for _, _, merged in seen} == {False, True}
    return len(seen)


def check_projections():
    offsets = Counter()
    for x, c in SIX.items():
        assert sum(x) == 0 and all(a+b != 0 for a, b in combinations(x, 2))
        for a, b in combinations(x, 2):
            offsets[a+b] += c
    assert sum(SIX.values()) == 1 and not any(v for k, v in offsets.items() if k > 0)
    hist = Counter()
    for digits, coeffs in SEVEN.items():
        x = tuple(map(int, digits))
        assert sum(x) == 54 and 5 <= min(x) <= max(x) <= 9
        assert F(sum(x[:2]), 54)-3*R > F(1, 5)
        for side, c in enumerate(coeffs):
            for k in (2, 3):
                for g in combinations(x, k):
                    if 18 <= sum(g) <= 25:
                        hist[side, k, sum(g)] += c
    assert sum(map(sum, SEVEN.values())) == 480
    assert {k: v for k, v in hist.items() if v} == {(0, 3, 18): 7500, (1, 2, 18): -3750}
    assert 12*hist[0, 3, 18]+24*hist[1, 2, 18] == 0
    assert F(3*4, 7) == F(6, 5)*F(2*5, 7)
    j, low = F(hist[1, 2, 18], 2), F(hist[0, 3, 18], 2)
    assert (800*480+112*j-32*low) == 5*10800


def pattern_table(case, n):
    # Denominator 54; 18 is the only possible interior boundary.
    table = {}
    for t in range(5, 55):
        if t == 18:
            continue
        assert all(abs(F(t, 54)-cut) > 8*R for cut in case.cuts)
        table[t] = "ABCDE"[sum(F(t, 54) >= cut for cut in case.cuts)-1]
    if n == 6:
        assert all(abs(F(k, 6)-cut) > 40*R
                   for k in range(1, 7) for cut in case.cuts if F(k, 6) != cut)
    return table


def split_terms(case, n):
    # Use integer perturbations only to resolve the 1/3 ties for aggregate totals.
    # Seven-label V9 is averaged over opposite directions, not used as a cell density.
    table = pattern_table(case, n)
    sides = (Counter(), Counter())
    prime = 0
    if n == 7:
        rows = [(tuple(map(int, s)), sign, sum(cs)) for s, cs in SEVEN.items() for sign in (1, -1)]
    else:
        rows = [(x, 0, WEIGHT*c) for x, c in SIX.items()]
    for row, sign, coeff in rows:
        x = (tuple(100*a+sign*z for a, z in zip(row, (1, 1, 1, 1, 1, 1, -6)))
             if n == 7 else tuple(900+a for a in row))
        assert sum(x) == 5400
        for group, mult in signed_configurations(x):
            if len(group) == 1:
                prime += coeff*mult
                continue
            assert 1800 not in group
            centers = [(a+50)//100 for a in group]
            assert all(abs(a-100*t) < 50 for a, t in zip(group, centers))
            p = "".join(("C" if a < 1800 else "D") if t == 18 else table[t]
                        for a, t in zip(group, centers, strict=True))
            if p != "DE":
                sides[int(coeff*mult > 0)][p] += abs(coeff*mult)
    divisor = 2 if n == 7 else 1
    return [Counter({p: F(w, divisor) for p, w in s.items()}) for s in sides], F(prime, divisor)


def certify(case):
    six, p6 = split_terms(case, 6)
    seven, p7 = split_terms(case, 7)
    for sides, prime, expected in ((six, p6, 2790), (seven, p7, -2790)):
        delta = [v-u for u, v in zip(totals(sides[0]), totals(sides[1]), strict=True)]
        # split_terms reports the prime coefficient separately from both sides.
        delta[0] += prime
        delta[1] += prime
        assert delta == [expected*c for c in (0, 0, 40, 0, 0, 0, 0, -15, 15, -120, 0, 0, 0)]
    zero, positive = (u+v for u, v in zip(six, seven, strict=True))
    assert p6 == -120*WEIGHT and p7 == 720*480 and p6+p7 == 10800
    positive["E"] = p6+p7
    assert totals(zero) == totals(positive)
    adjustment = check_background(case, zero, positive, MAX_SCALE, full=True)
    assert max(map(abs, adjustment)) < 10**9
    print(f"{case.name}: all 13 coordinates equal, largest correction {max(map(abs, adjustment))}*scale")


def fixed_by_size(n, m):
    # A block is large precisely when its size is at least m.
    s = (-1)**n * (factorial(n)//2)*sum(F(1, i*(n-i)) for i in range(m, n-m+1))
    v = (-1)**(n-3) * (factorial(n)//2)*sum(
        F(1, i*j*(n-i-j)) for i in range(m, n-m) for j in range(m, n-i))
    return s, v


def check_full_bounds():
    assert 12*TWINS.cuts[0] == 1 and 13*GOLDBACH.cuts[0] < 1 < 14*GOLDBACH.cuts[0]
    assert 4*TWINS.cuts[0] >= F(1, 3) and 5*GOLDBACH.cuts[0] > F(1, 3)
    x, y, z = fixed_by_size(10, 4), fixed_by_size(11, 4), fixed_by_size(13, 5)
    assert x == (223776, -238140) and y == (-2756160, 3875256)
    assert x[0]*y[1] != x[1]*y[0] and z == (-303937920, 409698432)


if __name__ == "__main__":
    check_projections()
    norm = WEIGHT*sum(map(abs, SIX.values()))+sum(abs(w) for row in SEVEN.values() for w in row)
    assert norm == 464694
    assert F(10**6, 10**26)*factorial(7)**2*norm < F(".01")
    for case in (TWINS, GOLDBACH):
        certify(case)
    check_full_bounds()
    print(f"Seven-factor recurrence: {check_recurrence()} grid cases. Full-model bounds passed.")
