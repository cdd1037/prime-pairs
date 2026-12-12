"""Finite audit of the Li-Liu v2 coefficients and a fixed-weight cutoff shift."""
from fractions import Fraction as F
from itertools import product
from math import isqrt, log

from sieve_bounds import (COEFF, GOLDBACH, TWINS, band_terms, cutoff_interval,
                          first_loss, log_bounds, odds)


def g10_bounds():
    b, g = GOLDBACH.cuts[1:3]
    n = 24
    c0, c1 = log_bounds((1-g)/g)
    j0, j1 = log_bounds(odds(g)/odds(b))
    lo, hi = c0*j0, c1*j1
    low_j, high_j = log_bounds((1-b)/(1-g))
    for k in range(1, n+1):
        scale = k*(1-g)**k
        lo -= high_j/scale
        hi -= low_j/scale
        low_j -= (g**k-b**k)/k
        high_j -= (g**k-b**k)/k
    z = g/(1-g)
    lo -= j1*z**(n+1)/((n+1)*(1-z))
    assert F("5.40995780") < 8*lo < 8*hi < F("5.40995782") < F(GOLDBACH.bounds[9], 100000)
    print(f"G10 enlarged integral: {float(8*lo):.10f} .. {float(8*hi):.10f}")


def check_example():
    n, r, s, t = 10**6, 7, 47, 1567
    p = n-r*s*t
    assert p == 484457
    for v in (r, s, t, p):
        assert v >= 2 and all(v % d for d in range(2, isqrt(v)+1))
        assert n % v
    assert r**33 > n**4 and r**11 < n**3 < s**11
    assert s**3 < n < t**3 and r*s*s < n
    assert r*s**3 < n < r*s*t*t
    # The sieve of the whole product sees s below the cutoff. The cofactor passes.
    assert r*s*t > n//2
    print(f"G10 example: {n} = {p} + {r}*{s}*{t}")


def check_patterns(cuts):
    _, beta, gamma, _, _ = cuts
    assert beta + gamma > F(1, 3) and gamma > F(1, 4)
    total = 0
    bands = [range(1+int(1/t)) for t in cuts[:3]] + [range(3), range(3)]
    for counts in product(*bands):
        k = sum(counts)
        lower = sum(n*t for n, t in zip(counts, cuts))
        upper = sum(n*t for n, t in zip(counts, cuts[1:]+(1,)))
        if not k or lower >= 1 or upper < 1:
            continue
        score = sum(x*y for x, y in zip(COEFF, band_terms(counts), strict=True))
        if k == 1:
            assert score == 4
        elif k == 2:
            first = next(i for i, count in enumerate(counts) if count)
            assert score == (1, 2, 3, 4, 0)[first], counts
        else:
            assert score <= 0, (counts, score)
        total += 1
    assert total == (133 if cuts == TWINS.cuts else 170)
    print(f"Band patterns checked: {total}")


def audit(case, target, points):
    name, cuts, scale, bounds = case
    alpha, beta = cuts[:2]
    check_patterns(cuts)
    margin = F(sum(c*v for c, v in zip(COEFF, bounds, strict=True)), 100000)
    assert margin == F(target)
    print(f"{name}: sum={margin}, normalized={margin/4}")
    for multiplicity in (1, 4):
        low, high = cutoff_interval(case, beta, margin/multiplicity, 28)
        assert high-low < F(1, 10**9)
        print(f"  deduction={multiplicity} boundary {float(low):.10f} .. {float(high):.10f}")
    for point in points:
        theta = F(point)
        assert alpha < theta < beta
        lo, hi = first_loss(case, theta)
        assert (margin-hi)*(margin-lo) > 0
        print(f"  theta={point}: signed budget / 4 = {float((margin-hi)/4):+.10f}")
    # Compare the joint lower bound with the remaining semiprime upper bound.
    full = scale*sum(j*log(float(odds(v)/odds(u)))
                     for j, (u, v) in enumerate(zip(cuts, cuts[1:]), 1))
    assert first_loss(case, beta)[0] > margin
    print(f"  full weighted band cost / 4 = {full/4:.6f}")


if __name__ == "__main__":
    check_example()
    g10_bounds()
    audit(TWINS, "0.14488", ("0.084", "0.085", "0.086", "0.087"))
    audit(GOLDBACH, "0.00172", ("0.07548", "0.075485", "0.07549"))
