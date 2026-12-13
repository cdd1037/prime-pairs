"""Li-Liu v2 coefficients, cutoff shifts and switched band integrals."""
from fractions import Fraction as F
from math import isqrt, log

from sieve_bounds import (COEFF, GOLDBACH, TWINS, check_patterns, cutoff_interval,
                          enclosure, first_loss, log_bounds, odds)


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


def audit(case, target, points):
    name, cuts, scale, bounds = case
    alpha, beta = cuts[:2]
    count = check_patterns(cuts, 133 if case == TWINS else 170)
    print(f"Band patterns checked: {count}")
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


def show_bounds():
    # Q*=X^0.449, R*=X^0.121 is a common split on both half-bands.
    q, r = F(449, 1000), F(121, 1000)
    a, b, c = F(45, 100), F(47, 100), F(49, 100)
    assert q + r == F(57, 100)
    margins = (a - q, 1 - (c + q) / 2 - 4 * r,
               1 - (23 * c + 16 * q + 107 * r) / 32)
    assert min(margins) > F(1, 10000)
    print("Type-II exponent margins:", *margins)
    for left, right, target in [(b, c, "0.284"), (a, b, "0.284"), (a, c, "0.568")]:
        for theta in (F(1, 2), q + r, None):
            lo, hi = enclosure(left, right, fixed=theta)
            if theta != F(1, 2):
                assert hi < F(target)
            print(f"{left}..{right} @ {theta or 'variable'}: {float(lo):.10f} .. {float(hi):.10f}")
    _, mixed = enclosure(a, F(1, 2))
    assert mixed < F("0.668050")
    print("Mixed cell upper bound:", mixed)
    for exponent, keep in [("0.700", "0.062"), ("0.695", "0.036"),
                           ("0.690", "0.011"), ("0.688", "0.0006")]:
        beta = F(exponent)
        lo, hi = enclosure(beta / (1 + beta), F(1, 2), n=50000)
        gap = F("1.2759") - hi
        print(f"beta={exponent}  loss {float(lo):.10f} .. {float(hi):.10f}  gap >= {gap}")
        assert gap > F(keep)


if __name__ == "__main__":
    check_example()
    g10_bounds()
    audit(TWINS, "0.14488", ("0.084", "0.085", "0.086", "0.087"))
    audit(GOLDBACH, "0.00172", ("0.07548", "0.075485", "0.07549"))
    show_bounds()
