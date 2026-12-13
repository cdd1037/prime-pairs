"""Exact bounds shared by the fixed-weight, joint-weight and band checks."""
from fractions import Fraction as F
from itertools import product
from math import comb
from typing import NamedTuple


class SieveCase(NamedTuple):
    name: str
    cuts: tuple
    scale: int
    bounds: tuple


COEFF = (3, 1, -4, -1, -1, 1, 1, -2, -1, -1, -1, -1)

# Li-Liu v2 (6.49) and (5.51), five decimal places. Analytic inputs only.
TWINS = SieveCase(
    "twins", (F(1, 12), F(1, 7), F(2, 7), F(1, 3), F(3, 7)), 4,
    (673680, 384514, 107537, 965921, 837847, 96223,
     190760, 16037, 203512, 170199, 6507, 31841),
)
GOLDBACH = SieveCase(
    "Goldbach", (F(4, 53), F(4, 33), F(3, 11), F(1, 3), F(9, 19)), 8,
    (1487710, 911587, 84289, 2360636, 1951976, 163357,
     379029, 60962, 527231, 540996, 10191, 66821),
)


def band_terms(counts):
    """Twelve contributions guaranteed by the ordered-factor argument."""
    a, b, c, d, e = counts
    k = a+b+c+d+e
    return (1, int(a == 0), int(k == e == 2),
            a+b+c, a+b, comb(a, 2), a*b,
            int(k >= 3 and a+b == 0),
            int(k >= 3 and a+b+c == 1),
            int(k == 3 and a == 0 and b == 1 and c <= 1),
            comb(max(0, a-2), 2), max(0, a-2)*b)


def check_patterns(cuts, expected, *, refit=False):
    """Check pointwise scores on all patterns allowed by the exponent sum."""
    _, beta, gamma, _, _ = cuts
    assert beta + gamma > F(1, 3) and gamma > F(1, 4)
    total = 0
    for counts in product(*(range(1+int(1/t)) for t in cuts)):
        k = sum(counts)
        lower = sum(n*t for n, t in zip(counts, cuts))
        upper = sum(n*t for n, t in zip(counts, cuts[1:]+(1,)))
        if lower >= 1 or upper < 1:
            continue
        terms = band_terms(counts)
        if refit:
            a, b = counts[:2]
            terms = (*terms[:10], comb(a, 4), comb(a, 3)*b)
        score = sum(x*y for x, y in zip(COEFF, terms, strict=True))
        if k == 1:
            assert score == 4
        elif k == 2:
            first = next(i for i, count in enumerate(counts) if count)
            assert score == (1, 2, 3, 4, 0)[first], counts
        else:
            assert score <= 0, (counts, score)
        total += 1
    assert total == expected
    return total


def log_bounds(x, terms=32):
    """Enclose log(x), x >= 1, with a rational geometric tail."""
    x = F(x)
    assert x >= 1
    t = (x-1)/(x+1)
    low = 2*sum(t**(2*k+1)/(2*k+1) for k in range(terms))
    return low, low + 2*t**(2*terms+1)/((2*terms+1)*(1-t*t))


def odds(x):
    return x/(1-x)


def first_loss(case, theta):
    """Interval for the first-band deduction, with the original weight."""
    alpha, beta = case.cuts[:2]
    assert alpha <= theta <= beta
    return tuple(case.scale*v for v in log_bounds(odds(theta)/odds(alpha)))


def cutoff_interval(case, end, margin, steps):
    """Bracket the zero without choosing a side if the log bounds overlap."""
    low, high = case.cuts[0], end
    assert 0 < margin < first_loss(case, high)[0]
    for _ in range(steps):
        mid = (low+high)/2
        lo, hi = first_loss(case, mid)
        if hi < margin:
            low = mid
        elif lo > margin:
            high = mid
        else:
            raise ArithmeticError("Insufficient precision for cutoff bisection")
    return low, high


def level(t):
    return min((1 + 3 * t) / 4, (32 + 68 * t) / 107)


def enclosure(a, b, *, fixed=None, n=10000):
    """Bracket integral 2/(t(1-t)level(t)) by monotone sums, rounding out."""
    assert F(2, 5) <= a < b <= F(1, 2)
    assert n > 0 and (fixed is None or fixed > 0)
    step = (b - a) / n
    scale = 10**14
    lower = upper = 0
    for k in range(n + 1):
        t = a + k * step
        v = 2 * step * scale / (t * (1 - t) * (fixed or level(t)))
        if k > 0:
            lower += v.numerator // v.denominator
        if k < n:
            upper += -(-v.numerator // v.denominator)
    return F(lower, scale), F(upper, scale)
