"""One-sided rational bounds for the twin sieve restarted at x^(1/9)."""
from fractions import Fraction as F
from itertools import product
from math import ceil, comb, floor

from sieve_bounds import COEFF, TWINS, band_terms, log_bounds, odds

OLD, B, G, D, TAU = TWINS.cuts
A, LEVEL = F(1, 9), F(4, 7)
N, SCALE = 2000, 10**12


def log_lo(x):
    return F(floor(SCALE * log_bounds(x, 12)[0]), SCALE)


def log_hi(x):
    return F(ceil(SCALE * log_bounds(x, 12)[1]), SCALE)


def cells(left, right):
    step = (right-left)/N
    for i in range(N):
        u = left+i*step
        yield u, u+step


def primitive():
    """Enclose integral from 2 to max(2,t) of log(v-1)/v, t <= 7/2."""
    low, high = [F(0)], [F(0)]
    for i in range(3*N//2):
        l, r = 2+F(i, N), 2+F(i+1, N)
        low.append(low[-1] + F(floor(SCALE*log_lo(l-1)/(N*r)), SCALE))
        high.append(high[-1] + F(ceil(SCALE*log_hi(r-1)/(N*l)), SCALE))
    return (lambda t: low[max(0, floor(N*(t-2)))],
            lambda t: high[max(0, ceil(N*(t-2)))])


def single_mark(left, right, cut, level, upper):
    assert 2 <= level(right)/cut <= level(left)/cut <= 5
    return sum(F(ceil(SCALE*2*(r-l)*(1+upper(level(l)/cut-1))/(l*level(r))),
                 SCALE) for l, r in cells(left, right))


def two_marks():
    end = LEVEL-2*A
    assert 2*A < 2*B < end < A+G and end/A <= 4

    def inner(z):
        u = min(B, z/2)
        return log_lo(u*(z-A)/(A*(z-u)))

    total = 0
    for start, stop in [(2*A, 2*B), (2*B, end)]:
        for l, r in cells(start, stop):
            val = 2*(r-l)*log_lo((LEVEL-r)/A-1)*inner(l if r <= 2*B else r)
            total += floor(SCALE*val/(r*(LEVEL-l)))
    return F(total, SCALE)


def patterns():
    cuts = (A, B, G, D, TAU)
    count = 0
    for ns in product(*(range(1+floor(1/t)) for t in cuts)):
        k = sum(ns)
        if sum(t*n for t, n in zip(cuts, ns)) >= 1:
            continue
        if sum(t*n for t, n in zip(cuts[1:]+(1,), ns)) < 1:
            continue
        a, b = ns[:2]
        terms = list(band_terms(ns))
        terms[10:] = [comb(a, 4), comb(a, 3)*b]
        value = sum(c*v for c, v in zip(COEFF, terms, strict=True))
        first = next(i for i, n in enumerate(ns) if n)
        if k <= 2:
            assert value == (4 if k == 1 else (1, 2, 3, 4, 0)[first])
        else:
            assert value <= 0, (ns, value)
        count += 1
    print(f"Checked {count} band patterns")


def switched_cost():
    # (left, right, intercept, slope, band weight) for Li-Liu Lemma 3.4.
    pieces = (
        (A, B, F(5, 8), F(-1, 4), 1),
        (B, F(3, 14), F(5, 8), F(-1, 4), 2),
        (F(3, 14), F(1, 4), F(1, 2), F(1, 3), 2),
        (F(1, 4), G, F(2, 3), F(-1, 3), 2),
        (G, D, F(1, 2), F(1, 4), 3),
        (D, F(2, 5), F(1, 2), F(1, 4), 4),
        (F(2, 5), TAU, F(1), F(-1), 4),
    )
    low = high = 0
    end = A
    for start, stop, intercept, slope, weight in pieces:
        assert start == end and stop > start
        end = stop
        for l, r in cells(start, stop):
            p, q = intercept+slope*l, intercept+slope*r
            assert min(p, q) >= F(4, 7)
            area = 2*weight*(r-l)*SCALE
            low += floor(area/(r*(1-r)*max(p, q)))
            high += ceil(area/(l*(1-l)*min(p, q)))
    assert end == TAU
    return F(low, SCALE), F(high, SCALE)


def main():
    patterns()
    low, high = primitive()
    assert 4 <= LEVEL/A <= 6
    extra = sum(floor(SCALE*(r-l)*low(l-1)/r) for l, r in cells(3, LEVEL/A-1))
    v1 = 2/LEVEL*(log_lo(LEVEL/A-1)+F(extra, SCALE))
    v5 = single_mark(A, G, A, lambda u: LEVEL-u, high)
    split = F(29, 100)
    tail = (single_mark(G, split, OLD, lambda u: 2-6*u, high)
            + single_mark(split, D, OLD, lambda u: F(11, 20)-u, high))
    pair = two_marks()
    v9 = F(sum(ceil(SCALE*(r-l)*F(24, 7)*log_hi(2-3*l)/(l*(1-l)))
               for l, r in cells(A, D)), SCALE)
    h = log_hi(B/A)
    quad = 4/A*(h**4/24+h**3*log_hi(G/B)/6)
    parts = [v1, v5, tail, pair, v9, quad]
    print("V1 >=, V5 <=, tail <=, V6+7 >=, V9 <=, V11+12 <=")
    print(" ".join(f"{float(v):.9f}" for v in parts))
    fixed = sum(COEFF[i]*F(TWINS.bounds[i], 100000) for i in (1, 7, 9))
    fixed -= 4*F("0.96904")
    margin = fixed+3*v1-2*v5-tail+pair-v9-quad
    print(f"Lower coefficient before errors: {float(margin):.9f}")
    old = F("0.57020")
    post = old-4*log_lo(odds(A)/odds(OLD))
    cost = 4*sum(i*log_hi(odds(r)/odds(l))
                 for i, (l, r) in enumerate(zip((A, B, G, D), (B, G, D, TAU)), 1))
    print(f"Old deduction at 1/9 <= {float(post):.7f}, residual cost <= {float(cost):.7f}")
    rounded = list(map(F, ("5.0469", "5.2664", "1.2809", "0.3798", "1.4741", "0.0720")))
    signs = (3, -2, -1, 1, -1, -1)
    assert all(c*(v-w) >= 0 for c, v, w in zip(signs, parts, rounded, strict=True))
    safe = fixed+sum(c*w for c, w in zip(signs, rounded, strict=True))
    lower_cost = 4*sum(i*log_lo(odds(r)/odds(l))
                       for i, (l, r) in enumerate(zip((A, B, G, D), (B, G, D, TAU)), 1))
    print(f"After rounding: {float(safe):.5f}")
    assert margin >= safe > F("0.106") and post < F("-0.7036")
    assert F("17.3196") < lower_cost < cost < F("17.3197")
    low, high = switched_cost()
    print(f"Piecewise semiprime cost: {float(low):.7f} .. {float(high):.7f}")
    assert safe < F("14.833") < low < high < F("14.835") < lower_cost


if __name__ == "__main__":
    main()
