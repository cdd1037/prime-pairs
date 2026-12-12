"""Labelled partitions and projections used by the factor-layer checks."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from math import comb, factorial, prod

from band_model import BANDS, totals
from sieve_bounds import TWINS


EPS = F(1, 10**6)


def partitions(items):
    """Each unordered set partition occurs once, by inserting the last item."""
    if not items:
        yield ()
        return
    for blocks in partitions(items[:-1]):
        yield blocks + (items[-1:],)
        for i in range(len(blocks)):
            yield blocks[:i] + (blocks[i]+items[-1:],) + blocks[i+1:]


def signed_configurations(parts):
    for blocks in partitions(parts):
        weight = prod((-1)**(len(b)-1)*factorial(len(b)-1) for b in blocks)
        yield tuple(sorted(map(sum, blocks))), weight


def cycle_counts(x, denominator):
    """Coefficients by number of large and small blocks, for integer numerator tuples."""
    @cache
    def polynomial(mask):
        if not mask:
            return {(0, 0): 1}
        first = mask & -mask
        rest = mask ^ first
        sub = rest
        result = Counter()
        while True:
            block = first | sub
            n = sub.bit_count()
            weight = (-1)**n * factorial(n)
            large = 3*sum(v for i, v in enumerate(x) if block & (1 << i)) >= denominator
            for (a, b), coeff in polynomial(rest ^ sub).items():
                result[a+large, b+(not large)] += weight * coeff
            if not sub:
                return result
            sub = (sub-1) & rest

    return polynomial((1 << len(x))-1)


def bands(case, start, end):
    n, m, x = end
    assert start[:2] == (n, m)
    limit = F(1, 9) if case == TWINS else F(2, 21)
    y0, y = ((1-m*z)/(n-m) for z in (start[2], x))
    assert case.cuts[0] < min(start[2], y0) <= max(start[2], y0) <= limit
    assert case.cuts[0] < min(x, y) <= max(x, y) <= limit+2*EPS < case.cuts[1]
    out = {}
    for i in range(m+1):
        for j in range(n-m+1):
            if not i+j:
                continue
            lo, hi = i*start[2]+j*y0, i*x+j*y
            # Affine in e. A boundary at e=0 is harmless, all e>0 must be strict.
            for cut in case.cuts:
                assert hi != cut and (lo-cut)*(hi-cut) >= 0
            out[i, j] = sum(hi > cut for cut in case.cuts)-1
    return out


def partition_row(case, start, end):
    """Signed (V2, V11, S, V9, V12, V8, V10, T) for a two-value center."""
    n, m, _ = end
    band = bands(case, start, end)

    @cache
    def expand(u, v):
        if u+v == 0:
            return {(0,)*5: 1}
        result = Counter()
        # Force one fixed label into the next block to count unordered partitions.
        for i in range(int(u > 0), u+1):
            for j in range(int(u == 0), v+1):
                ways = comb(u-1, i-1)*comb(v, j) if u else comb(v-1, j-1)
                coeff = ways*(-1)**(i+j-1)*factorial(i+j-1)
                for counts, w in expand(u-i, v-j).items():
                    new = list(counts)
                    new[band[i, j]] += 1
                    result[tuple(new)] += coeff*w
        return result

    weights = Counter({"".join(b*k for b, k in zip(BANDS, counts, strict=True)): w
                       for counts, w in expand(m, n-m).items()})
    assert sum(map(abs, weights.values())) == factorial(n)
    assert weights["E"] == (-1)**(n-1)*factorial(n-1)
    values = totals(weights)
    values[2] += weights["DE"]  # S, before eliminating the DE density
    assert all(values[i] == 0 for i in (0, 3, 4, 5, 6, 12))
    return tuple(values[i] for i in (1, 10, 2, 8, 11, 7, 9)) + (weights["E"],)


def block_interval(case, n, k, b):
    alpha = case.cuts[0]
    return max(k*alpha, 1-(n-k)*b), min(k*b, 1-(n-k)*alpha)


def check_projection_tree(n, k, order):
    """Only the target split and its complement survive every edge derivative."""
    assert 0 < k < n and order >= n-1
    edges = [(0, j) for j in range(k, n)] + [(i, k) for i in range(1, k)]
    assert len(edges) == n-1
    # Additional derivatives allow several layers to use a common order.
    edges += [edges[0]]*(order-len(edges))
    target, full = (1 << k)-1, (1 << n)-1
    surviving = {s for s in range(1, full)
                 if all(((s >> i) ^ (s >> j)) & 1 for i, j in edges)}
    assert surviving == {target, full ^ target}
