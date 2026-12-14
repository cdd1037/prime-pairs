"""Twin-free relocation, signed consecutive gaps and independent row checks."""
from collections import Counter
from fractions import Fraction
from itertools import pairwise
from math import factorial, gcd, lcm

from arithmetic import prime_table


def gaps(points):
    return Counter(b-a for a, b in pairwise(sorted(points)))


def sign(g):
    return (g % 6 == 2) - (g % 6 == 4)


def delta(points):
    return int(max(points) % 3 == 1) - int(min(points) % 3 == 1)


def relocate(x, points, w, h, block):
    """Move one endpoint per pair. Keep every new point away from old points."""
    assert w % 6 == 0 and x % block == 0
    ordered = sorted(points)
    sources = []
    conflicts = 0
    for i, (p, q) in enumerate(pairwise(ordered)):
        if q-p != 2:
            continue
        left = i > 0 and p-ordered[i-1] <= h
        right = i+2 < len(ordered) and ordered[i+2]-q <= h
        sources.append(q if left else p)
        conflicts += left and right
    blocked = bytearray(2*x+h+1)
    def exclude(p):
        blocked[p-h:p+h+1] = bytes([1]) * (2*h+1)
    for p in ordered:
        exclude(p)
    moves = {}
    cursor = {}
    for p in sources:
        start = x+1 + (p-x-1)//block*block
        key = (start, p % w)
        n = cursor.get(key, start + (p-start) % w)
        while n < start+block and blocked[n]:
            n += w
        assert n < start+block, (p, key, h)
        moves[p] = n
        cursor[key] = n+w
        exclude(n)
    return moves, conflicts


def row_cost(n, size):
    r = size % n
    return 1 + Fraction(r * (n-r), size * (size-n))


def direct_energy(x, m, chosen):
    """Small instance only. Evaluate the original rows without the cost formula."""
    size = m*x
    marker = factorial(x)**3
    result = Fraction()
    for g in range(1, size):
        labels = [n for n in range(x+1, 2*x+1) if g % n == 0]
        if not labels:
            continue
        error = int(marker % g != 0) - sum(n in chosen for n in labels)
        if error:
            assert len(labels) == 1
            n = labels[0]
            result += 2*(size-g)*Fraction(n, size*(size-n))*error**2
    return result


def check(x, m, h, upper, block):
    primes = prime_table(2*x)
    points = {p for p in range(x+1, 2*x+1) if primes[p]}
    w = lcm(*range(1, m+1))
    moves, conflicts = relocate(x, points, w, h, block)
    added = set(moves.values())
    assert len(added) == len(moves) and not points & added
    changed = (points - moves.keys()) | added
    for p, n in moves.items():
        assert (p-n) % w == 0 and gcd(n, w) == 1
        assert (n-x-1)//block == (p-x-1)//block
        assert all(y not in points and (y == n or y not in added)
                   for y in range(n-h, n+h+1))
    for q in range(1, m+1):
        def profile(values):
            return Counter(((p-x-1)//block, p % q) for p in values)
        assert profile(points) == profile(changed)
    before, after = gaps(points), gaps(changed)
    t = before[2]
    assert t == len(moves) and after[2] == 0
    diff = {g: after[g]-before[g] for g in before.keys() | after.keys()}
    short = sum(abs(c) for g, c in diff.items() if 2 < g <= h)
    assert short <= 2*conflicts
    def signed(lo, hi):
        return sum(sign(g)*c for g, c in diff.items() if lo < g <= hi)
    band = signed(h, upper)
    assert signed(2, h) + band + signed(upper, x) == t + delta(changed)-delta(points)
    assert abs(band-t) <= short + 2 + 2*x/upper
    assert sum(g*c for g, c in diff.items()) == (max(changed)-min(changed)
                                               - max(points)+min(points))
    size = m*x
    terms = [row_cost(n, size) for n in points ^ changed]
    assert all(1 <= c <= 1 + Fraction(1, m*(m-2)) for c in terms)
    if x <= 500:
        assert direct_energy(x, m, changed) == sum(terms)
    print(x, 'H', h, 'twins', t, 'conflicts', conflicts, 'short L1', short,
          'signed (short, band, tail)', signed(2, h), band, signed(upper, x),
          'energy', round(sum(map(float, terms)), 4))


if __name__ == '__main__':
    check(500, 3, 4, 40, 500)
    check(100_000, 5, 6, 100, 10_000)
    check(1_000_000, 5, 8, 100, 20_000)
