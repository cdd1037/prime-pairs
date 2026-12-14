"""Finite identities for projective_roots.md. No asymptotic test."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import gcd, prod


def labels(primes):
    """D primes give the horizontal line. Others specify c/u = t mod E."""
    S = prod(primes)
    for bits in product((False, True), repeat=len(primes)):
        D = prod(p for p, bit in zip(primes, bits) if bit)
        E = S // D
        for t in range(E):
            yield D, E, t


def test_box(A, B, primes, nu, lo, hi):
    S = prod(primes)
    assert gcd(S, nu) == 1
    nlabels = prod(p + 1 for p in primes)
    assert len(list(labels(primes))) == nlabels
    rows = range(A, 3*A)
    cols = range(B, 2*B)
    direct = defaultdict(set)
    for u, v in product(rows, cols):
        if gcd(u, v) != 1:
            continue
        c = (-pow(v, -1, u)) % u
        if not lo <= F(c, u) < hi:
            continue
        D = gcd(u, S)
        E = S // D
        t = c * pow(u, -1, E) % E
        for p in primes:
            # (1,0) or (nu*t,1) lies in ker(u,-nu*c).
            assert (u if D % p == 0 else nu*(u*t-c)) % p == 0
        direct[D, E, t].add((u, v, c))

    nonunit = corrections = 0
    for D, E, t in labels(primes):
        forward, reverse = set(), set()
        for u in rows:
            if u % D or gcd(u, E) != 1:
                continue
            for c in range(t*u % E, u, E):
                if not lo <= F(c, u) < hi:
                    continue
                h = (c-t*u)//E
                for v in cols:
                    if (h*v + pow(E, -1, u)) % u == 0:
                        forward.add((u, v, c))
        for v in cols:
            if gcd(v, D) != 1:
                continue
            for b in range(v+1):
                for u in rows:
                    if u % D or (u//D*(b-t*v) - pow(D, -1, v*E)) % (v*E):
                        continue
                    assert (u*b-1) % v == 0
                    c = (u*b-1)//v
                    assert F(b, v) - F(c, u) == F(1, u*v)
                    inside = lo <= F(c, u) < hi
                    if inside != (lo <= F(b, v) < hi):
                        corrections += 1
                        assert any(abs(F(b, v)-end) <= F(1, A*v) for end in (lo, hi))
                    if inside:
                        nonunit += gcd(v, E) > 1
                        reverse.add((u, v, c))
        assert direct.get((D, E, t), set()) == forward == reverse
        slopes = sorted({F(c, u) for u, _, c in forward})
        assert all(y-x >= F(S, (3*A)**2) for x, y in zip(slopes, slopes[1:]))
        assert len(forward) <= (1+F((3*A)**2, S)*(hi-lo)) * (1+F(B, A))
    return sum(map(len, direct.values())), nonunit, corrections


def test_hashes():
    # Every deterministic encoding for 6 labels into 3 bins.
    for codes in product(range(3), repeat=6):
        sizes = [codes.count(j) for j in range(3)]
        collisions = sum(n*n for n in sizes)
        assert 3*collisions >= 6**2
        assert (3*collisions == 6**2) == (sizes == [2, 2, 2])


def test_repeated_path():
    # A coherent two-edge return, with det = +/- D*(b-a).
    G, H = (3, 5), (3, 7)
    z, w = (1, 0), (1, -6)
    assert z[0]*w[1]-z[1]*w[0] == 3*(5-7)
    root = (15, 11, 4)  # u*b - v*c = 1 with b=3, nu=2
    u, v, c = root
    assert u*3-v*c == 1
    for repetitions in (1, 2, 30):
        path = [(z, G), (w, H)] * repetitions + [(z, G)]
        lines = set()
        for (a, b), group in path:
            for p in group:
                assert (u*a-2*c*b) % p == 0
                lines.add(p)
        assert prod(lines) == 105
        assert prod(p+1 for p in lines) == 192


if __name__ == "__main__":
    test_hashes()
    test_repeated_path()
    samples = [test_box(A, B, primes, nu, lo, hi)
               for A, B in [(3, 12), (9, 4), (5, 5)]
               for primes, nu in [((), 2), ((2, 3), -5), ((3,), 2), ((5,), 2),
                                  ((3, 5), 2), ((3, 7), 2), ((3, 5, 7), 2)]
               for lo, hi in [(F(0), F(1)), (F(1, 4), F(2, 3)), (F(2, 3), F(1))]]
    totals = tuple(map(sum, zip(*samples)))
    assert min(totals) > 0
    print(f"{len(samples)} boxes, (roots, nonunit cases, boundary changes) = {totals}")
