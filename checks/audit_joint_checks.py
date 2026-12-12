"""Independent finite stress tests for joint_obstruction.md (standard library).

These check identities, support and sensitivity, not analytic error terms.
"""
from collections import Counter
from fractions import Fraction
from math import comb, gcd, isqrt, prod
from random import Random


def factor(n):
    parts = Counter()
    d = 2
    while d*d <= n:
        while n % d == 0:
            parts[d] += 1
            n //= d
        d += 1
    if n > 1:
        parts[n] += 1
    return parts


def mobius(parts):
    return 0 if any(j > 1 for j in parts.values()) else (-1)**len(parts)


def d_c(parts, c):
    return prod(comb(c+j-1, j) for j in parts.values())


def test_balance(x=100_000, w=5, y=7, z=173):
    # Trial division only, no use of the sieve, masks or mu in the older check.
    rows = []
    for k in range(x//2+1, x+1):
        if min(factor(k-2)) > w:
            parts = factor(k)
            rows.append((k, min(parts), mobius(parts), parts))
    mid = sum(mu**2 for _, p, mu, _ in rows if y < p <= z)
    deep = sum(mu**2 for _, p, mu, _ in rows if z < p)
    assert 0 < deep <= mid
    # Scale by mid, so both the masses and the test sums are integers.
    changes = []
    removed = 0
    for k, p, mu, parts in rows:
        delta = mu * (mid if p > z else -deep if p > y else 0)
        assert 0 <= mid+delta <= 2*mid
        if p == k:
            assert delta == -mid
            removed += 1
        changes.append((k, p, mu, parts, delta))
    assert (mid, deep, removed) == (2247, 1900, 1675)
    def score(t, c):
        return Fraction(sum(change*mu*d_c(parts, c)
                            for _, p, mu, parts, change in changes if p > t), mid)
    assert all(score(t, 1) == 0 for t in range(1, y+1))
    assert score(z, 1) == deep
    assert score(isqrt(x), 1) == removed
    # A superficially plausible strengthening of the claim fails.
    assert score(y, 2) != 0
    print(f"X={x}  middle={mid}  deep={deep}  removed={removed}")
    for c in (1, 2, 3):
        observed = score(z, c)
        expected = sum(mu**2*d_c(parts, c) for _, p, mu, parts in rows if p > z)
        assert observed == expected
        print(f"C={c}  signed test at y={score(y,c)}  at z={observed}")
    # The original balance also breaks if the compensating interval is removed.
    assert sum(mu*delta for _, p, mu, _, delta in changes if p > z) == mid*deep


def test_graph():
    # Exhaust both reflection residue patterns, including self-pairs.
    x = 600
    positions = {k-2 for k in range(x//2+1, x+1) if gcd(k-2, 6) == 1}
    largest, loops, hist = 0, 0, Counter()
    for target in range(x, 2*x+1, 2):
        pool = positions - {target//2}
        loops += target//2 in positions
        while pool:
            todo = [pool.pop()]
            block = set()
            while todo:
                v = todo.pop()
                block.add(v)
                neighbors = {u for u in pool if abs(u-v) == 2 or u+v == target}
                pool -= neighbors
                todo.extend(neighbors)
            assert len(block) <= 4
            hist[len(block)] += 1
            largest = max(largest, len(block))
    assert loops and largest == 4
    print(f"graph: 301 even targets, {loops} loops, components {sorted(hist.items())}")


def test_convolution(limit=600):
    # Compare direct convolution with the terms actually used in the proof.
    factors = [None] + [factor(n) for n in range(1, limit+1)]
    mu = [0] + [mobius(f) for f in factors[1:]]
    divs = [[] for _ in range(limit+1)]
    for d in range(1, limit+1):
        for n in range(d, limit+1, d):
            divs[n].append(d)
    def conv(a, b):
        return [0] + [sum(a[d]*b[n//d] for d in divs[n]) for n in range(1, limit+1)]
    ones = [0] + [1]*limit
    for cutoff in (2, 5, 13):
        low = [a if n <= cutoff else 0 for n, a in enumerate(mu)]
        high = [a-b for a, b in zip(mu, low)]
        short = conv(conv(low, low), ones)
        long = conv(conv(high, high), ones)
        assert [2*a-b+c for a,b,c in zip(low,short,long)] == mu
        smooth = [0]+[int(max(p, default=1) <= cutoff) for p in factors[1:]]
        rough_mu = [0]+[mu[n] if min(factors[n], default=limit+1) > cutoff else 0
                       for n in range(1, limit+1)]
        assert conv(mu, smooth) == rough_mu
        truncated = [a if n <= 7 else 0 for n, a in enumerate(smooth)]
        recovered = conv(mu, truncated)
        bad_even = [n for n in range(2, limit+1, 2) if recovered[n]]
        assert bad_even and rough_mu[bad_even[0]] == 0
        # The Rankin argument needs an L1 tail, not pointwise identity.
        assert sum(abs(a-b) for a,b in zip(rough_mu, recovered)) <= sum(
            limit//s for s in range(8,limit+1) if smooth[s])
    print("convolution: 3 cutoffs, exact before truncation, even leakage after")


def test_type_ii():
    # Compare each Fourier coefficient of the expanded Cauchy square,
    # using exact integers. Also run a negative control with d*h instead of d^2*h.
    rng = Random(1234)
    weights = {n: rng.randint(-4, 4) for n in range(11, 77)}
    count = wrong = 0
    for d in (1, 3, 5, 7, 9, 15, 21):
        for modulus in (17, 23, 35):
            a, b, bad = ([0]*modulus for _ in range(3))
            for m in range(13, 101):
                points = [n for n in weights if (m*n-2) % d == 0 and 1100 < m*n <= 2900]
                for i in points:
                    for j in points:
                        a[(m*(i-j)) % modulus] += weights[i]*weights[j]
            for i in weights:
                if gcd(i, d) != 1:
                    continue
                r = 2*pow(i, -1, d) % d
                for j in weights:
                    if (i-j) % d:
                        continue
                    h = (i-j)//d
                    for m in range(r, 101, d):
                        if m < 13 or not (1100 < m*i <= 2900 and 1100 < m*j <= 2900):
                            continue
                        step = (m-r)//d
                        b[(r*d*h + step*d*d*h) % modulus] += weights[i]*weights[j]
                        bad[(r*d*h + step*d*h) % modulus] += weights[i]*weights[j]
            assert a == b
            wrong += a != bad
            count += 1
    assert wrong > 0
    print(f"Type II: {count} exact phase histograms, {wrong} negative controls detected")


def test_limit_system():
    # Limiting Vandermonde system only. No finite-X positivity is assumed.
    for m in range(1, 13):
        nodes = [Fraction(1, 4**i) for i in range(m+1)]
        weights = [prod(y/(y-x) for y in nodes if y != x) for x in nodes]
        assert sum(weights) == 1
        assert sum(abs(a) for a in weights[:-1]) < Fraction(3, 4)
        for j in range(1, m+1):
            assert sum(a*x**j for a,x in zip(weights, nodes)) == 0
        assert sum(a*x**(m+1) for a,x in zip(weights, nodes)) == (-1)**m*prod(nodes)
        if m == 2:
            print("three levels, limiting coefficients:", *weights)
    print("Vandermonde: m=1..12, rational moments and next-moment sign passed")


if __name__ == "__main__":
    test_balance()
    test_graph()
    test_convolution()
    test_type_ii()
    test_limit_system()
