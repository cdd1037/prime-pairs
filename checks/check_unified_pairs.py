"""Finite checks for the two pairing windows and their local factors."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import gcd, isclose, log
from cmath import exp, pi

from arithmetic import divisor_table, prime_table, tables


def local_checks():
    x = 128
    _, mu = tables(x)
    ds = divisor_table(x)
    phi = [sum(gcd(j, d) == 1 for j in range(1, d+1)) for d in range(x+1)]
    for t in (1, 2, 30, 72, 97, 210, 9240):
        ram = [sum(d*mu[q//d] for d in ds[q] if t % d == 0) for q in range(x+1)]
        for d in range(1, x+1):
            assert sum(ram[q] for q in ds[d]) == d*int(t % d == 0)
            series = sum(Fraction(mu[q]*ram[q], phi[q]) for q in ds[d])
            assert series/d == Fraction(int(gcd(t, d) == 1), phi[d])
        # Both finite local identities after summing over all d,e.
        v = [0]+[(13*d % 11)-5 for d in range(1, x+1)]
        h = [0]+[sum(Fraction(v[d], d) for d in range(q, x+1, q))
                 for q in range(1, x+1)]
        lhs = sum(Fraction(v[d]*v[e]*gcd(d, e), d*e)
                  for d in range(1, x+1) for e in range(1, x+1)
                  if t % gcd(d, e) == 0)
        assert lhs == sum(ram[q]*h[q]**2 for q in range(1, x+1))
    print("Local factors: all d<=128, seven offsets including non-coprime cases")


def totient_factors():
    """Compare the gcd test with prime-factor witnesses, counting each d once."""
    prime, mu = tables(50000)
    ds = divisor_table(50000)
    # (target, q, k) -> (all assignments, assignments with distinct r).
    examples = {(2, 17161, 2): (1, 0), (2, 17941, 2): (1, 1),
                (2, 19561, 2): (4, 2), (50000, 25201, 3): (1, 1)}
    for t in (2, 50000, 1+11*13*17*19):
        counts = Counter()
        size = 50000 if t == 2 else t
        for q in range(size//3+1, 2*size//3+1):
            p = q-2 if t == 2 else t-q
            if not prime[p]:
                continue
            phi = sum(mu[d]*(q//d) for d in ds[q])
            hits = {d for d in ds[gcd(q-1, phi)] if d > 2 and prime[d]}
            witnesses = {(d, r) for r in ds[q] if prime[r] for d in ds[r-1]
                         if d > 2 and prime[d] and (q//r-1) % d == 0}
            assert hits == {d for d, r in witnesses}
            assert all((t-1) % d for d in hits)
            counts[prime[q], min(2, sum(d > 10 for d in hits))] += 1
            if prime[q] or len(hits) < 2:
                continue
            # Keep d > 2 here to exercise shared factors and repeated matchings.
            for k in (2, 3):
                choices = [g for g in combinations(witnesses, k)
                           if len({d for d, r in g}) == k]
                assert bool(choices) == (len(hits) >= k)
                distinct = [set(g) for g in choices if len({r for d, r in g}) == k]
                assert all(len(a | b) >= k+1 for a, b in combinations(distinct, 2))
                if (t, q, k) in examples:
                    assert (len(choices), len(distinct)) == examples.pop((t, q, k))
        print(t, "0/1/2+ hits, composites then primes:",
              [[counts[b, i] for i in range(3)] for b in (0, 1)])
    assert not examples
    # A composite right endpoint can have two hits even at the exact gap.
    r = 1013
    assert prime[r] and prime_table(r*r)[r*r-2]
    assert gcd(r*r-1, r*(r-1)) == r-1 == 4*11*23


def test_window(x, cut):
    assert cut**4 < x and x//2 > cut
    prime, mu = tables(x)
    ds = divisor_table(x)
    lam = [0.0]*(x+1)
    for p in range(2, x+1):
        if prime[p]:
            j = p
            while j <= x:
                lam[j] = log(p)
                j *= p
    alpha = [sum(mu[a] for a in row if a > cut) for row in ds]
    c = [0.0]*(cut**2+1)
    for a in range(1, cut+1):
        for b in range(1, cut+1):
            c[a*b] -= mu[a]*lam[b]
    interval = range(x//2+1, x+1)
    long = {}
    short = {}
    for n in interval:
        long[n] = sum(alpha[n//b]*lam[b] for b in ds[n] if b > cut)
        short[n] = sum(c[d] for d in ds[n] if d <= cut**2)
        short[n] += sum(mu[d]*log(n/d) for d in ds[n] if d <= cut)
        assert abs(long[n]+short[n]-lam[n]) < 1e-10
        if prime[n]:
            assert long[n] == 0
        # On n with no small prime factor, the short part is exactly log n.
        if ds[n][1] > cut:
            assert abs(long[n] - (lam[n] - log(n))) < 1e-10
    corr, refl = Counter(), Counter()
    for m, a in long.items():
        if a:
            for n, b in long.items():
                if b:
                    corr[n-m] += a*b
                    refl[n+m] += a*b
    for sign, t in ((1, 2), (1, 30), (-1, 3*x//2), (-1, 2*x-2)):
        pairs = [(m, sign*m+t) for m in interval if sign*m+t in interval]
        weighted = sum(lam[m]*lam[n] for m, n in pairs)
        cross = sum(short[m]*lam[n]+lam[m]*short[n]-short[m]*short[n]
                    for m, n in pairs)
        residual = (corr if sign == 1 else refl)[t]
        assert abs(weighted-cross-residual) < 1e-7
    assert isclose(sum(v*v for v in corr.values()), sum(v*v for v in refl.values()),
                   rel_tol=1e-11)
    # Orthogonality on a grid wider than the degree of the polynomials.
    size = 2*x+3
    total = 0j
    for j in range(size):
        z = exp(2j*pi*j/size)
        f = sum(v*z**m for m, v in long.items() if v)
        total += abs(f*f)*z**(-2)
    assert abs(total/size-corr[2]) < 1e-7
    print(f"X={x}, R={cut}, C(2)={corr[2]:.8f}, recovered={total.real/size:.8f}")


def prime_subsets():
    left, right = (1481, 1483, 1607), (0, 6, 396)
    a = {u+v for u in left for v in right}
    b = {u+max(right)-v for u in left for v in right}
    prime = prime_table(2100)
    assert len(a) == len(b) == 9 and all(prime[n] for n in a | b)
    assert min(a) == min(b) and max(a) == max(b)
    assert a != b and {min(a)+max(a)-n for n in a} != b
    def counts(s, sign):
        return Counter(m+sign*n for m in s for n in s)
    assert counts(a, -1) == counts(b, -1)
    assert counts(a, -1)[2] == 3
    assert (counts(a, 1)[3094], counts(b, 1)[3094]) == (4, 0)
    print("Prime subsets: identical difference counts, sum 3094 has 4 vs 0 ordered pairs")


if __name__ == "__main__":
    local_checks()
    totient_factors()
    test_window(500, 4)
    test_window(2100, 6)
    prime_subsets()
