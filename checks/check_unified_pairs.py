"""Finite algebra for notes/core/unified_pairs.md, using the standard library."""
from collections import Counter
from fractions import Fraction
from math import gcd, isclose, log
from cmath import exp, pi
from arithmetic import prime_table, tables


def divisors(x):
    ds = [[] for _ in range(x+1)]
    for d in range(1, x+1):
        for n in range(d, x+1, d):
            ds[n].append(d)
    return ds


def local_checks():
    x = 128
    _, mu = tables(x)
    ds = divisors(x)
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


def test_window(x, cut):
    assert cut**4 < x and x//2 > cut
    prime, mu = tables(x)
    ds = divisors(x)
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
    test_window(500, 4)
    test_window(2100, 6)
    prime_subsets()
