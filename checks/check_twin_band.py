"""Finite identities and CRT lower bound in the two-cutoff difference-2 note."""
from array import array
from fractions import Fraction
from math import fsum, gcd, isclose, log, prod

from arithmetic import tables


def crt_certificate(r, d):
    """Use integer coefficients for an exact test of the local covariance bound."""
    prime, mu = tables(r)
    primes = [p for p in range(3, r+1) if prime[p]]
    modulus = prod(primes)
    band = [a for a in range(d+1, r+1) if a % 2 and mu[a]]
    coeff = {a: mu[a]*(r+1-a) for a in band}
    local = [n for n in range(modulus) if gcd(n-2, modulus) == 1]
    values = [sum(v for a, v in coeff.items() if n % a == 0)
              for n in range(modulus)]
    actual = Fraction(sum((v*values[(n+2) % modulus])**2
                          for n, v in enumerate(values)), modulus)
    bound = Fraction(0)
    for a in band:
        for b in band:
            if 2*a <= r or 2*b <= r or gcd(a, b) != 1:
                continue
            weight = prod(Fraction(p-2, p*p) for p in primes if a*b % p == 0)
            bound += (coeff[a]*coeff[b])**2*weight
    assert actual >= bound > 0
    reduced = Fraction(sum(values[n]**2 for n in local), len(local))
    diagonal = sum(coeff[a]**2 * prod(Fraction(p-2, (p-1)**2)
                                     for p in primes if a % p == 0)
                   for a in band if 2*a > r)
    assert reduced >= diagonal > 0
    print('CRT R, D, odd period, second moment, lower bound:',
          r, d, modulus, actual, bound)


def window(x, r, d):
    assert 1 < d < r < x//2
    prime, mu = tables(x)
    logs = array('d', [0.0])
    logs.extend(log(n) for n in range(1, x+1))
    low = array('d', [0.0])*(x+1)
    diff = array('d', [0.0])*(x+1)
    hit = bytearray(x+1)
    for a in range(1, r+1):
        if not mu[a]:
            continue
        dst = low if a <= d else diff
        for n in range((x//(2*a)+1)*a, x+1, a):
            dst[n] += mu[a]*logs[n//a]
            if a > d:
                hit[n] = 1
    c = array('d', [0.0])*(x+1)
    u = array('d', [0.0])*(x+1)
    v = array('d', [0.0])*(x+1)
    for n in range(x//2+1, x+1):
        f = logs[n] if prime[n] else 0.0
        c[n] = low[n]*(low[n]+diff[n])/logs[n]-f
        u[n] = diff[n]**2/(4*logs[n])
        v[n] = (2*low[n]+diff[n])**2/(4*logs[n])-f
        assert u[n] >= 0 and v[n] > -1e-10
        assert abs(v[n]-u[n]-c[n]) < 1e-10
        if not hit[n]:
            assert u[n] == 0 and c[n] >= -1e-10
        if prime[n]:
            assert abs(c[n])+abs(u[n])+abs(v[n]) < 1e-10

    pairs = range(x//2+1, x-1)
    for m in pairs:
        if c[m]*c[m+2] < -1e-9:
            assert not prime[m] and not prime[m+2]
            assert hit[m] or hit[m+2]

    def corr(a, b):
        return fsum(a[m]*b[m+2] for m in pairs)

    cc, uu, vv = (corr(a, a) for a in (c, u, v))
    cu, uc = corr(c, u), corr(u, c)
    assert isclose(cc, vv-uu-cu-uc, abs_tol=1e-7)
    assert isclose(corr(v, u), uu+cu, abs_tol=1e-7)
    assert isclose(corr(u, v), uu+uc, abs_tol=1e-7)
    # Use exact integer powers for the semiprime range.
    semis = set()
    for p in range(2, x+1):
        if p**5 > x**2:
            break
        if p**3 <= x or not prime[p]:
            continue
        for q in range(x//(2*p)+1, (x-2)//p+1):
            if prime[q]:
                assert p > r and q > p and p*q not in semis
                assert abs(c[p*q]-logs[p*q]) < 1e-9
                semis.add(p*q)
    positive = fsum(max(0, c[m])*u[m+2] for m in pairs)
    negative = fsum(max(0, -c[m])*u[m+2] for m in pairs)
    source = fsum(c[m]*u[m+2] for m in semis)
    assert source <= positive+1e-8
    assert isclose(positive-negative, cu, abs_tol=1e-7)
    assert all(hit[m] and hit[m+2] and not prime[m] and not prime[m+2]
               for m in pairs if c[m]*u[m+2] < -1e-9)
    print('semiprime source, positive, negative divided by X:',
          *(round(z/x, 6) for z in (source, positive, negative)))
    for p in (3, 5, 7):
        marked = [c[m] for m in pairs if (m+2) % p == 0]
        assert all(not prime[m+2] for m in pairs if (m+2) % p == 0)
        pos = fsum(max(z, 0) for z in marked)
        neg = fsum(max(-z, 0) for z in marked)
        assert isclose(pos-neg, fsum(marked), abs_tol=1e-8)
        if p == 3:
            print('X, R, D, hits, negative ends, positive/X, negative/X:',
                  x, r, d, sum(hit), sum(z < -1e-10 for z in c),
                  round(pos/x, 6), round(neg/x, 6))
    print('CC, UU, VV, CU, UC divided by X:',
          *(round(z/x, 6) for z in (cc, uu, vv, cu, uc)))


if __name__ == '__main__':
    for r, d in ((11, 4), (13, 6), (17, 8)):
        crt_certificate(r, d)
    for args in ((10000, 10, 7), (100000, 17, 13), (200000, 21, 17),
                 (1000000, 31, 15)):
        window(*args)
