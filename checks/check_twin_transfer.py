"""Exact interval/CRT identities and finite sums for the U-to-V stopping test."""
from array import array
from fractions import Fraction
from math import comb, fsum, gcd, isclose, isqrt, lcm, log

from arithmetic import tables


def liouville(x, primes):
    values = array('b', [1]) * (x+1)
    for p in range(2, x+1):
        if primes[p]:
            v = p
            while v <= x:
                for n in range(v, x+1, v):
                    values[n] *= -1
                v *= p
    return values


def window(x, r, d, y):
    assert 1 < d < r and r*r < x//2
    prime, mu = tables(x)
    lam = liouville(x, prime)
    logs = array('d', [0.0])
    logs.extend(log(j) for j in range(1, x+1))
    band = [a for a in range(d+1, r+1) if mu[a] and gcd(a, 6) == 1]
    gamma = sum(Fraction(1, sum(gcd(i, 6*a) == 1 for i in range(6*a))) for a in band)
    assert gamma > 0
    mult = array('I', [0]) * (x+1)
    left = x//2+1
    right = x-2
    for a in band:
        for m in range((left+a-1)//a*a, right+1, a):
            if m % 6 == 5:
                mult[m] += 1
    # Integer numerator of the disturbance before division by gamma.
    perturb = array('i', [0]) * (x+1)
    for m in range(left, right+1):
        if mult[m]:
            assert not prime[m] and m % 6 == 5
            perturb[m] = -lam[m+2]*mult[m]
    for e in range(1, r*r+1):
        direct = sum(perturb[n-2] for n in range((left+2+e-1)//e*e, x+1, e))
        via_crt = 0
        for a in band:
            if gcd(6*a, e) != 1:
                continue
            # n=e*k=1 mod 6, n=2 mod a. Recompute the class independently.
            modulus = 6*a
            b = 1+6*pow(6, -1, a)
            residue = (b*pow(e, -1, modulus)) % modulus
            assert gcd(residue, modulus) == 1
            lo = (left+2+e-1)//e
            first = lo+(residue-lo) % modulus
            via_crt -= lam[e]*sum(lam[k] for k in range(first, x//e+1, modulus))
        assert direct == via_crt, (x, e, direct, via_crt)
    # Reverse condition e | m-2.  Work with n=m+2 itself, including 3 | e.
    trials = 0
    for a in band:
        for e in range(1, isqrt(isqrt(x))+1):
            trials += 1
            start = left+2
            direct = [n for n in range(start+(2-start)%a, x+1, a)
                      if n%6 == 1 and (n-4)%e == 0]
            if e%2 == 0 or gcd(a, e) != 1:
                assert not direct
                continue
            modulus = lcm(6*a, e)
            b = 1+6*pow(6, -1, a)
            g = gcd(6*a, e)
            residue = (b+6*a*((4-b)//g*pow(6*a//g, -1, e//g))) % modulus
            assert gcd(residue, modulus) == 1
            seq = range(start+(residue-start)%modulus, x+1, modulus)
            assert direct == list(seq)
            assert sum(lam[n] for n in direct) == sum(lam[n] for n in seq)
    print('Reverse CRT cases:', trials)
    small = [p for p in range(2, y+1) if prime[p]]
    for h in range(1, len(small)+2):
        for k in range(len(small)+1):
            approx = sum((-1)**i * comb(k, i) for i in range(1, h+1))
            assert abs(int(k > 0)+approx) <= comb(k, h+1)
    lower = array('d', [0.0])*(x+1)
    diff = array('d', [0.0])*(x+1)
    for a in range(1, r+1):
        if not mu[a]:
            continue
        dst = lower if a <= d else diff
        for n in range((left+a-1)//a*a, x+1, a):
            dst[n] += mu[a]*logs[n//a]

    by_least = {p: [] for p in small}

    def row(m):
        n = m+2
        f = prime[n]*logs[n]
        u = diff[n]**2/(4*logs[n])
        k = lower[n]*(lower[n]+diff[n])/logs[n]
        v = (2*lower[n]+diff[n])**2/(4*logs[n])-f
        assert isclose(v-u, k-f, abs_tol=1e-10)
        if prime[n]:
            assert abs(u)+abs(v) < 1e-10
        t = perturb[m]/float(gamma)
        c = lower[m]*(lower[m]+diff[m])/logs[m]-prime[m]*logs[m]
        factors = [p for p in small if n % p == 0]
        hit = bool(factors)
        if hit:
            assert not prime[n]
            by_least[factors[0]].append(t*v)
        h = 2
        errors = 0
        for i, p in enumerate(factors):
            sign_sum = sum((-1)**j * comb(i, j) for j in range(h))
            errors += abs(int(i == 0)-sign_sum)
        assert errors <= comb(len(factors), h+1)
        return (t*u, t*v, t*k, mult[m]*f/float(gamma),
                abs(t*(v-u)), t*v*hit, t*v*(not hit), c*v, (c+t)*v,
                t*(v-u)*(not hit), abs(t*(v-u))*(not hit))

    rows = [row(m) for m in range(left, right+1) if mult[m]]
    du, dv, dk, main, norm, short, rough, original, changed, rough_signed, rough_abs = map(fsum, zip(*rows))
    assert isclose(dv-du, dk-main, abs_tol=1e-7)
    assert isclose(short+rough, dv, abs_tol=1e-7)
    assert isclose(changed-original, dv, abs_tol=1e-7)
    assert isclose(fsum(fsum(bucket) for bucket in by_least.values()), short, abs_tol=1e-7)
    assert rough_abs+1e-7 >= abs(rough_signed)
    assert norm+1e-7 >= abs(dv-du)
    print('X R D y, active rows, CRT moduli:', x, r, d, y, len(rows), r*r)
    print('DU, DV, DK, prime term, absolute error / window length:',
          *(round(z/(right-left+1), 6) for z in (du, dv, dk, main, norm)))


if __name__ == '__main__':
    for args in ((10000, 10, 4, 5), (100000, 17, 7, 7),
                 (200000, 21, 9, 11), (1000000, 31, 13, 13)):
        window(*args)
