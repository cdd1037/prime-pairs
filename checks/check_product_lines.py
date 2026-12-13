"""Compare product lines with direct factorization, independently of asymptotic inputs."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import gcd, isqrt, prod

from arithmetic import floor_power, prime_table


def check_extremes():
    # Once the first set is fixed, enumerate every placement of the second.
    for k in range(9):
        for m in range(k+1):
            for n in range(k+1):
                hits = {sum(i < m for i in selected)
                        for selected in combinations(range(k), n)}
                assert hits == set(range(max(0, m+n-k), min(m, n)+1))


def ordinary_lines(x, y, wheel, sign, prime):
    """Yield both large cofactor labels at every admissible position."""
    assert sign in (1, -1) and x % 4 == 0 and 2*y*y < x
    t = 2 if sign == 1 else 3*x//2
    z = floor_power(x, 1, 3)
    factors = [p for p in range(z+1, y+1) if prime[p]]
    wheel_primes = [l for l in range(2, wheel+1) if prime[l] and wheel % l == 0]
    assert prod(wheel_primes) == wheel and wheel_primes[-1] <= z
    per_period = prod(l-1-int(t % l != 0) for l in wheel_primes)
    lo = x//2+1
    hi = x-2 if sign == 1 else x-1
    small = [p for p in factors if p <= y and t % p]
    for r in small:
        for p in small:
            if p == r:
                continue
            # s advances by p, q advances by sign*r.
            s0 = (-sign*t*pow(r, -1, p)) % p
            q0 = (sign*r*s0+t)//p
            assert p*q0-sign*r*s0 == t
            assert sum(gcd((s0+p*j)*(q0+sign*r*j), wheel) == 1
                       for j in range(wheel)) == per_period
            pairs = []
            for j in range((lo-r*s0+r*p-1)//(r*p), (hi-r*s0)//(r*p)+1):
                s, q = s0+p*j, q0+sign*r*j
                m, n = r*s, p*q
                assert sign*m+t == n and s > y and q > y
                if gcd(s*q, wheel) != 1:
                    assert not (prime[s] and prime[q])
                    continue
                pairs.append((s, q))
            if pairs:
                yield r, p, tuple(pairs)


def check(x, y, wheel):
    assert x % 4 == 0 and 2*y*y < x
    prime = prime_table(x)
    z = floor_power(x, 1, 3)
    factors = [p for p in range(z+1, isqrt(x)+1) if prime[p]]
    assert all(gcd(p, wheel) == 1 for p in factors)
    # Sieve by the small factor, without using the linear parameterization.
    semis = {}
    for r in factors:
        for m in range(max(r*r, (x//(2*r)+1)*r), x+1, r):
            if prime[m//r]:
                assert m not in semis
                semis[m] = r

    for sign, t in ((1, 2), (-1, 3*x//2)):
        full = {m for m in semis if sign*m+t in semis}
        inside = {m for m in full if max(semis[m], semis[sign*m+t]) <= y}
        special = {m for m in inside if t % semis[m] == 0 or t % semis[sign*m+t] == 0}
        assert all(semis[m] == semis[sign*m+t] for m in special)
        actual, marginals = set(), Counter()
        baseline = covariance = F(0)
        for r, p, pairs in ordinary_lines(x, y, wheel, sign, prime):
            flags = [(prime[s], prime[q]) for s, q in pairs]
            for s, q in pairs:
                if prime[s] and prime[q]:
                    assert r*s not in actual
                    actual.add(r*s)
            k = len(flags)
            a, b = map(sum, zip(*flags))
            hits = sum(u*v for u, v in flags)
            lower, upper = max(0, a+b-k), min(a, b)
            assert lower <= hits <= upper
            centered = F(sum((k*u-a)*(k*v-b) for u, v in flags), k*k)
            assert hits == F(a*b, k)+centered
            baseline += F(a*b, k)
            covariance += centered
            marginals.update(lines=1, slots=k, left=a, right=b,
                             lower=lower, upper=upper)
        assert actual == inside-special
        assert len(actual) == baseline+covariance
        assert 0 <= marginals['lower'] < len(actual) <= marginals['upper']
        assert len(inside) < len(full)
        print(f"X={x} t={t} Y={y} W={wheel}: full={len(full)} "
              f"regular={len(actual)} shared={len(special)} {dict(marginals)} "
              f"baseline={float(baseline):.6f} centered={float(covariance):+.6f}")
        yield (len(full), len(actual), len(special), marginals['lower'],
               marginals['upper'], round(1000*baseline))


if __name__ == "__main__":
    check_extremes()
    # Full, regular, exceptional, minimum, maximum, baseline in thousandths.
    assert list(check(10**6, 300, 6)) == [
        (1470, 421, 0, 167, 759, 444076), (3844, 1042, 0, 138, 1876, 915829)]
    assert list(check(1_010_000, 300, 6)) == [
        (1482, 422, 0, 161, 766, 445354), (4008, 1040, 228, 132, 1770, 869672)]
    assert list(check(10**7, 320, 6)) == [
        (11064, 302, 0, 0, 960, 360236), (29426, 792, 0, 0, 2056, 697953)]
