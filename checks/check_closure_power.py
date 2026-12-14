"""Exact exceptional-cofactor bounds, finite CRT checks and fixed sources."""
from fractions import Fraction as F
from math import gcd, prod

from arithmetic import prime_table


def bad_operator(r, v):
    # For i>=1, 3**i is periodic modulo 35. For j>=1 so is r**j.
    # Keep j=0 separate, since r=5,7 need not be units.
    out = dict.fromkeys(v, F(0))
    for i in range(1, 13):
        for j in range(13):
            m = 3**i * r**j
            weight = F(1, m) / (1-F(1, 3**12))
            if j:
                weight /= 1-F(1, r**12)
            assert (3**12*m-m) % 35 == 0
            assert not j or (r**12*m-m) % 35 == 0
            for a in v:
                out[a] += weight * (v.get((m*a-2) % 35, 0) + v.get((m*a+2) % 35, 0))
    return out


def check_bad_rows():
    units = {a: F(1) for a in range(35) if gcd(a, 35) == 1}
    for r in (5, 7):
        first = bad_operator(r, units)
        second = bad_operator(r, first)
        v = {a: 1+first[a] for a in units}
        w = bad_operator(r, v)
        assert all(w[a] == first[a]+second[a] for a in units)
        assert max(second.values()) < F(94, 100)
        assert max(w[a]/v[a] for a in units) < F(98, 100)
        print('other prime, maximum of B^2 1, weighted row bound',
              r, max(second.values()), max(w[a]/v[a] for a in units))
    for a in range(1, 5):
        total = sum(F(1, 3**i) for i in range(1, 5) for h in (-2, 2)
                    if (3**i*a-h) % 5) / (1-F(1, 3**4))
        assert total <= F(7, 8)
    assert F(7, 8) + F(1, 10) < F(98, 100)


def check_columns(both, missing):
    primes = (3, 5, 7, 11)
    modulus = prod(primes)
    bases = set(primes) - {missing}
    signs = (-2, 2) if both else (2,)
    units = [a for a in range(modulus) if gcd(a, modulus) == 1]
    allowed = {a for a in units if all((a+h) % missing for h in signs)}
    witnesses = {r for r in bases
                 if len({pow(r, i, missing) for i in range(missing-1)}) == missing-1}
    assert witnesses
    for b in allowed:
        h, = [h for h in signs if not both or (b+h) % 3 == 0]
        d = gcd(b+h, modulus)
        assert d % missing
        ds = [r for r in bases if d % r == 0]
        count = prod(r-1 for r in ds)
        assert F(count, d)*prod(F(r, r-1) for r in ds) == 1
        for m in (d, 5*d, 3*d, 7*d):
            if gcd(m, modulus) != d:
                continue
            sols = {a for a in units if (m*a-b-h) % modulus == 0}
            assert len(sols) == count
            for r in witnesses.intersection(ds):
                e = next(i for i in range(missing-1)
                         if (-2*m*r**i-b-h) % missing == 0)
                moved = m*r**e
                assert gcd(moved, modulus) == d
                assert (b+h)*pow(moved, -1, missing) % missing == (-2) % missing
                assert not any((moved*a-b-h) % modulus == 0 for a in allowed)
    print('column sample', both, missing, len(allowed))


def generated_by_five(limit, prime):
    # Least set containing 5 and closed under forming prime n-2
    # from any product n of at least two members, repetitions allowed.
    reached = {5}
    for n in range(9, limit+3, 2):
        if not prime[n-2] or prime[n]:
            continue
        residue = n
        for q in reached:
            while residue % q == 0:
                residue //= q
            if residue == 1:
                break
        if residue == 1:
            reached.add(n-2)
    return reached


def check_sources(limit, prime):
    # Independently descend by proper prime factors.
    absent = {3}
    generated = {5}
    for p in range(5, limit+1, 2):
        if not prime[p] or prime[p+2]:
            continue
        n = p+2
        factors = set()
        d = 3
        while d*d <= n:
            if n % d == 0:
                factors.add(d)
                while n % d == 0:
                    n //= d
            d += 2
        if n > 1:
            factors.add(n)
        if factors & absent:
            absent.add(p)
        if factors <= generated:
            generated.add(p)
    assert generated == generated_by_five(limit, prime)
    assert not generated & absent
    assert {p for p in generated if prime[p+2]} == {5}
    block = {p for p in range(3, limit+1, 2) if prime[p] and p not in absent}
    assert all(p % 3 == 2 for p in block)
    print('limit, generated, missed 3, twin starts in missed',
          limit, len(generated), len(block), sum(prime[p+2] for p in block))


if __name__ == '__main__':
    check_bad_rows()
    check_columns(False, 3)
    check_columns(True, 5)
    flags = prime_table(1_000_002)
    for limit in (100_000, 1_000_000):
        check_sources(limit, flags)
