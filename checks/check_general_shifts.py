"""Finite tests for the projected matrix and the shift-selection rule."""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import gcd, prod

from arithmetic import prime_table


def select(b, shifts, core, modulus):
    for divisor in (core, modulus):
        for h in shifts:
            if gcd(b+h, divisor) > 1:
                return (h,)
    return shifts


def unit_powers(p, modulus):
    # Sum 1/p^i for i >= 1 by residue class, without cutting off the tail.
    powers = {}
    x, i = p % modulus, 1
    while x not in powers:
        powers[x] = i
        x, i = x*p % modulus, i+1
    assert x == p % modulus and powers[1] == len(powers)
    period = len(powers)
    return {x: Fraction(p**(period-i), p**period-1) for x, i in powers.items()}


def projected_matrix(shifts, exceptional, t):
    core = prod(exceptional)
    modulus = core*t
    assert gcd(t, core*prod(shifts)) == 1
    units = [b for b in range(modulus) if gcd(b, modulus) == 1]
    columns, next_step = {}, {}
    for b in units:
        col = columns[b] = defaultdict(Fraction)
        h = next((h for h in shifts if gcd(b+h, core) > 1), None)
        if h is None or (b+h) % t == 0:
            continue
        d = gcd(b+h, core)
        reduced = modulus//d
        # Distribution of m mod R/d when rad(m) = d.
        mass = {1: Fraction(1)}
        for p in exceptional:
            if d % p == 0:
                updated = defaultdict(Fraction)
                portions = unit_powers(p, reduced)
                for x, wx in mass.items():
                    for y, wy in portions.items():
                        updated[x*y % reduced] += wx*wy
                mass = updated
        for a in units:
            col[a] = mass.get((b+h)*pow(a, -1, reduced) % reduced, Fraction(0))
        assert sum(col.values()) == 1
        # CRT construction from the proof. The chosen transition has positive mass.
        a = next(a for a in units if (a-b) % d == 0 and (a-b-h) % reduced == 0)
        assert col[a] > 0 and (a+h) % d == 0
        next_step[b] = a
    longest = 0
    for b in units:
        seen = set()
        while columns[b]:
            assert b not in seen
            seen.add(b)
            b = next_step[b]
        longest = max(longest, len(seen))
    assert longest < len(shifts)*t
    return len(units), longest


def check_lift(shifts, exceptional, t, extra):
    core, small = prod(exceptional), prod(exceptional)*t
    modulus = small*extra
    for a in range(modulus):
        if gcd(a, modulus) != 1:
            continue
        for m in range(2, 121):
            if any(m % p == 0 for p in (t, extra)):
                continue
            rest = m
            for p in exceptional:
                while rest % p == 0:
                    rest //= p
            if rest != 1:
                continue
            projected = set()
            for h in shifts:
                b = (m*a-h) % modulus
                if gcd(b, modulus) != 1 or h not in select(b, shifts, core, modulus):
                    continue
                assert select(b % small, shifts, core, core) == (h,)
                assert b % small not in projected
                projected.add(b % small)


def check_selection():
    # A large shifted neighbor divisible by a small prime is composite.
    primes = prime_table(11000)
    cases = ((2,), (-6, 6), (6, -6, 12, -12), (35, -35), (4, -10, 18))
    count = 0
    for shifts in cases:
        for p in range(101, 10001):
            if not primes[p] or all(primes[p+h] for h in shifts):
                continue
            choices = select(p, shifts, 5*7, 2*3*5*7*11)
            assert any(not primes[p+h] for h in choices)
            count += 1
    return count


def main():
    families = ((2,), (-2, 2), (6, -6), (10, -10), (-70, 70),
                (6, -6, 12, -12), (1, -1), (4, -10, 18), (-2, 6, 10, -8))
    primes = (2, 3, 5, 7, 11, 13, 17, 19)
    cases = columns = longest = 0
    for size in range(3):
        for exceptional in combinations(primes[:5], size):
            for shifts in families:
                t = next(p for p in primes if p not in exceptional and prod(shifts) % p)
                n, length = projected_matrix(shifts, exceptional, t)
                cases += 1
                columns += n
                longest = max(longest, length)
    for shifts in families:
        check_lift(shifts, (3, 5), 11, 7)
    print('matrices, columns, longest path to zero column', cases, columns, longest)
    print('nonterminal selection cases', check_selection())


if __name__ == '__main__':
    main()
