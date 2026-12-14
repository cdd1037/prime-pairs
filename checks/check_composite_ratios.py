"""Exact witnesses and finite identities. No test of asymptotic comparison."""
from fractions import Fraction
from itertools import product
from math import comb, gcd, prod

from arithmetic import prime_table


LIMIT = 7 * 9 * 2310  # largest product in the complete residue tests
PRIME = prime_table(LIMIT)
OMEGA = [0] * (LIMIT + 1)
for p in range(2, LIMIT + 1):
    if PRIME[p]:
        power = p
        while power <= LIMIT:
            for n in range(power, LIMIT + 1, power):
                OMEGA[n] += 1
            power *= p


def lam(n):
    return (-1) ** OMEGA[n]


def witness(x, h, d, pairs, goal):
    ratio = Fraction(1)
    for a, b in pairs:
        for n in (a, b):
            assert x < n - h <= 2*x and PRIME[n-h]
            assert n % d == 0 and OMEGA[n] >= 3 and lam(n) == -1
        ratio *= Fraction(a, b)
    assert ratio == goal
    print(f"X={x}, shift={h}, D={d}: {len(pairs)} ratios give {ratio}")


def check_filters():
    # Each entry is a tuple of exact prime powers from a divisor D.
    for powers in ((), (3,), (9,), (8, 5), (9, 25, 7)):
        d = prod(powers)
        for n in range(1, 3500):
            indicator = 0
            for bits in product((0, 1), repeat=len(powers)):
                ok = all(n % q for bit, q in zip(bits, powers) if bit)
                indicator += (-1)**sum(bits) * ok
            for sign in (-1, 1):
                assert indicator*(1+sign*lam(n)) == 2*(n % d == 0 and lam(n) == sign)


def check_overlap():
    # The first case has forbidden classes at prime divisors of the shift.
    for h, d, a, b in ((2, 9, 5, 7), (1, 2, 2, 3), (6, 5, 7, 7), (5, 9, 2, 3)):
        primes = (2, 3, 5, 7, 11)
        w = prod(primes)
        count = 1
        for p in primes:
            roots = sum((a*d*t-h)*(b*d*t-h) % p == 0 for t in range(p))
            assert roots <= 2 and roots < p
            count *= p - roots
        hits = 0
        for t in range(1, w+1):
            n = (a*d*t-h)*(b*d*t-h)
            bad = sum(n % p == 0 for p in primes)
            hits += gcd(n, w) == 1
            for r in range(1, 5):
                approx = sum((-1)**i * comb(bad, i) for i in range(r))
                assert abs(approx - (bad == 0)) <= comb(bad, r)
            for sign in (-1, 1):
                assert (lam(t) == sign*lam(a*d)) == (lam(a*d*t) == lam(b*d*t) == sign)
        assert count == hits


def check_character():
    # Square distances, using exact fourth roots of unity as test values.
    for a, b, u, z in product((1, -1, 1j, -1j), repeat=4):
        loss = 2 - (z.conjugate()*u*(a+b)).real
        assert loss >= (2 - 2*(a*b.conjugate()).real)/4


if __name__ == "__main__":
    values = [p+2 for p in range(101, 201) if PRIME[p]]
    assert [n for n in values if n % 17 == 0] == [153] and OMEGA[153] == 3
    witness(35, 2, 3, [(45, 63)], Fraction(5, 7))
    witness(10_000, 2, 9, [(16965, 10179), (14931, 10665), (15939, 10143),
                            (16983, 10989), (19683, 12393)], 9)
    witness(3000, 1, 2, [(4680, 3120), (5690, 3414), (5520, 3450)], 4)
    check_filters()
    check_overlap()
    check_character()
