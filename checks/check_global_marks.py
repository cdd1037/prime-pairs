"""Finite checks for one marking across dyadic cuts and its divisibility cost."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import isqrt

from arithmetic import prime_table
from check_gap_relocation import relocate


def band(n):
    return (n-1).bit_length()-1


def factors(n):
    result = []
    for p in range(2, isqrt(n)+1):
        while n % p == 0:
            result.append(p)
            n //= p
    if n > 1:
        result.append(n)
    return tuple(result)


def charged(chosen, limit):
    # Compute all conflicts without primality tests or factorizations.
    hit = bytearray(limit+1)
    for d in chosen:
        for n in range(2*d, limit+1, d):
            hit[n] = 1
    return {n for n in chosen if hit[n]}


def check(first, stop, primes, chosen):
    start, limit = 1 << first, 1 << stop
    assert min(chosen) >= 2 and max(chosen) <= limit
    assert not any(n <= start for n in chosen ^ primes)
    assert not any(n+2 in chosen for n in chosen if n+2 > start)
    twins = {p for p in primes if p+2 in primes and p+2 > start}
    assert all(band(p) == band(p+2) and p+4 not in primes for p in twins)
    missing, added = primes - chosen, chosen - primes
    hit = charged(chosen, limit)
    assert hit <= added
    assert not charged(chosen-hit, limit)
    hidden = added-hit
    words = set()
    for n in sorted(hidden):
        word = factors(n)
        assert len(word) >= 2 and all(p in missing and band(p) < band(n) for p in word)
        assert all(word[:k] not in words for k in range(2, len(word)))
        words.add(word)

    pairs, lost, extra, bad = [Counter(map(band, group))
                               for group in (twins, missing, added, hit)]
    t = m = d = h = squares = Fraction(0)
    for j in range(first, stop):
        w = Fraction(1, 1 << j)
        t += w*pairs[j]
        d += w*(abs(lost[j]-extra[j])+bad[j])
        h += w*(extra[j]-bad[j])
        if m <= 1:
            assert 2*h <= m*m+squares
        m += w*lost[j]
        squares += w*w*lost[j]
        assert t <= m <= d+h
        u = min(t, Fraction(1, 2))
        assert d >= u-u*u
        if t <= 1:
            assert 2*(t-d) <= t*t+min(t, Fraction(1, start))*t
    return t, d, len(added), len(hit)


def small():
    # Exhaust all admissible labelings of (8, 16].
    flags = prime_table(16)
    primes = {p for p in range(2, 17) if flags[p]}
    feasible = 0
    for size in range(9):
        for tail in combinations(range(9, 17), size):
            chosen = {2, 3, 5, 7, *tail}
            if any(n+2 in chosen for n in chosen if n+2 > 8):
                continue
            check(3, 4, primes, chosen)
            feasible += 1
    print('feasible labels through 16:', feasible)

    flags = prime_table(128)
    primes = {p for p in range(2, 129) if flags[p]}
    starts = {p for p in primes if p > 8 and p+2 in primes}
    assert {n for n in range(9, 129) if not flags[n] and
            all(n % p for p in (2, 3, 5, 7))} == {121}
    for insert in (set(), {121}):
        t, d, added, bad = check(3, 7, primes, (primes-starts) | insert)
        assert (t, d, added, bad) == (Fraction(23, 64), Fraction(23-len(insert), 64),
                                     len(insert), 0)
        print('through 128: T, cost, added, charged', t, d, added, bad)

    # A chain, a square, and branches sharing a prime factor.
    flags = prime_table(2048)
    primes = {p for p in range(2, 2049) if flags[p]}
    starts = {p for p in primes if p > 8 and p+2 in primes}
    chosen = (primes-starts) | {121, 187, 1331}
    chosen -= {n for n in primes if any(abs(n-a) == 2 for a in (121, 187, 1331))}
    assert charged(chosen, 2048) == {1331}
    check(3, 11, primes, chosen)


def joined(first, stop):
    flags = prime_table(1 << stop)
    primes = {n for n in range(2, (1 << stop)+1) if flags[n]}
    chosen = primes.copy()
    w = 6
    for j in range(first, stop):
        x = 1 << j
        old = {p for p in primes if x < p <= 2*x}
        moves, _ = relocate(x, old, w, 4, x//4)
        assert len(set(moves.values())) == len(moves)
        for p, n in moves.items():
            assert not flags[n] and (n-p) % w == 0
            assert (p-1)//(x//4) == (n-1)//(x//4)
        chosen.difference_update(moves)
        chosen.update(moves.values())
    t, d, added, bad = check(first, stop, primes, chosen)
    assert added == sum(p+2 in primes for p in primes if p > 1 << first)
    assert d <= t
    print('joined', first, stop, 'T, cost, added, charged', t, d, added, bad)


if __name__ == '__main__':
    small()
    joined(10, 21)
    joined(15, 20)
