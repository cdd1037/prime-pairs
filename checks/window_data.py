"""Shared integer operations for finite shifted-prime windows."""
from collections import Counter


def factors(n):
    out = Counter()
    d = 2
    while d * d <= n:
        while n % d == 0:
            out[d] += 1
            n //= d
        d += 1
    if n > 1:
        out[n] += 1
    return out


def monoid_closure(generators, limit):
    """A proper product is a generator times an earlier nonunit member."""
    generators = sorted(set(generators))
    if not generators or generators[0] < 2 or generators[-1] > limit:
        raise ValueError("expected nonempty generators in [2, limit]")
    member = bytearray(limit + 1)
    member[1] = 1
    for g in generators:
        member[g] = 1
    proper = bytearray(limit + 1)
    for m in range(2, limit // generators[0] + 1):
        if member[m]:
            for g in generators:
                if g * m > limit:
                    break
                member[g * m] = proper[g * m] = 1
    return member, proper


def private_large_factors(columns, limit):
    """Map n to its prime above sqrt(limit) occurring in no other column."""
    occurrences = Counter(q for col in columns.values() for q in col)
    return {n: q for n, col in columns.items() for q in col
            if q * q > limit and occurrences[q] == 1}
