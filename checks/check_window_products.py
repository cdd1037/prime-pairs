"""Compare pair products, exact exponent relations and unique large divisors."""
from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement
from math import isqrt, prod

from arithmetic import prime_table
from check_shift_monoid import closure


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


def isolated_pairs(values):
    # Two different pairs with the same product cannot share an entry.
    first = {}
    isolated = set(values)
    for a, b in combinations_with_replacement(values, 2):
        pair = first.setdefault(a * b, (a, b))
        if pair != (a, b):
            isolated.difference_update((*pair, a, b))
    return isolated


def subtract_scaled(vector, scale, pivot):
    for i, value in pivot.items():
        new = vector.get(i, 0) - scale * value
        if new:
            vector[i] = new
        else:
            vector.pop(i, None)


def relations(columns):
    # Each zero reduction contributes one independent rational relation.
    # Keep its coefficients on the original columns, including its new index.
    pivots = {}
    isolated = set(columns)
    for n, exponents in columns.items():
        v = dict(exponents)
        rep = {n: 1}
        while v:
            p = max(v)
            if p not in pivots:
                pivots[p] = v, rep
                break
            basis, expansion = pivots[p]
            scale = Fraction(v[p], basis[p])
            subtract_scaled(v, scale, basis)
            subtract_scaled(rep, scale, expansion)
        else:
            assert rep[n] == 1
            reconstructed = {}
            for m, coefficient in rep.items():
                subtract_scaled(reconstructed, coefficient, columns[m])
            assert not reconstructed
            isolated.difference_update(rep)
    return len(pivots), isolated


def check(x):
    limit = 2 * x + 2
    prime = prime_table(limit)
    values = [p + 2 for p in range(x + 1, 2 * x + 1) if prime[p]]
    columns = {n: factors(n) for n in values}
    occurrences = Counter(q for col in columns.values() for q in col)
    private = {n for n, col in columns.items()
               if any(q * q > limit and occurrences[q] == 1 for q in col)}
    twins = {n for n in values if prime[n]}
    short = isolated_pairs(values)
    rank, unlimited = relations(columns)
    assert twins <= private <= unlimited <= short
    assert len(unlimited - private) <= 2 * sum(prime[:isqrt(limit) + 1])
    if x <= 200:
        for n in values:
            rest = {m: col for m, col in columns.items() if m != n}
            assert (n in unlimited) == (relations(rest)[0] < rank)
    if x == 10000:
        _, proper = closure([p + 2 for p in range(3, limit - 1) if prime[p]])
        u, v = 10009, 17185
        assert u in twins and v in private - twins
        assert columns[v] == {5: 1, 7: 1, 491: 1}
        assert [n for n in values if n % 491 == 0] == [v]
        for n in (u, v):
            assert not proper[n] and sum(columns[n].values()) % 2 == 1
        assert all(prod(q ** e for q, e in col.items()) == n
                   for n, col in columns.items())
    print(x, len(values), len(twins), len(private), len(unlimited), len(short))


if __name__ == "__main__":
    # Dependence need not be visible with two factors. 2^3 = 8.
    assert isolated_pairs([2, 8]) == {2, 8}
    assert relations({2: factors(2), 8: factors(8)}) == (1, set())
    assert isolated_pairs([9, 15, 25]) == set()
    print("X size prime private all_lengths pair_products")
    for window in (100, 200, 1000, 5000, 10000):
        check(window)
