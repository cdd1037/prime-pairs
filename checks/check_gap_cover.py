"""Exact gap coverage, nonnegative errors and optimal forbidden-pair costs."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial

from arithmetic import prime_table


def gap_table(x, anchors, prime):
    """Use the factorial marker before consulting the prime labels for verification."""
    size = len(anchors)
    assert size > 2*x and max(anchors) - min(anchors) < x*x
    gaps = Counter(b - a for a, b in combinations(sorted(anchors), 2))
    assert sum(gaps.values()) * 2 == size * (size - 1)
    incidence = {d: [] for d in gaps}
    interval = range(x + 1, 2*x + 1)
    for n in interval:
        for d in range(n, max(gaps) + 1, n):
            if d in incidence:
                incidence[d].append(n)
    marker = factorial(x)**3
    rows = []
    coverage = Counter()
    mixed = 0
    for d, labels in incidence.items():
        if not labels:
            continue
        hit = int(marker % d != 0)
        amount = 2 * gaps[d]
        for n in labels:
            coverage[n] += amount
        assert hit == sum(prime[n] for n in labels)
        assert not hit or len(labels) == 1
        mixed += len(labels) > 1
        rows.append((amount, labels, hit))
    assert mixed
    unit = {n: F(n, size*(size-n)) for n in interval}
    costs = {n: coverage[n]*unit[n] for n in interval}
    for n in interval:
        by_residue = Counter(r % n for r in anchors)
        squares = sum(v*v for v in by_residue.values())
        assert coverage[n] == squares - size
        assert costs[n] == 1 + F(n*squares - size*size, size*(size-n)) >= 1

    def energy(weights):
        total = Counter()
        for amount, labels, hit in rows:
            residual = hit - sum(weights[n] for n in labels)
            for n in labels:
                total[n] += amount * residual**2
        value = sum(total[n]*unit[n] for n in interval)
        if min(weights.values()) >= 0:
            assert value >= sum(costs[n]*(weights[n]-prime[n])**2 for n in interval)
        return value

    return costs, energy


def check():
    x, y = 500, 128_000
    prime = prime_table(2*y + 2)
    anchors = [r for r in range(y+1, 2*y+1) if r % 15 == 7 and prime[r]]
    assert len(anchors) == 1313
    assert all(not prime[r-2] and not prime[r+2] for r in anchors)
    costs, energy = gap_table(x, anchors, prime)
    truth = {n: int(prime[n]) for n in costs}
    primes = [n for n in costs if truth[n]]
    assert len(primes) == 73 and energy(truth) == 0
    assert energy({n: F(n % 7, 4) for n in costs}) > 0
    # Negative weights cannot repair a missing prime, even with composite support.
    signed = {n: (truth[n] if truth[n] else (-1)**n) for n in costs}
    signed[521] = 0
    assert energy(signed) >= costs[521]
    pairs = [(p, p+2) for p in primes if truth.get(p+2)]
    assert len(pairs) == 11
    for name, edges in (
        ("twins", pairs),
        ("sum-1500", [(p, 1500-p) for p in primes if p <= 750 and truth.get(1500-p)]),
        ("sum-1618", [(p, 1618-p) for p in primes if p <= 809 and truth.get(1618-p)]),
    ):
        assert len(set(n for edge in edges for n in edge)) == sum(len(set(e)) for e in edges)
        removed = {min(edge, key=costs.get) for edge in edges}
        model = {n: truth[n] * (n not in removed) for n in costs}
        optimum = sum(min(costs[a], costs[b]) for a, b in edges)
        assert all(model[a]*model[b] == 0 for a, b in edges)
        assert energy(model) == optimum >= len(edges)
        assert optimum - len(edges) <= sum(costs[p]-1 for p in primes)
        print(f"{name}: edges={len(edges)}, minimum={float(optimum):.6f}")
    assert (809, 809) in edges
    assert min(sum(costs[n] for n in choice) for choice in product(*pairs)) == sum(
        min(costs[a], costs[b]) for a, b in pairs)
    # Control: a family of nearby gaps may survive deleting both twin endpoints.
    safe = [p for p in primes if not prime[p-2] and not prime[p+2]]
    other = [(a, b) for a, b in combinations(safe, 2) if b-a in (2, 6, 12, 18)]
    assert other and all(b-a != 2 for a, b in other)
    print("safe non-target edges", len(other))


if __name__ == "__main__":
    check()
