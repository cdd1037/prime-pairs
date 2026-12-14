"""Finite span certificates, local factors, gap identities and prime subsets."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, pairwise
from math import ceil, log, prod

from arithmetic import prime_table


GAPS = (2, 4, 30)
SMALL = [p for p, flag in enumerate(prime_table(70)) if flag]


def feasible(k, diameter, moduli):
    """An admissible 30*S exists iff some choices leave at least k positions."""
    masks = [[sum(1 << i for i in range(a, diameter + 1, p))
              for a in range(p)] for p in moduli]

    def visit(bits, t):
        if bits.bit_count() < k:
            return False
        if t == len(masks):
            return True
        choices = {bits & mask for mask in masks[t]}
        if 0 in choices:  # An already missing residue dominates further deletions.
            return visit(bits, t + 1)
        return any(visit(bits ^ removed, t + 1) for removed in choices)

    return visit((1 << (diameter + 1)) - 1, 0)


def factor(h):
    # All calls use even h with prime factors at most 70.
    assert h > 0 and h % 2 == 0
    result = Fraction(1)
    for p in SMALL:
        if h % p == 0:
            if p > 2:
                result *= Fraction(p - 1, p - 2)
            while h % p == 0:
                h //= p
    assert h == 1
    return result


def certificates():
    assert factor(2) == factor(4) == 1
    assert factor(30) == factor(462) == Fraction(8, 3)
    for k, diameter, residues in [
        (50, 70, [1, 9, 8, 9, 15, 11, 21, 11, 20, 1, 21, 26]),
        (38, 51, [3, 10, 4, 4, 5, 7, 3, 7, 17]),
    ]:
        moduli = [p for p in SMALL if 7 <= p <= k]
        avoid = list(zip(moduli, residues, strict=True))
        shifts = [30*i for i in range(diameter + 1)
                  if all(i % p != a for p, a in avoid)]
        assert len(shifts) == k
        assert all(len({h % p for h in shifts}) < p for p in SMALL)
        diffs = {b-a for a, b in combinations(shifts, 2)}
        assert diffs == set(range(30, 30*diameter + 1, 30))
        assert feasible(k, diameter, moduli)
        assert not feasible(k, diameter-1, moduli)
        classes = {factor(h) for h in diffs}
        assert classes == {factor(30)} | {factor(30*p) for p in SMALL if 7 <= p <= diameter}
        print(k, 'minimum span', shifts[-1], 'local factors', len(classes))
    wheel = prod(p for p in SMALL if p <= 47)
    assert all(factor(wheel*j) == factor(wheel) for j in range(1, 50))


def edges(vertices, h):
    return {p for p in vertices if p+h in vertices}


def verify_flux(vertices, cutoff):
    ordered = sorted(vertices)
    counts = Counter(b-a for a, b in pairwise(ordered))
    delta = int(ordered[-1] % 3 == 1) - int(ordered[0] % 3 == 1)
    left = len(edges(vertices, 2)) - len(edges(vertices, 4))
    signed = {g: n * ((g % 6 == 4) - (g % 6 == 2))
              for g, n in counts.items() if g > 4}
    assert left == delta + sum(signed.values())
    error = left - delta - sum(v for g, v in signed.items() if g <= cutoff)
    assert abs(error) * cutoff <= ordered[-1] - ordered[0]


def erase(vertices, h):
    protected = set()
    for d in GAPS:
        if d != h:
            for p in edges(vertices, d):
                protected.update((p, p+d))
    removed = set()
    conflicts = 0
    for p in edges(vertices, h):
        unprotected = {p, p+h} - protected
        if not unprotected:
            conflicts += 1
        removed.update(unprotected or {p})
    kept = vertices - removed
    assert not edges(kept, h)
    loss = sum(len(edges(vertices, d) - edges(kept, d)) for d in GAPS if d != h)
    assert loss <= 4*conflicts
    return kept


def optimal_loss(vertices, h, d):
    """For {h,d}={2,4}, components of d-edges linked by h have path order."""
    starts = edges(vertices, d)
    step = h+d
    loss = 0
    for p in starts:
        if p-step in starts:
            continue
        size = 1
        while p+size*step in starts:
            size += 1
        loss += size // 2
    # Independent check by DP, conditioning on inclusion of the last vertex.
    skip = take = 0
    for a, b in pairwise(sorted(vertices)):
        best = max(skip, take)
        take = skip if b-a == h else max(skip, take + (b-a == d))
        skip = best
    assert loss == len(starts) - max(skip, take)
    return loss


if __name__ == '__main__':
    certificates()
    for x in (10_000, 100_000, 1_000_000):
        prime = prime_table(2*x)
        vertices = {p for p in range(x+1, 2*x+1) if prime[p]}
        cutoff = ceil(log(x)**3)
        verify_flux(vertices, cutoff)
        print(x, 'original', [len(edges(vertices, h)) for h in GAPS])
        print('optimal loss (erase 2, erase 4)', optimal_loss(vertices, 2, 4),
              optimal_loss(vertices, 4, 2))
        for h in GAPS:
            kept = erase(vertices, h)
            verify_flux(kept, cutoff)
            print('erase', h, [len(edges(kept, d)) for d in GAPS])
