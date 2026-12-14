"""Both proper shifts, distinct endpoints and the affine descent calculation."""
from array import array
from collections import Counter
from itertools import combinations
from math import prod, isqrt

from arithmetic import prime_table


def factor_table(limit):
    least = array('I', range(limit+1))
    for d in range(2, isqrt(limit)+1):
        if least[d] == d:
            for n in range(d*d, limit+1, d):
                if least[n] == n:
                    least[n] = d
    return least


def factors(n, least):
    while n > 1:
        q = least[n]
        yield q
        n //= q


def children(p, both, least):
    for h in ((2, -2) if both else (2,)):
        n = p+h
        if n > 1 and least[n] < n:
            yield from set(factors(n, least))


def closure(p, both, least):
    reached, stack = {p}, [p]
    while stack:
        node = stack.pop()
        for q in children(node, both, least):
            if q not in reached:
                reached.add(q)
                stack.append(q)
    return reached


def reverse_mask(limit, both, flags, targets):
    # Independent construction via proper odd multiples of the child.
    masks = array('I', [0]) * (limit+1)
    for i, q in enumerate(targets):
        masks[q] = 1 << i
    for q in range(3, limit+1, 2):
        if masks[q]:
            for h in ((2, -2) if both else (2,)):
                for p in range(3*q-h, limit+1, 2*q):
                    if flags[p]:
                        masks[p] |= masks[q]
    return masks


def descent(p, least):
    # Store the linear forms expressing all visited primes in the current one.
    forms = [(1, 0)]
    root = p
    while p > 5:
        h = 2 if p % 3 == 1 else -2
        qs = list(factors(p+h, least))
        assert 3 in qs and len(qs) >= 2 and prod(qs) == p+h
        a, q = prod(qs[:-1]), qs[-1]
        assert a >= 3 and q < p and p == a*q-h
        forms = [(c*a, b-c*h) for c, b in forms] + [(1, 0)]
        p = q
    assert forms[0][0]*p + forms[0][1] == root
    assert all(a*d != b*c for (a, b), (c, d) in combinations(forms, 2))


def test(x, least, flags):
    targets = (3, 5, 7, 11, 13, 17, 19, 29, 31)
    masks = [reverse_mask(2*x, both, flags, targets) for both in (False, True)]
    counts = [Counter(), Counter()]
    twins = 0
    first = None
    for p in range(x+1, 2*x+1):
        if not flags[p]:
            continue
        twins += flags[p+2]
        descent(p, least)
        old = set()
        for both in (False, True):
            reached = closure(p, both, least)
            assert old <= reached
            old = reached
            mask = sum(1 << i for i, q in enumerate(targets) if q in reached)
            assert mask == masks[both][p]
            starts = {q for q in reached if q > 5 and q+2 in reached}
            fixed = {q for q in (11, 17, 29) if q in starts}
            c = counts[both]
            c['roots'] += 1
            c['miss11'] += 11 not in reached
            c['fixed3'] += len(fixed) == 3
            for k in (1, 2, 3):
                c[k] += len(starts) < k
                if len(starts) < k:
                    assert any(t not in reached for t in targets[3:3+2*k])
            if both:
                assert 3 in reached
                if first is None and len(starts) >= 3:
                    first = (p, sorted(starts))
            elif flags[p+2]:
                assert reached == {p}
    print('X, twins with lower endpoint in window', x, twins)
    for both, c in enumerate(counts):
        print('both' if both else 'plus', [c[z] for z in ('roots', 'miss11', 1, 2, 3, 'fixed3')])
    assert min(counts[0][k] for k in ('miss11', 1, 2, 3)) >= twins
    print('first root with at least three pairs', first)


if __name__ == '__main__':
    limit = 2_000_002
    least = factor_table(limit)
    flags = prime_table(limit)
    assert closure(5, True, least) == {5}
    assert closure(7, True, least) == {3, 7}
    for x in (100_000, 1_000_000):
        test(x, least, flags)
