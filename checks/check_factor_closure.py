"""Independent checks of unique factor incidence and strict descending closure."""
from itertools import combinations
from math import prod

from arithmetic import prime_table


def unique_contacts(x, y, prime):
    """One q in (y,2y], counted once across the two neighbors."""
    block = [q for q in range(y+1, 2*y+1) if prime[q]]
    pool = {p for p in range(x+1, 2*x+1) if prime[p] and p % 3 == 2}
    contacts = {q: {p for p in pool if (p+2) % q == 0} for q in block}
    used = set()
    losses = 0
    for q in block:
        square = {p for p in contacts[q] if (p+2) % (q*q) == 0}
        bad = square.copy()
        for r in block:
            if r != q:
                bad.update(contacts[q] & contacts[r])
                bad.update(p for p in contacts[q] if (p-2) % r == 0)
        good = contacts[q] - bad
        assert not used & good
        used.update(good)
        losses += len(bad)
    # Count separately by scanning the two neighbors in each row.
    direct = set()
    for p in pool:
        a = [q for q in block if (p+2) % q == 0]
        if len(a) == 1 and (p+2) % (a[0]**2) and all((p-2) % q for q in block):
            direct.add(p)
    assert used == direct
    assert all(not prime[p-2] and not prime[p+2] for p in used)
    assert len(used) + losses == sum(map(len, contacts.values()))
    print('allocation', x, y, 'raw, lost, unique', len(used)+losses, losses, len(used))


def child_lists(limit, prime):
    """Compute proper edges by divisibility, and verify via factorization."""
    children = {p: [] for p in range(3, limit+1, 2) if prime[p]}
    for q in children:
        for p in range(3*q-2, limit+1, 2*q):
            if prime[p]:
                children[p].append(q)
    for p, factors in children.items():
        n = p+2
        for q in factors:
            assert q < p and n % q == 0
            while n % q == 0:
                n //= q
        assert n == (p+2 if prime[p+2] else 1)
    return children


def check_capacity(closure):
    """Check the one-sided capacity inequality by clearing powers of two."""
    bands = (3, 5, 10, 20, 50, 100)
    for p, reached in closure.items():
        for y in bands:
            hits = [q for q in reached if y < q <= 2*y]
            assert 2*prod(hits) <= p*2**len(hits), (p, y, hits)
    print('capacity: roots, bands', len(closure), len(bands))


def test_paths(x, prime, children):
    targets = (3, 5, 7, 11, 13)
    bits = {q: 1 << i for i, q in enumerate(targets)}
    all_bits = (1 << len(bits)) - 1
    hits, closure = {}, {}
    # Threshold 100 gives the first twin edge 101,103.
    pair = {101, 103}
    for p, row in children.items():
        if p > 2*x:
            break
        isolated = not prime[p-2] and not prime[p+2]
        mask = bits.get(p, 0)
        if isolated:
            for q in row:
                mask |= hits[q]
        hits[p] = mask
        reach = {p}
        for q in row:
            reach.update(closure[q])
        closure[p] = reach

    check_capacity(closure)

    # Independent reverse search from each terminal, stopping at twin endpoints.
    window = {p for p in hits if p > x}
    shared = window.copy()
    for q in targets:
        seen, stack = {q}, [q]
        while stack:
            r = stack.pop()
            for p in range(3*r-2, 2*x+1, 2*r):
                if p not in seen and prime[p] and not prime[p-2] and not prime[p+2]:
                    seen.add(p)
                    stack.append(p)
        assert seen == {p for p in hits if hits[p] & bits[q]}
        shared &= seen
    assert shared == {p for p in window if hits[p] == all_bits}

    # Roots whose own closure contains no pair above the threshold.
    def clean(reach):
        return not any(q > 100 and q+2 in reach for q in reach)

    safe = {p for p in closure if clean(closure[p])}
    assert all(set(children[p]) <= safe for p in safe)
    assert all(not pair <= closure[p] for p in safe)
    exact = {p for p in window if pair <= closure[p]}
    safe_roots = safe & window
    assert not exact & safe_roots
    print('roots', x, len(window), 'all five, see 101 and 103, safe',
          len(shared), len(exact), len(safe_roots))
    if shared:
        print('first shared root', min(shared))


def check_closed_subsets(children):
    # Exhaust the small downward closed sets; verify every omitted prime's cone.
    small = [p for p in children if p <= 31]
    for size in range(len(small)+1):
        for selection in combinations(small, size):
            chosen = set(selection)
            if any(not set(children[p]) <= chosen for p in chosen):
                continue
            for missing in set(small)-chosen:
                cone = {missing}
                for p in small:
                    if any(q in cone for q in children[p]):
                        cone.add(p)
                assert not cone & chosen


if __name__ == '__main__':
    flags = prime_table(2_000_002)
    graph = child_lists(2_000_000, flags)
    check_closed_subsets(graph)
    for scale, y in [(100_000, 30), (1_000_000, 60)]:
        unique_contacts(scale, y, flags)
        test_paths(scale, flags, graph)
