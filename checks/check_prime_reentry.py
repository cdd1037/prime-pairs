"""Finite checks of the two-edge identity, pruning and history counts."""
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, prod


def bridges():
    # Integer points (u,v) with F dividing u. Lists have one common prime.
    # No goodness test or asymptotic assumptions are needed for divisibility.
    lists = list(combinations((3, 5, 7, 11, 13, 17), 2))
    states = [(u, v, G) for G in lists
              for u in range(prod(G), 301, prod(G)) if u >= 50
              for v in range(20, 61) if gcd(u, v) == 1]
    by_u = {}
    for u, v, G in states:
        by_u.setdefault(u, set()).add((v, G))
    count = fresh = 0
    for x, y, H in states:
        neighbors = []
        for G in lists:
            if len(set(G) & set(H)) != 1:
                continue
            for u in range(prod(G), 301, prod(G)):
                v, rem = divmod(u*y - 2*(prod(H)-prod(G)), x)
                if not rem and (v, G) in by_u.get(u, ()):
                    neighbors.append((u, v, G))
        for (u, v, G), (w, z, I) in combinations(neighbors, 2):
            assert u*y-v*x == 2*(prod(H)-prod(G))
            assert w*y-z*x == 2*(prod(H)-prod(I))
            N = u*prod(I)-w*prod(G)
            assert N % prod(H) == 0
            count += 1
            if N and set(H) - set(G) - set(I):
                fresh += 1
            if N == 0:
                assert (u*z-v*w) % (u//prod(G)) == 0
                # Excluding large endpoint determinants forces identical states.
                assert abs(u*z-v*w) >= u//prod(G)
    assert fresh and count
    print(f"{count} distinct-end bridges, {fresh} with a new prime and nonzero N")


def prune():
    # Two bands. Neighboring lists change one prime per band.
    states = [frozenset(g+h) for g in combinations((3, 5, 7, 11), 2)
              for h in combinations((13, 17, 19, 23), 2)]
    edges = {}
    for i, j in combinations(range(len(states)), 2):
        add = states[j] - states[i]
        if len(add) == 2 and min(add) < 13 <= max(add):
            weight = F((i*j + i+j) % 7 + 1, 40)
            edges[i, j] = edges[j, i] = weight
    r = [F(0) for _ in states]
    mass = [{} for _ in states]
    for (i, j), value in edges.items():
        r[i] += value
        for q in states[j] - states[i]:
            mass[i][q] = mass[i].get(q, 0) + value
    collision = sum(w*w for row in mass for w in row.values())
    assert collision == sum(value*other*len((states[j] & states[k])-states[i])
                            for (i, j), value in edges.items()
                            for k in range(len(states)) if (i, k) in edges
                            for other in [edges[i, k]])
    threshold, cap = F(33, 20), F(19, 20)
    bad = {(i, j) for i, j in edges if r[i] > threshold or
           any(mass[i][q] > cap for q in states[j] - states[i])}
    kept = {(i, j): w for (i, j), w in edges.items()
            if (i, j) not in bad and (j, i) not in bad}
    assert 0 < len(kept) < len(edges)
    removed = sum(edges.values()) - sum(kept.values())
    assert removed <= 2*(sum(a*a for a in r)/threshold + collision/cap)
    assert all(kept[j, i] == w for (i, j), w in kept.items())
    for i in range(len(states)):
        row = [(states[j]-states[i], w) for (k, j), w in kept.items() if k == i]
        assert sum(w for _, w in row) <= threshold
        for old in states:
            old = old - states[i]
            assert sum(w for new, w in row if new & old) <= len(old)*cap
    print(f"{len(kept)}/{len(edges)} directed edges retained")


def histories():
    # Ordered walk with one changing slot per band and no holding slots.
    states = [frozenset(pair) for pair in product((2, 3, 5), (7, 11, 13))]
    n = 4
    counts = {}
    for inner in product(states, repeat=n-1):
        path = (states[0], *inner, states[0])
        if any(s & t for s, t in zip(path, path[1:])):
            continue
        seen = path[0]
        reused = 0
        for s, t in zip(path, path[1:]):
            reused += bool((t-s) & seen)
            seen = seen | t
        assert len(seen) >= 2 + 2*(n-reused)
        counts[reused] = counts.get(reused, 0) + 1
    assert len(counts) > 1 and sum(counts.values()) == 36
    print(f"closed paths by number of reentry steps: {counts}")


if __name__ == "__main__":
    bridges()
    prune()
    histories()
