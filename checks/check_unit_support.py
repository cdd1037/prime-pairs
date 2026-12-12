"""Unit weights, cell capacity and the transition at the least prime factor."""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import isqrt

from arithmetic import prime_table


def overlap(x, y, h):
    """Sets encoded as bits, second index minus first index equals h."""
    return (x & (y >> h) if h >= 0 else (x >> -h) & y).bit_count()


def bits(rows):
    return sum(1 << i for i in rows)


def check_minimum():
    # Brute force every nonempty feasible support for two small cells.
    for r1, r2 in product(range(1, 5), repeat=2):
        cells = (tuple(range(r1)), tuple(range(r1, r1+r2)))
        for mask in range(1 << (r1+r2)):
            a = {i for i in range(r1+r2) if mask >> i & 1}
            for b1, b2 in product(range(r1+1), range(r2+1)):
                feasible = product(combinations(cells[0], b1), combinations(cells[1], b2))
                actual = min(len(a.intersection(x+y)) for x, y in feasible)
                expected = sum(max(0, b-len(set(c)-a))
                               for c, b in zip(cells, (b1, b2)))
                assert actual == expected


def check(m):
    top = 12*m+1
    prime = prime_table(top)
    rows = range(m)
    n = [6*(m+1+i)+1 for i in rows]
    a = {i for i in rows if prime[n[i]-2]}
    b = {i for i in rows if prime[n[i]]}
    cell = [(2*i//m, (m+1+i) % 5) for i in rows]
    def counts(group):
        return Counter(cell[i] for i in group)

    least = [next((d for d in range(2, isqrt(x)+1) if x % d == 0), x)
             for x in n]
    assert {i for i in rows if least[i] == n[i]} == b
    need = counts(a & b)
    pool = defaultdict(list)
    for i in set(rows)-a-b:
        pool[cell[i]].append((least[i], i))
    chosen = set()
    for c, k in need.items():
        best = sorted(pool[c], reverse=True)[:k]
        assert len(best) == k
        chosen.update(i for _, i in best)
    cut = min(least[i] for i in chosen)
    assert cut**3 > top
    assert all(prime[least[i]] and prime[n[i]//least[i]] for i in chosen)
    y = (b-a) | chosen
    assert counts(y) == counts(b) and not a & y
    assert all(least[i] >= cut for i in y)
    assert sum(int(i in y)**2 for i in rows) == len(b)
    for z in (cut-1, cut, isqrt(top)):
        rough = {i for i in rows if least[i] > z}
        free = counts(rough-a)
        supply = counts(rough-a-b)
        demand = counts(b)
        deficit = sum(max(0, k-free[c]) for c, k in demand.items())
        assert deficit == sum(max(0, k-supply[c]) for c, k in need.items())
        test = set(b-a)
        for c, k in need.items():
            options = sorted(i for i in rough-a-b if cell[i] == c)
            options.extend(i for i in a & b if cell[i] == c)
            test.update(options[:k])
        assert counts(test) == demand and len(test & a) == deficit
        assert (deficit == 0) == (z < cut)
        if z == cut:
            next_deficit = deficit
        if z == isqrt(top):
            assert test == b and deficit == len(a & b)
    # Count one small factor for each inserted semiprime, including squares.
    assert sum(sum(n[i] % d == 0 for d in range(cut, isqrt(n[i])+1)
                   if prime[d]) for i in y) == len(a & b)

    left, before, after = map(bits, (a, b, y))
    rev_b, rev_y = (bits(m-1-i for i in group) for group in (b, y))
    offsets = range(1-m, m)
    delta = [overlap(left, before, h)-overlap(left, after, h) for h in offsets]
    assert sum(delta) == 0 and delta[m-1] == len(a & b)
    cross = [overlap(left, rev_b, h)-overlap(left, rev_y, h) for h in offsets]
    right = [overlap(before, rev_b, h)-overlap(after, rev_y, h) for h in offsets]
    assert sum(cross) == sum(right) == 0
    print(f"M={m} twins={len(a & b)} best_z={cut-1} next_min={next_deficit}"
          f" max_cross={max(map(abs, cross))} max_right={max(map(abs, right))}"
          f" max_other_shift={max(abs(t) for h, t in zip(offsets, delta) if h)}")


if __name__ == "__main__":
    check_minimum()
    for length in (4096, 8192, 16384):
        check(length)
