"""Finite checks for the prime-factor tree of p+2. No density assertions."""
from functools import cache
from math import isqrt

from arithmetic import prime_table


LIMIT = 40_000
prime = prime_table(LIMIT + 4)


@cache
def factors(n):
    """Trial division, retaining every occurrence of a prime."""
    out = []
    for d in range(2, isqrt(n) + 1):
        while n % d == 0:
            n //= d
            out.append(d)
    if n > 1:
        out.append(n)
    return tuple(out)


@cache
def tree(p, y):
    """Internal vertices, leaves, vertices when only decreasing edges remain."""
    if p <= y:
        return 0, 1, 0
    total, leaves, down = 1, 0, 1
    for q in factors(p + 2):
        a, b, c = tree(q, y)
        total += a
        leaves += b
        if q < p:
            down += c
    return total, leaves, down


def compressed(p, y):
    """Independent expansion by blocks. Only the root of each block needs a boundary check."""
    todo = [p]
    blocks = double = leaves = excess = witnesses = 0
    while todo:
        t = todo.pop()
        if t <= y:
            leaves += 1
            continue
        blocks += 1
        up = bool(prime[t + 2])
        double += up
        n = t + 4 if up else t + 2
        assert not prime[n]
        children = factors(n)
        assert all(3 * q <= t + 4 and q < t for q in children)
        witnesses += up and len(children) == 2
        excess += len(children) - 1 - (1 + up)
        todo.extend(children)
    return blocks, double, leaves, excess, witnesses


def paths(p, y, seed):
    """Count paths to seed before the first upward step, including length zero."""
    if p == seed:
        return 1
    if p <= y or prime[p + 2]:
        return 0
    return sum(paths(q, y, seed) for q in factors(p + 2))


def main():
    assert factors(27) == (3, 3, 3)
    assert tree(409, 101) == (3, 3, 2)
    assert tree(571, 101) == (3, 4, 2)
    ps = [p for p in range(5, LIMIT + 1) if prime[p]]
    for y in (3, 5, 11, 31, 101, 503):
        seed = next(t for t in ps if t > y and prime[t + 2])
        count = excess_count = 0
        for p in ps:
            total, leaves, down = tree(p, y)
            blocks, double, b, excess, witnesses = compressed(p, y)
            assert total == blocks + double and leaves == b
            assert blocks <= leaves - 1 and total <= 2 * (leaves - 1)
            assert leaves - 1 - total == excess
            if total >= leaves:
                assert witnesses
                excess_count += 1
            assert total - down >= paths(p, y, seed)
            if p > y:
                assert 2 ** blocks * 2 <= p - 1
                children = factors(p + 2)
                propagated = sum(tree(q, y)[0] - tree(q, y)[2]
                                 for q in children if q < p)
                source = tree(p + 2, y)[0] if prime[p + 2] else 0
                assert total - down == propagated + source
            count += total > down
        print(f"Y={y}: affected={count}, internal >= leaves={excess_count}")
    for t in ps:
        if prime[t + 2] and len(factors(t + 4)) == 2:
            y = (t + 4) // 3
            assert y >= 3 and tree(t, y) == (2, 2, 1)


if __name__ == "__main__":
    main()
