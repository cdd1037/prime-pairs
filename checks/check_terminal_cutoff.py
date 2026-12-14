"""Direct matrix tail certificate and independent tests for truncated sources."""
from array import array
from fractions import Fraction as F
from math import gcd, isqrt

from arithmetic import prime_table


def weight(a):
    if gcd(a, 35) != 1:
        return 0
    return 3 if min(a % 35, (-a) % 35) in (2, 8, 12, 13) else 2


def certify_rows():
    # No periodic reduction. Sum a rectangle and bound all discarded terms.
    for r in (5, 7):
        rows = []
        for a in range(35):
            if not weight(a):
                continue
            total = F(0)
            for i in range(1, 8):
                for j in range(5):
                    m = 3**i * r**j
                    total += F(weight(m*a+2) + weight(m*a-2), m * weight(a))
            rows.append(total)
        tail = F(3, 2) * F(r, r-1) * (F(1, 3**7) + F(1, r**5))
        assert len(rows) == 24 and max(rows) + tail < F(49, 50)
        print('r, partial maximum, tail bound, sum', r, max(rows), tail, max(rows)+tail)


def smallest_factors(limit):
    least = array('I', range(limit+1))
    for d in range(2, isqrt(limit)+1):
        if least[d] != d:
            continue
        for n in range(d*d, limit+1, d):
            if least[n] == n:
                least[n] = d
    return least


def descend(limit, prime):
    # Only store roots missing 3. Largest terminal is enough for any cutoff.
    least = smallest_factors(limit+2)
    largest = {}
    for p in range(5, limit+1, 6):
        if not prime[p]:
            continue
        if prime[p+2]:
            largest[p] = p
            continue
        leaf = 0
        n = p+2
        while n > 1:
            r = least[n]
            if r not in largest:
                break
            assert r <= (p+2)//5
            leaf = max(leaf, largest[r])
            n //= r
        if n == 1:
            largest[p] = leaf
    return largest


def ascend(y, limit, prime):
    """Only seed primes <= y are supplied. Enumerate products until stable."""
    known = {p for p in range(5, y+1, 2) if prime[p] and prime[p+2]}
    while True:
        base = sorted(known)
        new = set()

        def multiply(n, start):
            for i in range(start, len(base)):
                m = n * base[i]
                if m > limit+2:
                    break
                if n > 1 and prime[m-2]:
                    new.add(m-2)
                multiply(m, i)

        multiply(1, 0)
        if new <= known:
            return known
        known |= new


def split_rows(x, largest, flags, least):
    y = isqrt(isqrt(x))
    old, deep, direct, five = set(), set(), set(), set()
    for p, t in largest.items():
        if not x < p <= 2*x or t == p:
            continue
        n = p+2
        children = set()
        while n > 1:
            children.add(least[n])
            n //= least[n]
        assert max(largest[r] for r in children) == t
        hits = {r for r in children if r > y and flags[r+2]}
        if hits:
            direct.add(p)
            if 5 in {(p+2)//r for r in hits}:
                five.add(p)
        elif t <= y:
            old.add(p)
        else:
            deep.add(p)
            r = next(r for r in children if largest[r] == t)
            assert r > y and not flags[r+2]
            n = r+2
            while largest[least[n]] != t:
                n //= least[n]
            s = least[n]
            m, b = (p+2)//r, (r+2)//s
            assert s > y and p == m*(b*s-2)-2 and m >= 5 and b >= 5
    expected = {5*t-2 for t in range(y+1, (2*x+2)//5+1)
                if 5*t-2 > x and flags[t] and flags[t+2] and flags[5*t-2]}
    assert expected == five
    assert len(old | deep | direct) == len(old)+len(deep)+len(direct)
    print('X, fourth root, old, deep, direct, m=5', x, y, len(old), len(deep),
          len(direct), len(five))


def check_windows():
    limit = 2_000_000
    flags = prime_table(limit+2)
    largest = descend(limit, flags)
    least = smallest_factors(limit+2)
    for x in (100_000, 1_000_000):
        split_rows(x, largest, flags, least)
    for y in (5, 100, 1000, 10000):
        known = ascend(y, limit, flags)
        assert known == {p for p, t in largest.items() if t <= y}
        for x in (100_000, 1_000_000):
            nonterminal = {p for p, t in largest.items() if x < p <= 2*x and t < p}
            new = nonterminal - known
            witnesses = {largest[p] for p in new}
            assert all(y < t <= (2*x+2)//5 and flags[t] and flags[t+2] for t in witnesses)
            assert all(largest[p] > y for p in new)
            print('X, y, composite rows, old, new, distinct largest leaves',
                  x, y, len(nonterminal), len(nonterminal & known), len(new), len(witnesses))


if __name__ == '__main__':
    certify_rows()
    check_windows()
