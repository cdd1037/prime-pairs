"""Product lines, direct factorization and shared-label certificates."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import gcd, isqrt, prod
from pathlib import Path

from arithmetic import floor_power, prime_table


def check_extremes():
    # Once the first set is fixed, enumerate every placement of the second.
    for k in range(9):
        for m in range(k+1):
            for n in range(k+1):
                hits = {sum(i < m for i in selected)
                        for selected in combinations(range(k), n)}
                assert hits == set(range(max(0, m+n-k), min(m, n)+1))


def ordinary_lines(x, y, wheel, sign, prime):
    """Yield both large cofactor labels at every admissible position."""
    assert sign in (1, -1) and x % 4 == 0 and 2*y*y < x
    t = 2 if sign == 1 else 3*x//2
    z = floor_power(x, 1, 3)
    wheel_primes = [l for l in range(2, wheel+1) if prime[l] and wheel % l == 0]
    assert prod(wheel_primes) == wheel and wheel_primes[-1] <= z
    per_period = prod(l-1-int(t % l != 0) for l in wheel_primes)
    lo = x//2+1
    hi = x-2 if sign == 1 else x-1
    small = [p for p in range(z+1, y+1) if prime[p] and t % p]
    for r in small:
        for p in small:
            if p == r:
                continue
            # s advances by p, q advances by sign*r.
            s0 = (-sign*t*pow(r, -1, p)) % p
            q0 = (sign*r*s0+t)//p
            assert p*q0-sign*r*s0 == t
            assert sum(gcd((s0+p*j)*(q0+sign*r*j), wheel) == 1
                       for j in range(wheel)) == per_period
            pairs = []
            for j in range((lo-r*s0+r*p-1)//(r*p), (hi-r*s0)//(r*p)+1):
                s, q = s0+p*j, q0+sign*r*j
                m, n = r*s, p*q
                assert sign*m+t == n and s > y and q > y
                if gcd(s*q, wheel) != 1:
                    assert not (prime[s] and prime[q])
                    continue
                pairs.append((s, q))
            if pairs:
                yield r, p, tuple(pairs)


def check_lines(prime, y, wheel):
    x = len(prime)-1
    z = floor_power(x, 1, 3)
    factors = [p for p in range(z+1, isqrt(x)+1) if prime[p]]
    assert all(gcd(p, wheel) == 1 for p in factors)
    # Sieve by the small factor, without using the linear parameterization.
    semis = {}
    for r in factors:
        for m in range(max(r*r, (x//(2*r)+1)*r), x+1, r):
            if prime[m//r]:
                assert m not in semis
                semis[m] = r

    for sign, t in ((1, 2), (-1, 3*x//2)):
        full = {m for m in semis if sign*m+t in semis}
        inside = {m for m in full if max(semis[m], semis[sign*m+t]) <= y}
        special = {m for m in inside if t % semis[m] == 0 or t % semis[sign*m+t] == 0}
        assert all(semis[m] == semis[sign*m+t] for m in special)
        actual, marginals = set(), Counter()
        baseline = covariance = F(0)
        for r, p, pairs in ordinary_lines(x, y, wheel, sign, prime):
            flags = [(prime[s], prime[q]) for s, q in pairs]
            for s, q in pairs:
                if prime[s] and prime[q]:
                    assert r*s not in actual
                    actual.add(r*s)
            k = len(flags)
            a, b = map(sum, zip(*flags))
            hits = sum(u*v for u, v in flags)
            lower, upper = max(0, a+b-k), min(a, b)
            assert lower <= hits <= upper
            centered = F(sum((k*u-a)*(k*v-b) for u, v in flags), k*k)
            assert hits == F(a*b, k)+centered
            baseline += F(a*b, k)
            covariance += centered
            marginals.update(lines=1, slots=k, left=a, right=b,
                             lower=lower, upper=upper)
        assert actual == inside-special
        assert len(actual) == baseline+covariance
        assert 0 <= marginals['lower'] < len(actual) <= marginals['upper']
        assert len(inside) < len(full)
        print(f"X={x} t={t} Y={y} W={wheel}: full={len(full)} "
              f"regular={len(actual)} shared={len(special)} {dict(marginals)} "
              f"baseline={float(baseline):.6f} centered={float(covariance):+.6f}")
        yield (len(full), len(actual), len(special), marginals['lower'],
               marginals['upper'], round(1000*baseline))


def hits(rows, marked):
    return sum(s in marked and q in marked for pairs in rows for s, q in pairs)


def counts(rows, marked):
    return [sum(v in marked for v in side) for pairs in rows for side in zip(*pairs)]


def reduce_row(pivots, row):
    # Bit zero holds the right-hand side, all other bits are variable indices.
    while row > 1:
        pivot = row.bit_length()-1
        if pivot not in pivots:
            break
        row ^= pivots[pivot]
    return row


def basis(rows, rhs, labels):
    """Only the training incidences and parity bits enter this elimination."""
    pivots = {}
    sides = (side for pairs in rows for side in zip(*pairs))
    for side, parity in zip(sides, rhs, strict=True):
        assert len(set(side)) == len(side) and parity in (0, 1)
        row = reduce_row(pivots, sum(1 << labels[v] for v in side) | parity)
        assert row != 1
        if row:
            pivots[row.bit_length()-1] = row
    return pivots


def forced_values(pivots, labels):
    forced = {}
    for v, i in labels.items():
        row = reduce_row(pivots, 1 << i)
        if row <= 1:
            forced[v] = row
    return forced


def zero_assignment(pivots, labels, test):
    """Try pinning a vertex cover to zero, then verify the assignment separately."""
    pivots = pivots.copy()
    edges = {tuple(sorted(pair)) for pairs in test for pair in pairs}
    degree = Counter(v for pair in edges for v in pair)
    pinned = set()
    for pair in sorted(edges, key=lambda ab: (-max(degree[v] for v in ab), ab)):
        if pinned.intersection(pair):
            continue
        for v in sorted(pair, key=lambda v: -degree[v]):
            row = reduce_row(pivots, 1 << labels[v])
            if row != 1:
                if row:
                    pivots[row.bit_length()-1] = row
                pinned.add(v)
                break
        else:
            raise AssertionError("Greedy construction failed, feasibility unknown")
    solution = 1
    for i, row in sorted(pivots.items()):
        if (row & solution).bit_count() % 2:
            solution |= 1 << i
    return {v for v, i in labels.items() if (solution >> i) & 1}


def check_labels(prime):
    x = len(prime)-1
    train, test, inner = [], [], []
    for sign in (1, -1):
        outside, inside, smaller = [], [], []
        for r, p, pairs in ordinary_lines(x, 600, 6, sign, prime):
            (outside if max(r, p) > 320 else inside).append(pairs)
            if max(r, p) <= 310:
                smaller.append(pairs)
        assert (len(outside), len(inside), len(smaller)) == (3440, 342, 240)
        train.append(outside)
        test.append(inside)
        inner.append(smaller)

    external = train[0]+train[1]
    targets = test[0]+test[1]
    universe = {v for pairs in external+targets for pair in pairs for v in pair}
    labels = {v: i for i, v in enumerate(sorted(universe), 1)}
    actual = {v for v in universe if prime[v]}
    # Each certificate specifies one assignment for both maps, in both roles.
    outer_counts = counts(external, actual)
    for name, size, histogram in (
        ("line_flips_one.txt", 1029, {0: 9488, 1: 4272}),
        ("line_flips.txt", 2461, {0: 5995, 1: 5785, 2: 1980}),
    ):
        data = Path(__file__).with_name(name).read_text(encoding="ascii")
        flips = list(map(int, data.split()))
        assert len(flips) == len(set(flips)) == size and set(flips) <= universe
        alternative = actual.symmetric_difference(flips)
        assert hits(targets, alternative) == 0
        predicted = counts(external, alternative)
        errors = Counter(abs(u-v) for u, v in zip(predicted, outer_counts, strict=True))
        assert errors == histogram
        if max(errors) == 2:
            assert counts(targets, alternative) == counts(targets, actual)
        print(f"Shared zero witness: {size} flips, outer errors {dict(errors)}")

    def solve(rows, values, rank, locked):
        rhs = [n % 2 for n in values]
        pivots = basis(rows, rhs, labels)
        fixed = forced_values(pivots, labels)
        assert (len(pivots), len(fixed)) == (rank, locked)
        assert all(mark == prime[v] for v, mark in fixed.items())
        return pivots, fixed

    for i, rank in enumerate((6880, 3440)):
        rows = train[i]
        values = counts(rows, actual)
        pivots, _ = solve(rows, values, rank, 0)
        witness = zero_assignment(pivots, labels, inner[i])
        assert all((u-v) % 2 == 0 for u, v in zip(counts(rows, witness), values, strict=True))
        assert hits(inner[i], witness) == 0
        print(f"Separate parity system {i}: rank {rank}, zero hits at Y=310")

    _, fixed = solve(external, outer_counts, 9069, 6840)
    ones = {v for v, bit in fixed.items() if bit}
    for y, subset, expected, observed in ((310, inner, (101, 58), (224, 554)),
                                          (320, test, (129, 138), (302, 792))):
        forced = tuple(hits(side, ones) for side in subset)
        real = tuple(hits(side, actual) for side in subset)
        assert forced == expected
        assert real == observed
        print(f"Joint parity at Y={y}: forced {forced}, actual {real}")


if __name__ == "__main__":
    check_extremes()
    # Full, regular, exceptional, minimum, maximum, baseline in thousandths.
    assert list(check_lines(prime_table(10**6), 300, 6)) == [
        (1470, 421, 0, 167, 759, 444076), (3844, 1042, 0, 138, 1876, 915829)]
    assert list(check_lines(prime_table(1_010_000), 300, 6)) == [
        (1482, 422, 0, 161, 766, 445354), (4008, 1040, 228, 132, 1770, 869672)]
    prime = prime_table(10**7)
    assert list(check_lines(prime, 320, 6)) == [
        (11064, 302, 0, 0, 960, 360236), (29426, 792, 0, 0, 2056, 697953)]
    check_labels(prime)
