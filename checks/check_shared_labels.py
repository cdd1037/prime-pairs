"""Exact shared-label tests for the two prime-product equations."""
from collections import Counter
from pathlib import Path

from arithmetic import prime_table
from check_product_lines import ordinary_lines


def hits(rows, marked):
    return sum(s in marked and q in marked for pairs in rows for s, q in pairs)


def counts(rows, marked):
    for pairs in rows:
        for side in zip(*pairs):
            yield sum(v in marked for v in side)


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


def check():
    x = 10**7
    prime = prime_table(x)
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
    for name, size, histogram in (
        ("line_flips_one.txt", 1029, {0: 9488, 1: 4272}),
        ("line_flips.txt", 2461, {0: 5995, 1: 5785, 2: 1980}),
    ):
        data = Path(__file__).with_name(name).read_text(encoding="ascii")
        flips = list(map(int, data.split()))
        assert len(flips) == len(set(flips)) == size and set(flips) <= universe
        alternative = actual.symmetric_difference(flips)
        assert hits(targets, alternative) == 0
        errors = Counter(abs(u-v) for u, v in zip(counts(external, alternative),
                                                 counts(external, actual), strict=True))
        assert errors == histogram
        if max(errors) == 2:
            assert list(counts(targets, alternative)) == list(counts(targets, actual))
        print(f"Shared zero witness: {size} flips, outer errors {dict(errors)}")

    for i, rows in enumerate((*train, external)):
        rhs = [n % 2 for n in counts(rows, actual)]
        pivots = basis(rows, rhs, labels)
        fixed = forced_values(pivots, labels)
        assert all(mark == prime[v] for v, mark in fixed.items())
        assert (len(pivots), len(fixed)) == [(6880, 0), (3440, 0), (9069, 6840)][i]
        if i < 2:
            witness = zero_assignment(pivots, labels, inner[i])
            assert [n % 2 for n in counts(rows, witness)] == rhs
            assert hits(inner[i], witness) == 0
            print(f"Separate parity system {i}: rank {len(pivots)}, zero hits at Y=310")

    ones = {v for v, bit in fixed.items() if bit}
    for y, subset, expected, observed in ((310, inner, (101, 58), (224, 554)),
                                          (320, test, (129, 138), (302, 792))):
        forced = tuple(hits(side, ones) for side in subset)
        real = tuple(hits(side, actual) for side in subset)
        assert forced == expected
        assert real == observed
        print(f"Joint parity at Y={y}: forced {forced}, actual {real}")


if __name__ == "__main__":
    check()
