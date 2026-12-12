"""Exact checks for the hidden four-factor exchange and its sharp mass bound."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from math import factorial, prod

from band_model import active_weights, verify
from partition_model import partitions, signed_configurations
from sieve_bounds import GOLDBACH, TWINS


H = F(".74")
END = F(3, 4)


def check_kernel():
    # For fixed selected blocks the sum over the remaining labels vanishes.
    for n in range(8):
        total = sum(c for _, c in signed_configurations(tuple(range(1, n+1))))
        assert total == int(n < 2)

    # Exhaust a rational grid, including equal exponents and cutoff ties.
    for k in (2, 3, 4, 5):
        for parts in combinations_with_replacement(range(1, 17), k):
            if sum(parts) != 16:
                continue
            visible = Counter()
            for group, c in signed_configurations(parts):
                for j in range(len(group)+1):
                    for subset in combinations(group, j):
                        visible[subset] += c
            first = min(sum(key) for key, v in visible.items() if v)
            assert first == 16-max(parts)


def check_patterns(case):
    beta, gamma = case.cuts[1:3]
    tau = case.cuts[-1]
    b = 1-H
    assert beta < 1-3*b < F(1, 4) < b < gamma
    assert 1-2*b > tau and 2*gamma < gamma+F(1, 3) < H
    # On the whole hidden region, singletons are B and merged blocks are E.
    columns = Counter()
    pairs = Counter()
    visible = Counter()
    terms = 0
    for blocks in partitions((0, 1, 2, 3)):
        terms += 1
        c = prod((-1)**(len(z)-1)*factorial(len(z)-1) for z in blocks)
        pattern = "".join(sorted("B" if len(z) == 1 else "E" for z in blocks))
        columns[pattern] += c
        for pair in combinations([z for z in blocks if len(z) == 1], 2):
            pairs[tuple(sorted(pair))] += c
        for j in range(len(blocks)+1):
            for sub in combinations(blocks, j):
                if sum(map(len, sub)) <= 2:
                    visible[tuple(sorted(sub))] += c
    assert terms == 15 and not any(visible.values()) and not any(pairs.values())
    assert dict(columns) == {"BBBB": 1, "BBE": -6, "EE": 3, "BE": 8, "E": -6}


def gap_bounds(case, h):
    """Bracket six times the maximal hidden BBBB mass."""
    assert H <= h <= END
    b = 1-h
    width = 4*b-1
    low = F(256*case.scale, 24)
    high = case.scale/(24*(1-3*b)*b**3)
    assert low <= high
    # Uniform density bounds for the projected submeasures after sorting.
    assert 12*width*high < 2*27
    assert 8*width**2*high < 4*case.scale
    assert 6*width**2*high < 4*(3 if case == TWINS else case.scale)
    return low*width**3, high*width**3


def check_endpoints(case, m):
    # Use the affine endpoints only to verify mass budgets. The continuous
    # extremizer itself has mass given by the integral in the note.
    zero = active_weights(case)
    assert "BBBB" not in zero and "BBE" not in zero
    zero["BBBB"] = m
    zero["BE"] -= 4*m
    zero["EE"] += 3*m
    assert zero["BE"] >= 8*m and zero["EE"] >= 3*m
    before = verify(case, zero)
    positive = zero.copy()
    del positive["BBBB"]
    positive["BE"] -= 8*m
    positive["EE"] -= 3*m
    positive["BBE"] = 6*m
    positive["E"] = 6*m
    after = verify(case, positive)
    assert [y-x for x, y in zip(before, after, strict=True)] == [0, 0, -3*m]+[0]*10
    assert positive["E"] == 2*(before[2]-after[2])


def check(case):
    check_patterns(case)
    lo, hi = gap_bounds(case, H)
    assert gap_bounds(case, END) == (0, 0)
    check_endpoints(case, F(0))
    check_endpoints(case, hi/6)
    if case == TWINS:
        assert F(".002730") < lo < hi < F(".002759")
    else:
        assert F(".005461") < lo < hi < F(".005518")
    print(f"{case.name}: h={H}, maximal gap in [{float(lo):.10f}, {float(hi):.10f}], "
          f"gap=0 at h={END} for a common distribution above four factors")


if __name__ == "__main__":
    check_kernel()
    check(TWINS)
    check(GOLDBACH)
