"""Finite checks for the five-factor partition argument, with exact arithmetic."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial

from band_model import active_weights, check_capacity_margin, coordinates, verify
from partition_model import signed_configurations
from sieve_bounds import GOLDBACH, TWINS


D = F(1, 3)
CENTER = F(2, 5)
THRESHOLD = F(7, 9)
BUDGET = F(1, 10**6)


def mixed(y, step, central=False):
    """Mixed difference whose pair histogram is D_y + 2 D_t."""
    a = y/2
    if central:
        c, d = y-CENTER/2, 3*CENTER/2-y
    else:
        c = d = (1-y)/3
    for i, j in product((-1, 1), repeat=2):
        u, v = i*step/2, j*step/2
        yield tuple(sorted((a+u, a+v, c-u-v, d, d))), i*j


def stencil(y, step):
    """Synthesize 3 D_y, without division by three in the coefficients."""
    multiplier = 1
    for _ in range(5):
        for x, sign in mixed(y, step):
            yield x, 3*multiplier*sign
        y = 2*(1-y)/3
        multiplier *= -2
    assert abs(y-CENTER) < F(".01")
    for x, sign in mixed(y, step, central=True):
        yield x, 3*multiplier*sign
    for x, sign in mixed(CENTER, step, central=True):
        yield x, -2*multiplier*sign


def certificate(n):
    """Thrice the signed measure in the note, before symmetric smoothing."""
    assert n >= 100
    step = F(1, 15*n)
    atoms = Counter({(F(1, 5),)*5: 3})
    for j in range(1, n+2):
        for x, weight in stencil(CENTER-j*step, step):
            atoms[x] -= 10*j*weight
    return {x: w for x, w in atoms.items() if w}


def pair_histogram(atoms, n, h):
    step = F(1, 15*n)
    eps = step/8
    assert 2*step < THRESHOLD-h
    hist = Counter()
    for x, weight in atoms.items():
        assert sum(x) == 1 and min(x)-eps > F(".16")
        assert max(x)+eps < F(2, 9)+2*step < 1-h
        for a, b in combinations(x, 2):
            hist[a+b] += weight
    assert sum(atoms.values()) == 3
    assert {p: v for p, v in hist.items() if v} == {
        D-step: 30*(n+2), D-2*step: -30*(n+1)}
    for case in (TWINS, GOLDBACH):
        beta, gamma = case.cuts[1:3]
        assert beta < F(".16") and F(2, 9)+2*step < gamma
        assert gamma < D-2*step-2*eps < D-step+2*eps < D
    return sum(map(abs, atoms.values()))


def check_discrete_projection(atoms, n):
    """Independently sum all 52 partitions on the unsmoothed rational grid."""
    scale = 30*n*3**5
    patterns = {case: Counter() for case in (TWINS, GOLDBACH)}
    pairs = Counter()
    table = {}
    for x, w in atoms.items():
        parts = tuple(int(v*scale) for v in x)
        assert sum(parts) == scale
        for group, coeff in signed_configurations(parts):
            if len(group) == 2:
                pairs[group[0]] += coeff*w
            if group not in table:
                table[group] = []
                for case in patterns:
                    pattern = "".join("ABCDE"[sum(v >= t*scale for t in case.cuts)-1]
                                      for v in group)
                    table[group].append(pattern)
            for totals, pattern in zip(patterns.values(), table[group], strict=True):
                totals[pattern] += coeff*w
    assert all(3*v < scale for v, w in pairs.items() if w)
    for totals in patterns.values():
        assert totals["E"] == 72 and totals["DE"] == totals["EE"] == 0
        change = [sum(w*coordinates(p)[j] for p, w in totals.items()) for j in range(13)]
        assert change == [0]*8 + [-45, 45] + [0]*3


def check_columns():
    """Enumerate partitions with exact block sums, away from band boundaries."""
    for case in (TWINS, GOLDBACH):
        cuts = case.cuts
        # Two doubletons smaller than 1/3 cannot be disjoint.
        assert 2*D + F(1, 4) < 1
        assert 1-3*(1-THRESHOLD) == D
        for x in ((200, 200, 200, 200, 200), (164, 165, 223, 224, 224),
                  (155, 162, 199, 241, 243), (100, 205, 219, 232, 244)):
            assert sum(x) == 1000 and cuts[0] < F(min(x), 1000) <= F(max(x), 1000) < F(1, 4)
            patterns = Counter()
            for parts, weight in signed_configurations(x):
                p = "".join("ABCDE"[sum(F(v, 1000) >= t for t in cuts)-1] for v in parts)
                patterns[p] += weight
            pairs = [F(a+b, 1000) for a, b in combinations(x, 2)]
            high = sum(v >= D for v in pairs)
            assert patterns["E"] == 24
            assert patterns["EE"]+patterns["DE"] == -2*high
            assert sum(w*coordinates(p)[8] for p, w in patterns.items()) == 3*high-15
            if min(x) >= 160 and max(x) <= 224:
                assert sum(w*coordinates(p)[9] for p, w in patterns.items()) == 15


def check_padding(case):
    """Check the full box of possible negative-part masses and factor counts."""
    base = active_weights(case)
    for n, b, c in product((F(0), BUDGET), (F(0), 5*BUDGET), (F(0), 5*BUDGET)):
        common = base.copy()
        common["CE"] -= c
        common["BBBD"] += (n-b-c)/2
        common["BE"] += (b+3*c-3*n)/2
        assert sum(common.values()) == sum(base.values())-n
        for band, change in (("B", b), ("C", c)):
            assert sum((base[p]-w)*p.count(band) for p, w in common.items()) == change
        check_capacity_margin(case, common)
    totals = verify(case, base)
    for j in (8, 9):
        assert totals[j]+BUDGET < F(case.bounds[j], 100000)


def check_scale(n, norm):
    eps = F(1, 120*n)
    # norm counts coefficients before division by 3. Ignore that saving.
    scale = eps**4/(10**9*norm)
    assert factorial(5)*norm*scale < BUDGET
    projection = 16/eps**4
    assert factorial(5)**2*norm*scale*projection < F(".01")
    return scale


if __name__ == "__main__":
    check_columns()
    for case in (TWINS, GOLDBACH):
        check_padding(case)
    for n, h in ((100, F(".75")), (100, F(".776")), (200, F(".777"))):
        atoms = certificate(n)
        norm = pair_histogram(atoms, n, h)
        if h == F(".776"):
            check_discrete_projection(atoms, n)
        scale = check_scale(n, norm)
        print(f"h={h}, n={n}, {len(atoms)} atoms, norm={norm}, "
              f"positive prime gap {24*scale}")
    print("Five-factor histograms, column identities and nonnegative padding: passed")
