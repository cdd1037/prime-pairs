"""Shared exponent regions and exact witnesses for the joint sieve model."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import factorial, prod

from sieve_bounds import GOLDBACH, TWINS, band_terms, log_bounds, odds


BANDS = "ABCDE"
BASE = {
    TWINS: dict(AE="1.598475", BE="2.51577", CE=".83874", EE=".24063",
                AAAE=".144", AABE=".31556", AACE=".065", ABBE=".368735",
                ABCD=".37", BBBD=".25", AAAABC=".007", AAAABD=".013", AAABBB=".00989"),
    GOLDBACH: dict(AE="3.292685", BE="4.73584", CE="2.2666", EE=".23343",
                   AAAE=".186", AABE=".66817", ABBD=".321575", ABCD="1.18",
                   BBBD=".90", BBBE=".38", BBCD=".60", AAAABD=".023",
                   AAABBC=".04", AAABBD=".0498"),
}


def coordinates(pattern):
    counts = tuple(pattern.count(b) for b in BANDS)
    return (*band_terms(counts), counts[0])


def divisors(configs, cutoff):
    """Return the full factor tuple of each visible divisor, including repeats."""
    return sorted(d for factors in configs for k in range(len(factors)+1)
                  for d in combinations(factors, k) if sum(d) <= cutoff)


def simplex_bound(case, pattern):
    """Lower bound on the integral of 1/prod(x) for ordered exponents summing to 1."""
    cuts = case.cuts + (F(1),)
    indices = [BANDS.index(b) for b in pattern]
    k = len(pattern)
    volume = F(0)
    moments = [F(0)]*k
    for corner in product((0, 1), repeat=k):
        start = [cuts[i+j] for i, j in zip(indices, corner, strict=True)]
        r = 1-sum(start)
        if r <= 0:
            continue
        weight = (-1)**sum(corner) * r**(k-1) / factorial(k-1)
        volume += weight
        for i, x in enumerate(start):
            moments[i] += weight*(x+r/k)
    assert volume >= 0
    if not volume:
        return F(0)
    assert sum(moments) == volume
    symmetry = prod(factorial(pattern.count(b)) for b in BANDS)
    # Jensen in the labelled box, before sorting equal-band factors.
    return volume / symmetry / prod(m/volume for m in moments)


def regions(case):
    """Classify triples geometrically, independently of the twelve columns."""
    cells = {}
    for triple in combinations_with_replacement(BANDS, 3):
        p = "".join(triple)
        if not simplex_bound(case, p):
            continue
        a, b, _ = triple
        mask = (int(a >= "C"), int(b >= "D"), int(a == "B" and b >= "C"))
        assert mask == coordinates(p)[7:10]
        if any(mask):
            cells[p] = mask
    assert set(cells) == {"CCD", "CDD", "ADE", "BDD", "BDE", "BCD", "BCE",
                          "AEE" if case == TWINS else "ADD"}
    return cells


def pair_capacity(case, p):
    cuts = case.cuts + (F(1),)
    i = BANDS.index(p[0])
    lo, hi = cuts[i], min(cuts[i+1], F(1, 2))
    assert p[1] == "E" and lo < hi and 1-hi >= case.cuts[-1]
    # Also stay below the improved twin EE envelope 2/Theta.
    scale = 3 if case == TWINS and p == "EE" else case.scale
    return scale * log_bounds(odds(hi)/odds(lo))[0]


def capacity_bound(case, pattern):
    """Certified lower bound on the capacity of a non-prime region."""
    assert len(pattern) >= 2
    if len(pattern) == 2:
        return pair_capacity(case, pattern)
    scale = 2 if len(pattern) == 3 else case.scale
    return scale*simplex_bound(case, pattern)


def check_capacity_margin(case, weights):
    """Reserve at least 1% of every occupied region for a perturbation."""
    for p, w in weights.items():
        assert 0 < w < F(".99")*capacity_bound(case, p), p


def model_limits(case):
    limits = [F(v, 100000) for v in case.bounds]
    if case == TWINS:
        limits[2] = F(".96904")
    return limits


def verify(case, weights):
    """Check the baseline witnesses, including equality in the V2 lower bound."""
    assert not weights.get("DE")
    for p, w in weights.items():
        assert w >= 0 and p == "".join(sorted(p))
        if len(p) == 1:
            assert p == "E"
        else:
            assert w < capacity_bound(case, p), p
    values = totals(weights)
    for j, (x, v) in enumerate(zip(values[:12], model_limits(case), strict=True), 1):
        if j in (1, 2, 4, 5, 6, 7):
            assert x == v
        else:
            assert x <= v
    assert values[12] == (F("3.64") if case == TWINS else F("7.05"))
    return values


def active_weights(case):
    """A zero-prime witness with each of the eight triple regions populated."""
    zero = {p: F(w) for p, w in BASE[case].items()}
    cells = regions(case)
    for p in cells:
        zero[p] = F(".01")
    for p, delta in (("AE", "-.02"), ("BE", "-.04"), ("CE", "-.05"), ("EE", ".03")):
        zero[p] += F(delta)
    return zero


def determinant(rows):
    """Exact determinant of a square matrix of rational numbers."""
    a = [list(map(F, row)) for row in rows]
    assert all(len(row) == len(a) for row in a)
    result = F(1)
    for i in range(len(a)):
        j = next((j for j in range(i, len(a)) if a[j][i]), None)
        if j is None:
            return F(0)
        if j != i:
            a[i], a[j] = a[j], a[i]
            result *= -1
        result *= a[i][i]
        for row in a[i+1:]:
            q = row[i]/a[i][i]
            for k in range(i, len(a)):
                row[k] -= q*a[i][k]
    return result


def solve_columns(columns, target):
    """Gauss-Jordan elimination with a separate exact reconstruction check."""
    assert len(columns) == len(target)
    matrix = zip(*columns, strict=True)
    rows = [list(map(F, row)) + [value] for row, value in zip(matrix, target, strict=True)]
    for i in range(len(rows)):
        j = next(j for j in range(i, len(rows)) if rows[j][i])
        rows[i], rows[j] = rows[j], rows[i]
        rows[i] = [x/rows[i][i] for x in rows[i]]
        for j, row in enumerate(rows):
            if j != i and row[i]:
                rows[j] = [x-row[i]*y for x, y in zip(row, rows[i])]
    weights = [row[-1] for row in rows]
    assert [sum(w*x for w, x in zip(weights, row)) for row in zip(*columns)] == target
    return weights


def totals(weights, column=coordinates):
    """The twelve sieve coordinates and total A count, summed by pattern."""
    result = [0]*13
    for pattern, weight in weights.items():
        for i, value in enumerate(column(pattern)):
            result[i] += weight*value
    return result


def background_basis(case, *, full=False):
    basis = "AE BE CE EE AAAE AABE".split()
    basis += ("AACE ABBE ADE" if case == TWINS else "ABBD ABCD ADD").split()
    basis += ["BCD", "CCD"]
    if full:
        basis += ["AAAABC", "AAABBB"] if case == TWINS else ["AAAABD", "AAABBC"]
    return basis


def check_background(case, zero, positive, max_scale, *, full=False):
    """Undo common added coordinates with an exact change of background weights."""
    basis = background_basis(case, full=full)
    ids = range(13) if full else (*range(10), 12)
    cols = [[coordinates(p)[j] for j in ids] for p in basis]
    added = totals(zero)
    correction = solve_columns(cols, [-added[j] for j in ids])
    base = active_weights(case)
    expected = verify(case, base)
    for scale in (F(0), max_scale):
        common = base.copy()
        for p, delta in zip(basis, correction, strict=True):
            common[p] += scale*delta
        check_capacity_margin(case, common)
        for side in (zero, positive):
            model = Counter(common)
            for p, w in side.items():
                model[p] += scale*w
            assert verify(case, model) == expected
            assert model["E"] == (0 if side is zero else positive["E"]*scale)
    return correction
