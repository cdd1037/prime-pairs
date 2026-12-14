"""Product lines, direct factorization and shared-label certificates."""
from cmath import exp, pi
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import gcd, isqrt, log, prod, sin
from pathlib import Path

from arithmetic import divisor_table, floor_power, prime_table, rough_mask, tables
from sieve_bounds import log_bounds


def check_divisor_projection():
    # Expand the normalized Selberg sum and check the log moment prime by prime.
    limit = 55
    prime, mu = tables(limit)
    divisors = divisor_table(limit)
    rough = [n for n in range(1, limit+1) if gcd(n, 6) == 1]
    phi = {n: sum(mu[d]*(n//d) for d in divisors[n]) for n in rough}
    support = [n for n in rough if mu[n]]
    normalizer = sum(F(1, phi[n]) for n in support)
    lam = {d: mu[d]*d*sum(F(1, phi[n]) for n in support if n % d == 0)
           / normalizer for d in support}
    square = Counter()
    for d, u in lam.items():
        for e, v in lam.items():
            square[d*e//gcd(d, e)] += u*v
    assert lam[1] == 1 and max(map(abs, lam.values())) == 1
    assert sum(v/d for d, v in square.items()) == 1/normalizer
    for r in support:
        if prime[r]:
            moment = -sum(v/d for d, v in square.items() if d % r == 0)
            mass = sum(F(1, phi[n]) for n in support if n % r == 0)
            assert moment == F(r, r-1)*mass/normalizer**2
    assert F(75, 22)-F(1, 2) == F(32, 11)
    mass = F(75, 11)+F(1, 2)
    assert 1/(mass-1) == F(22, 139) > F(1, 8)
    low, high = log_bounds(F(501, 499))
    assert (mass-F(40, 9))*low > F(11, 1000)
    assert (19*mass-18)*high < F(485, 1000)
    assert 1-19*high > F(9239, 10000)
    low, high = log_bounds(2)
    assert F(30685, 100000) < 1-high <= 1-low < F(30686, 100000)


def check_repeated_coefficients():
    # Disjoint rows, unweighted counts. Delete the larger endpoint on both sides.
    n = 3*2**16
    prime = prime_table(2**18)
    coeffs = [a for a in range(1, 56) if gcd(a, 30) == 1]
    for twins in (True, False):
        step = 2**14
        edges = [step*(2**i if twins else 4+i) for i in range(5)]

        def removed(u):
            return prime[u-2] if twins else u >= n//2 and prime[n-u]

        rows, deleted = [], []
        losses = Counter()
        for lo, hi in zip(edges, edges[1:]):
            before, after = Counter(), Counter()
            for a in coeffs:
                for q in range(lo//a+1, hi//a+1):
                    p = a*q-2 if twins else n-a*q
                    if not (prime[q] and prime[p]):
                        continue
                    before[a] += 1
                    if a > 1:
                        assert not removed(p)
                    if removed(p) or removed(q):
                        losses[a == 1] += 1
                    else:
                        after[a] += 1
            assert after[1] == 0
            rows.append(before)
            deleted.append(after)

        def repeated(data):
            return sum(u[a]*v[a] for i, u in enumerate(data)
                       for v in data[i+2:] for a in coeffs[1:])
        result = losses[True], losses[False], repeated(rows), repeated(deleted)
        assert result == ((2389, 351, 81225, 57209) if twins else (1300, 0, 30637, 30637))
        print("Twin" if twins else "Goldbach", "losses and separated products", result)

        # Verify the exact remainder before dropping any distribution errors.
        _, mu = tables(55)
        ds = divisor_table(55)
        for u, v in zip(rows, rows[2:]):
            e = {a: a*u[a]-1 for a in coeffs[1:]}
            f = {a: F(a*v[a]-1, a) for a in coeffs[1:]}
            c = {d: sum(mu[d//b]*e[b] for b in ds[d] if b > 1)
                 for d in e if d <= 15}
            residual = {a: e[a]-sum(c.get(d, 0) for d in ds[a]) for a in e}
            assert all(residual[a] == 0 for a in c)
            short = sum(c[d]*sum(f[a] for a in f if a % d == 0) for d in c)
            tail = sum(residual[a]*f[a] for a in e if a > 15)
            assert sum(e[a]*f[a] for a in e) == short+tail


def check_extremes():
    # Once the first set is fixed, enumerate every placement of the second.
    for k in range(9):
        for m in range(k+1):
            for n in range(k+1):
                hits = {sum(i < m for i in selected)
                        for selected in combinations(range(k), n)}
                assert hits == set(range(max(0, m+n-k), min(m, n)+1))


def check_trial_division(n, prime, ds):
    passes = bytearray(n+1)
    for v in range(2, n+1):
        r = ds[v][1]
        passes[v] = r**3 > v
        assert passes[v] == (prime[v] or (prime[v//r] and v//r < r*r))
    for gap in (True, False):
        x = u = y = 0
        for a in range(1, 56):
            if gcd(a, 30) != 1:
                continue
            for q in range(n//(3*a)+1, 2*n//(3*a)+1):
                p = a*q-2 if gap else n-a*q
                x += prime[p]*prime[q]
                u += passes[p]*prime[q]
                y += passes[p]*passes[q]
        assert (x, u-x, y-u) == ((414, 267, 428) if gap else (835, 536, 825))
        print("Cube-root trial division, genuine and added counts:", x, u-x, y-u)
    return passes


def check_shared_factor_labels():
    # Two deterministic outcomes check the support and coupling, not the density.
    n = 3*2**14
    prime = prime_table(n)
    rough = rough_mask(prime, 5)
    deep = rough_mask(prime, 25)
    ds = divisor_table(n)
    passes = check_trial_division(n, prime, ds)
    sign = [1]*(n+1)
    for v in range(2, n+1):
        sign[v] = -sign[v//ds[v][1]]
    window = range(n//3+1, 2*n//3+1)
    for gap in (True, False):
        def partner(v):
            return v-2 if gap else n-v

        masks = bytearray(3*b for b in prime)
        candidates = set()
        splits = 0
        for v in window:
            if not rough[v]:
                continue
            p = partner(v)
            masks[p] = 0
            if not rough[p] or deep[p] or sign[v] != 1 or gcd(v, 2 if gap else n) != 1:
                continue
            assert not prime[p] and not prime[v]
            assert not passes[p]
            candidates.add(p)
            masks[p] = 1 if p < v else 2
            factors = [q for q in ds[v] if prime[q]]
            assert all(sign[v//q] == -1 for q in factors)
            splits += len(factors) > 1
        assert all(not (masks[v] & masks[partner(v)]) for v in window)
        conflicts = sum(v in candidates and partner(v) in candidates for v in window)
        assert (len(candidates), splits, conflicts) == ((316, 311, 0) if gap else (615, 610, 182))
        print("Shared masks, candidates, multiple splits, directed conflicts:",
              len(candidates), splits, conflicts)


def check_period():
    # W=6, b=7, common divisor 11. Count both cofactor progressions directly.
    r, p, period = 13, 17, 2*3*5*7*11
    for sign, t in ((1, 2), (-1, 3*2**20)):
        counts = [0, 0]
        for s in range(1, p*period+1):
            q, rem = divmod(sign*r*s+t, p)
            if rem or gcd(s*q, 6) != 1:
                continue
            left, right = (v % 11 == 0 and gcd(v, 210) == 1 for v in (s, q))
            assert not (left and right)
            counts[0] += left
            counts[1] += right
        # V is 1/6 or 2/6. The remaining density factor is (4/5)(6/7)/11.
        expected = (1 if sign == 1 else 2)*4*6
        assert counts == [expected, expected]


def check_periodic_average():
    """Compare direct residue counts, local densities and frequency blocks."""
    m = 4*3*5*7
    units = [v for v in range(m) if gcd(v, m) == 1]
    # Exclude 2 and 3, with a bias modulo 4 and possible mass at 5 and 7.
    f = [int(gcd(v, 6) == 1 and v % 4 == 1 and gcd(v, 35) > 1)
         for v in range(m)]
    mask = [int(gcd(v, 6) == 1) for v in range(m)]
    roots = [exp(2j*pi*k/m) for k in range(m)]

    def averaged(weights, multipliers):
        inverses = [pow(r, -1, m) for r in multipliers]
        return [sum(weights[x*r % m] for r in inverses) for x in range(m)]

    def pair_mean(left, right, sign, t, size):
        total = sum(left[x]*right[(sign*x+t) % m] for x in range(m))
        return F(total, m*size**2)

    left = averaged(f, units)
    sample = (11, 13, 17, 19, 23, 29, 31)
    row = averaged(f, sample)
    coeff = [sum(roots[-k*x % m] for x in range(m) if f[x])/m for k in range(m)]
    mean = [sum(coeff[k*r % m] for r in sample)/len(sample) for k in range(m)]
    for sign, t in ((1, 2), (-1, 3*2**20)):
        sigma = F(2) * (F(3, 4) if sign == 1 else F(3, 2))
        for g in (f, mask):
            right = averaged(g, units)
            direct = pair_mean(left, right, sign, t, len(units))
            local = F(0)
            for s in range(m):
                for q in range(m):
                    if not (f[s] and g[q]) or gcd(s, q, m) > 1:
                        continue
                    local += sigma*prod(F(l, l-1) if s*q % l == 0 else F(l*(l-2), (l-1)**2)
                                        for l in (5, 7))
            assert direct == local/m**2

        # Disjoint supports with prescribed mass shares, including the finite factors.
        for share in (F(1), F(3, 5), F(1, 2)):
            mass = {5: share/24, 7: (1-share)/16}
            weights = [mask[v]*mass.get(gcd(v, 35), 0) for v in range(m)]
            assert sum(weights) == 1
            mix = averaged(weights, units)
            ratio = pair_mean(mix, mix, sign, t, len(units))*m**2
            assert ratio == 2*share*(1-share)*sigma*F(5, 4)*F(7, 6)

        # A nonuniform multiplier law tests both signs and imprimitive frequencies.
        direct = pair_mean(row, row, sign, t, len(sample))
        blocks, energy = defaultdict(complex), Counter()
        for k in range(m):
            d = m//gcd(k, m)
            blocks[d] += roots[k*t % m]*mean[-sign*k % m]*mean[k]
            energy[d] += abs(coeff[k])**2
        assert abs(sum(blocks.values())-direct) < 1e-12
        for d, value in blocks.items():
            phi = len({u % d for u in units})
            orbit = len({t*u % d for u in units})
            law = Counter(r % d for r in sample)
            norm = phi*sum(n*n for n in law.values())/len(sample)**2
            assert abs(value) <= (d/(phi*orbit))**0.5*norm*energy[d]+1e-12
        print(f"Period {m}, t={t}: local factors and {len(blocks)} Fourier blocks verified")


def ordinary_lines(x, y, wheel, sign, prime):
    """Yield both large cofactor labels at every admissible position."""
    assert sign in (1, -1) and x % 4 == 0 and 2*y*y < x
    t = 2 if sign == 1 else 3*x//2
    z = floor_power(x, 1, 3)
    wheel_primes = [l for l in range(2, wheel+1) if prime[l] and wheel % l == 0]
    assert prod(wheel_primes) == wheel and max(wheel_primes, default=1) <= z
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


def check_cutoffs(x, sign, slots, cross=None, residual=None):
    """On the same slots compare supports at 5 and 7 and both centered sums."""
    z = floor_power(x, 1, 3)
    prime = prime_table(x//z+1)
    cells = Counter()
    groups = defaultdict(lambda: [0, 0., 0.])
    base = change = smooth = mixed = 0.
    for _, _, pairs in ordinary_lines(x, 3*z//2, 6, sign, prime):
        for s, q in pairs:
            i, j = gcd(s, 35), gcd(q, 35)
            cells[i, j] += 1
            if residual is None:
                continue
            a, b = 3/log(s), 3/log(q)
            u = a*35/24 if i == 1 else 0.
            v = b*35/24 if j == 1 else 0.
            base += a*b
            change += (prime[s]-a)*(prime[q]-b)-(prime[s]-u)*(prime[q]-v)
            smooth += u*v-a*b
            mixed += prime[s]*(v-b)+prime[q]*(u-a)
            group = groups[q % 35]
            group[0] += 1
            group[1] += prime[s]-u
            group[2] += prime[q]-v
    t = 2 if sign == 1 else 3*x//2
    assert cells.total() == slots
    assert all(t % gcd(i, j) == 0 for i, j in cells)
    if cross is not None:
        assert (cells[5, 7], cells[7, 5]) == cross
    if residual is not None:
        assert abs(change+smooth-mixed) < 1e-10*base
        means = sum(left*right/n for n, left, right in groups.values())
        assert tuple(round(v/base, 6) for v in (change, smooth, means)) == residual
    print(f"X={x} t={t}: slots={slots}, cross={cross}, cutoff changes={residual}")


def check_row_arcs(sign, expected):
    """Split the same unsieved row into period-5 cells and denominator <= 6 arcs."""
    x, z = 2**24, 256
    prime = prime_table(x//z+1)
    h = x//2-(2 if sign == 1 else 0)
    centers = [a/d for d in range(1, 7) for a in range(d) if gcd(a, d) == 1]
    kernel = [sum(exp(2j*pi*f*k) for f in centers).real for k in range(z)]

    def residual(s):
        return prime[s]-(35/(8*log(s)) if gcd(s, 210) == 1 else 0)

    full = projected = arcs = 0.
    for r, p, pairs in ordinary_lines(x, 3*z//2, 1, sign, prime):
        t = h/(r*p)
        assert t > 30 and abs(len(pairs)-t) <= 1
        left, right = ([residual(v) for v in side] for side in zip(*pairs))
        full += sum(a*b for a, b in zip(left, right))
        cells = sum(sum(left[i::5])*sum(right[i::5])/len(left[i::5]) for i in range(5))
        projected += cells
        # Each lag contributes the integral of its exponential over the arcs.
        for k in range(len(pairs)):
            lag = sum(a*b for a, b in zip(left[k:], right))
            if k:
                lag += sum(a*b for a, b in zip(left, right[k:]))
            arcs += lag*kernel[k]*(sin(pi*k/t)/(pi*k) if k else 1/t)
    values = tuple(round(v, 6) for v in (full, projected, arcs))
    assert values == expected, values
    print(f"Row spectrum, sign {sign}: total, cell means, arcs = {values}")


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


def check_implications(sides, values, inner, allowed):
    """Only outer counts and divisibility enter the error-one certificate."""
    outer = defaultdict(set)
    for side, count in zip(sides, values, strict=True):
        possible = [v for v in side if allowed[v]]
        assert len(possible) >= count
        if len(possible) == count:  # At most one allowed label may be zero.
            for v, w in combinations(possible, 2):
                outer[-v].add(w)
                outer[-w].add(v)

    def distance(graph, start):
        seen = {start}
        queue = [(start, 0)]
        for v, depth in queue:
            for w in graph[v]:
                if w == -start:
                    return depth+1
                if w not in seen:
                    seen.add(w)
                    queue.append((w, depth+1))
        raise AssertionError(f"No implication from {start} to {-start}")

    # Swapping (r,p) pairs distinct reflected rows and reverses each position.
    reflected = Counter(pair for pairs in inner[1] for pair in pairs)
    assert all(n == reflected[q, s] and (s != q or n % 2 == 0)
               for (s, q), n in reflected.items())
    for rows, pivot, lengths in zip(inner, (17077, 18461), ((9, 15), (13, 29)), strict=True):
        # Zero overlap forbids marking both ends. Test each target separately.
        graph = outer.copy()  # Only new, positive keys receive edges.
        for pairs in rows:
            for s, q in pairs:
                graph[s].add(-q)
                graph[q].add(-s)
        assert (distance(graph, pivot), distance(graph, -pivot)) == lengths
        print(f"Cut 97, error 1: pivot {pivot}, path lengths {lengths}")


def check_deletions(sides, values, inner, actual):
    """Construct a common zero witness by deleting only true prime labels."""
    edges = {tuple(sorted((s, q))) for rows in inner for pairs in rows
             for s, q in pairs if s in actual and q in actual}
    assert len(edges) == 501
    degree = Counter(v for edge in edges for v in edge)
    incident = defaultdict(list)
    for i, side in enumerate(sides):
        for v in side:
            incident[v].append(i)
    load, removed = Counter(), set()

    def cost(v):
        losses = [load[i] for i in incident[v]]
        return max(losses, default=0), -degree[v], sum(losses), len(losses)

    for edge in sorted(edges, key=lambda pair: pair[::-1]):
        if not removed.intersection(edge):
            v = min(edge, key=cost)
            removed.add(v)
            load.update(incident[v])
    remaining = actual-removed
    assert all(hits(rows, remaining) == 0 for rows in inner)
    errors = Counter(n-sum(v in remaining for v in side)
                     for side, n in zip(sides, values, strict=True))
    assert len(removed) == 388 and errors == {0: 11489, 1: 2037, 2: 234}
    print(f"Error 2: {len(removed)} prime deletions, zero hits at Y=310, losses {dict(errors)}")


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
    outer_counts = counts(external, actual)
    sides = [side for pairs in external for side in zip(*pairs)]
    check_implications(sides, outer_counts, inner, rough_mask(prime[:max(universe)+1], 97))
    check_deletions(sides, outer_counts, inner, actual)
    # The original certificates cover the larger holdout up to 320.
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
    check_divisor_projection()
    check_repeated_coefficients()
    check_shared_factor_labels()
    check_extremes()
    check_period()
    check_periodic_average()
    check_cutoffs(2**24, 1, 6549, (172, 188))
    check_cutoffs(2**24, -1, 13114, (362, 362))
    check_cutoffs(2**27, 1, 39041, (1146, 1131))
    check_cutoffs(2**27, -1, 78088, (2239, 2239))
    check_cutoffs(2**30, 1, 272403, (7823, 7765), (-.085800, -.088533, .000052))
    check_cutoffs(2**30, -1, 544842, (15620, 15620), (-.086744, -.087962, .000048))
    check_cutoffs(5*2**27, -1, 386190, residual=(.217040, .215147, .000019))
    check_row_arcs(1, (-29.396399, -2.152830, -3.260778))
    check_row_arcs(-1, (28.468370, 1.144222, 14.118988))
    # Full, regular, exceptional, minimum, maximum, baseline in thousandths.
    assert list(check_lines(prime_table(10**6), 300, 6)) == [
        (1470, 421, 0, 167, 759, 444076), (3844, 1042, 0, 138, 1876, 915829)]
    assert list(check_lines(prime_table(1_010_000), 300, 6)) == [
        (1482, 422, 0, 161, 766, 445354), (4008, 1040, 228, 132, 1770, 869672)]
    prime = prime_table(10**7)
    assert list(check_lines(prime, 320, 6)) == [
        (11064, 302, 0, 0, 960, 360236), (29426, 792, 0, 0, 2056, 697953)]
    check_labels(prime)
