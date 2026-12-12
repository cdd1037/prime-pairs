"""Exact finite certificates for the joint-weight relaxation. No LP library needed."""
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil

from arithmetic import prime_table
from band_model import solve_columns
from sieve_bounds import (COEFF, GOLDBACH, TWINS, band_terms, cutoff_interval,
                          enclosure, first_loss, log_bounds, odds)


# Counts in A, B, C, D, E. The second row of each list denotes a prime.
T_ROWS = "00002 00001 00210 01011 01101 02001 10002 11001 20001 22001 31001 35000 63000"
G_ROWS = "00002 00001 00120 01011 01101 02001 10101 11001 20001 21001 30001 45000 55000"


def column(pattern):
    counts = tuple(map(int, pattern))
    return [*band_terms(counts), counts[0]]


def check_real_pair():
    """Two actual second endpoints share the twelve entries for both maps."""
    y = 1_000_002
    prime = prime_table(y)
    r, q = 101, 5003
    assert prime[r] and prime[q] and r*q == 505303 and not prime[r*q]
    assert prime[502261] and r**3 > y and r**4 <= q**3
    for m in (502261, r*q):
        assert y//2 < m < y
        assert prime[m-2] and prime[y-m]
        assert y < 100*(m-2) and 100*(y-m) < 99*y
    for case in (TWINS, GOLDBACH):
        cuts = (*case.cuts[:-1], case.cuts[-1] - F(1, 100))

        def row(factors):
            counts = [0]*len(cuts)
            for p in factors:
                band = sum(p**u.denominator >= y**u.numerator for u in cuts)-1
                assert band >= 0
                counts[band] += 1
            return band_terms(counts)

        p_row = row((502261,))
        rq_row = row((r, q))
        assert p_row == rq_row == (1, 1)+(0,)*10
        assert sum(c*v for c, v in zip(COEFF, rq_row, strict=True)) == 4
    print(f"Y={y}: 502261 and {r}*{q} share all twelve sieve entries for both maps")


def solve(columns, target):
    weights = solve_columns(columns, target)
    assert all(x >= 0 for x in weights)
    return weights


def check_exponents(pattern, cuts, a_min, a_max, *, anywhere=False):
    if pattern == "00001":
        return
    assert cuts[0] <= a_min < a_max <= cuts[1]
    if anywhere:
        # Test the largest lower sum and smallest upper sum over all A subintervals.
        assert pattern[0] == "1"
        a_min, a_max = a_max, a_min
    # Open exponent intervals. A strict gap allows a fixed small epsilon in tau.
    lo = (a_min,) + cuts[1:]
    hi = (a_max,) + cuts[2:] + (F(1),)
    lower = sum(n*u for n, u in zip(map(int, pattern), lo))
    # For the open A-band the endpoint beta + 2*(3/7) = 1 is unattained.
    assert lower < 1 or (pattern == "10002" and a_min == cuts[1] and lower == 1)
    assert sum(n*u for n, u in zip(map(int, pattern), hi)) > 1


def exchange_capacity(case, h, *, fixed=True, n=2048):
    """Outward sums for invisible BBE mass, with V3 fixed or only bounded."""
    gamma, tau = case.cuts[2], case.cuts[-1]
    end = 1-h if fixed else 1-tau
    assert F(9, 19) <= h < end <= 2*gamma
    step = (end-h)/n
    scale = 10**14
    lower = upper = 0
    # log(gamma/(t-gamma)) decreases, t(1-t) peaks at 1/2.
    left = h
    hi = log_bounds(gamma/(left-gamma), terms=12)[1]
    for i in range(1, n+1):
        right = h+i*step
        lo, next_hi = log_bounds(gamma/(right-gamma), terms=12)
        peak = min(right, max(left, F(1, 2)))
        floor = min(left*(1-left), right*(1-right))
        lower += int(scale*step*case.scale*lo/(peak*(1-peak)))
        upper += ceil(scale*step*case.scale*hi/floor)
        left, hi = right, next_hi
    return F(lower, scale), F(upper, scale)


def divisors(configs, cutoff):
    """Return the full factor tuple of each visible divisor, including repeats."""
    return sorted(d for factors in configs for k in range(len(factors)+1)
                  for d in combinations(factors, k) if sum(d) <= cutoff)


def check_exchange(case, margin, base):
    _, beta, gamma, _, tau = case.cuts
    floor = F(9, 19)
    assert tau <= floor and beta+gamma < floor and 1-floor < 2*gamma
    assert all(p+q == 2*b for p, q, b in
               zip(column("00001"), column("02001"), column("01001"), strict=True))
    # Exponents in hundredths. Retain each divisor's entire factor tuple.
    assert beta < F(24, 100) < F(26, 100) < gamma
    before = [(100,), (24, 26, 50)]
    after = [(24, 76), (26, 74)]
    assert divisors(before, 49) == divisors(after, 49)
    assert divisors(before, 50) != divisors(after, 50)
    # Bound the one-factor projection by the BE density, uniformly in h.
    ratio = (1+(1-2*floor)/(floor-gamma))*(1-floor)/floor
    assert log_bounds(ratio)[1] < 1
    # Entire BBE triangle minus the corner with third factor outside E.
    area = (gamma-beta)**2/2 - max(0, 2*gamma+tau-1)**2/4
    assert 27*case.scale*area > base+margin/4
    assert base > margin/4
    left, right = {
        F(".57020"): (".48456", ".48457"),
        F(".14488"): (".49606", ".49607"),
        F(".00172"): (".499963", ".499964"),
    }[margin]
    assert exchange_capacity(case, F(left))[0] > margin/4
    assert exchange_capacity(case, F(right))[1] < margin/4
    print(f"  BBE exchange of {float(margin/4):.5f}: cutoff in ({left}, {right})")


def check_cross_band(case, h, mass, witness, target):
    """Keep all B-pair data fixed by replacing BCE instead of BBE."""
    alpha, beta, gamma, third, tau = case.cuts
    if case == TWINS:
        # BCE + AEE -> ACE + BDE, on both sides of the comparison.
        check_exponents("10101", case.cuts, alpha, beta)
        move = F(".46")
        witness["01101"] -= move
        witness["10002"] -= move
        witness["10101"] = move
        witness["01011"] += move
    assert all(w >= 0 for w in witness.values())
    assert totals(witness) == target
    assert beta+third < h < 1-tau <= 2*gamma
    area = (third-gamma)*(1-tau-beta-(gamma+third)/2)
    assert 27*case.scale*area > witness["01101"] >= mass
    assert 27*case.scale*(third-gamma)*(1-tau-h) > mass
    ratio = (1+(1-tau-h)/(h-third))*(1-h)/tau
    assert log_bounds(ratio)[1] < 1
    ee_ratio = third*(h-gamma)/(gamma*(h-third))
    assert case.scale*log_bounds(ee_ratio)[1] < (3 if case == TWINS else case.scale)
    # These certificates do not satisfy a further local cap on BDE.
    bde_area = (1-tau-beta-third)**2/2
    bde_cap = case.scale*bde_area/(beta*third*tau)
    assert bde_cap < (F(".89") if case == TWINS else F("1.08")) < witness["01011"]
    assert witness["01011"] == (F("1.20199") if case == TWINS else F("4.66269"))
    assert column("01011") == column("01020")
    assert beta < F(".22") < gamma < third < F(".38") < F(".40") < tau
    # One rational example inside the exchange region.
    t = (h+1-tau)/2
    v = F(".30")
    u, w = t-v, 1-t
    assert beta < u < gamma < v < third < tau < w < h
    before = [(1,), (1,), (u, v, w)]
    after = [(u, 1-u), (v, 1-v), (w, t)]
    assert divisors(before, h) == divisors(after, h)
    del witness["00001"]
    witness["01101"] -= mass
    witness["01001"] = witness["00101"] = mass
    witness["00002"] += mass
    target[2] += mass
    target[9] -= mass
    assert totals(witness) == target


def totals(witness):
    return [sum(w*column(row)[i] for row, w in witness.items()) for i in range(13)]


def check_bounded_third(case, rows, values, a_limits):
    """Two prime units plus BBE become two BE and one EE, using V3 slack."""
    _, beta, gamma, _, tau = case.cuts
    if case == TWINS:
        cap, h, stop = F(".96900"), F(".503"), F(".504")
        lower, upper = F(".14348"), F(".13929")
        assert enclosure(tau, F(1, 2))[0] > cap
    else:
        cap, h, stop = F(".84288"), F(".526"), F(".5262")
        lower, upper = F(".000743"), F(".000272")
        assert case.scale*log_bounds(1/odds(tau))[0] > cap
    target = values.copy()
    assert cap < target[2]
    target[2] = cap
    mass = sum(w*v for w, v in zip(COEFF, target, strict=True))/4
    assert 0 < mass < cap
    assert exchange_capacity(case, h, fixed=False)[0] > lower > mass
    assert exchange_capacity(case, stop, fixed=False)[1] < upper < mass
    assert beta < h-gamma and h-gamma+tau > h and 1-gamma > h
    # Bounds on the projections to the BE and EE densities.
    assert log_bounds((1+(1-tau-h)/(h-gamma))*(1-h)/tau)[1] < 1
    assert log_bounds(gamma/(h-gamma))[1] < 1
    assert case.scale*log_bounds(gamma/(h-gamma))[1] < 3
    columns = [column(row) for row in rows]
    for a in a_limits:
        before = target+[a]
        before[2] -= mass
        witness = dict(zip(rows, solve(columns, before), strict=True))
        check_cross_band(case, h, mass, witness.copy(), before.copy())
        assert witness.pop("00001") == 2*mass
        assert witness["02001"] >= mass
        witness["02001"] -= mass
        witness["01001"] = 2*mass
        witness["00002"] += mass
        assert totals(witness) == target+[a]
    print(f"  BBE and BCE: zero primes at h={float(h)}, V3 <= {float(cap):.5f}, "
          f"BBE alone insufficient at h={float(stop)}")


def certify(case, third=None):
    name, cuts, scale, raw = case
    twin = case == TWINS
    if twin:
        rows, flexible = T_ROWS.split(), "10002"
        a_limits, end = (F("3.62"), F("3.67")), F(".095")
        heavy = ("35000", "63000")
    else:
        rows, flexible = G_ROWS.split(), "10101"
        a_limits, end = (F("7.00"), F("7.13")), F(".076")
        heavy = ()
    alpha, beta = cuts[:2]
    values = [F(v, 100000) for v in raw]
    if third is not None:
        values[2] = third
    margin = sum(w*v for w, v in zip(COEFF, values, strict=True))
    assert margin == (F(".57020") if third else F(".14488") if twin else F(".00172"))
    columns = [column(row) for row in rows]
    assert column("00011") == column("00001")
    check_exponents("00011", cuts, alpha, beta)
    # The ordinary D-band bound still allows all prime mass to be replaced.
    one_third, tau = cuts[-2:]
    assert scale*log_bounds(odds(tau)/odds(one_third))[0] > margin/4
    for pattern in rows:
        if pattern in heavy:
            check_exponents(pattern, cuts, F(".09"), beta)
            check_exponents(pattern, cuts, alpha, F(".09"))
        else:
            check_exponents(pattern, cuts, end, beta)
    for pattern in (flexible, "10001"):
        # A single A-factor may be put anywhere in its band, including a short strip.
        check_exponents(pattern, cuts, alpha, beta, anywhere=True)

    # The matrix is fixed and the solution affine in the two varying masses.
    base = F(".87119") if twin else F("2.25297")
    for a_total, removed in product(a_limits, (F(0), margin)):
        rhs = [x-removed*v for x, v in zip(values+[a_total], column("10001"))]
        witness = dict(zip(rows, solve(columns, rhs)))
        assert witness["00001"] == (margin-removed)/4
        assert witness["02001"] == base+removed/4 and "01001" not in witness
        assert "00011" not in witness
        assert witness[flexible] >= (F("1.29") if twin else F("2.72"))
        assert sum(witness[row]*int(row[0]) for row in heavy) <= F(".16")

    # Check the strip range against 0.56 <= exp(-gamma) F(s) <= 0.565.
    factor = F(scale, 4)/alpha
    assert factor*F(".56")*log_bounds(beta/alpha)[0] > a_limits[0]
    assert factor*F(".565")*log_bounds(beta/alpha)[1] < a_limits[1]
    assert factor*F(".565")*log_bounds(end/alpha)[1] < (1 if twin else F(".11"))
    assert factor*F(".56") > scale/(1-end)
    if twin:
        pivot = F(".09")
        assert (factor*F(".56")*log_bounds(pivot/alpha)[0]
                - scale*log_bounds(odds(pivot)/odds(alpha))[1] > F(".16"))

    low, high = cutoff_interval(case, end, margin, 30)
    left = int(low*10**10)
    right = int(high*10**10)+1
    print(f"{name}: M={float(margin):.5f}, "
          f"zero between 0.{left:010d} and 0.{right:010d}")
    check_exchange(case, margin, base)
    if third or not twin:
        check_bounded_third(case, rows, values, a_limits)
    if third:
        assert F(".094889388") < low < high < F(".094889390")
        for theta, keep in ((".09", ".05828"), (".094", ".01039"), (".0948", ".001")):
            assert (margin-first_loss(case, F(theta))[1])/4 > F(keep)
            print(f"  theta={theta} retained > {keep}")


def check_sieve_constants():
    # Bound exp(-gamma) F(5) by integrating log(t-1)/t from 2 to 4.
    n = 128
    upper = sum(log_bounds(1+F(2*(i+1), n))[1]/(2+F(2*i, n)) for i in range(n))*2/n
    assert F(2, 5)*(1+upper) < F(".565")
    # Euler's constant is below H_500 - log(500).
    harmonic = sum(F(1, i) for i in range(1, 501))
    assert harmonic < 9*log_bounds(F(2))[0] + log_bounds(F(500, 512)/F(".56"))[0]
    lo, hi = enclosure(F(3, 7), F(1, 2), n=10000)
    assert F(".96900") < lo < hi < F(".96904")
    print(f"Band integral: {float(lo):.10f} .. {float(hi):.10f}")


if __name__ == "__main__":
    check_real_pair()
    check_sieve_constants()
    certify(TWINS)
    certify(GOLDBACH)
    certify(TWINS, F(".96904"))
