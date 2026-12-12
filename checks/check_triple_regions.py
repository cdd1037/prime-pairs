"""Exact certificates for the joint triple regions, using only the standard library."""
from fractions import Fraction as F
from itertools import combinations

from band_model import BASE, active_weights, regions, verify
from sieve_bounds import GOLDBACH, TWINS, log_bounds


def test_exchange(case, zero, totals):
    """Reverse the BCE exchange using only a submeasure of the common pair budgets."""
    _, beta, gamma, d, tau = case.cuts
    h, m = (F(".503"), F(".14259")) if case == TWINS else (F(".526"), F(".00044"))
    assert beta+d < h < 1-tau <= 2*gamma
    assert 1-d > h and tau > d
    # The special BCE strip supplies m even with multiplier 2.
    assert 54*(d-gamma)*(1-tau-h) > m
    # Density multipliers of both B/C projections, and the E projection.
    bc = 2*log_bounds((1+(1-tau-h)/(h-d))*(1-h)/tau)[1]
    ee = 2*log_bounds(d*(h-gamma)/(gamma*(h-d)))[1]
    assert bc < case.scale and ee < (3 if case == TWINS else case.scale)

    positive = zero.copy()
    for p in ("BE", "CE", "EE"):
        assert positive[p] > m
        positive[p] -= m
    positive["E"] = 2*m
    positive["BCE"] += m
    other = verify(case, positive)
    delta = [F(0)]*13
    delta[2], delta[9] = -m, m
    assert [y-x for x, y in zip(totals, other)] == delta
    assert all(zero.get(p) == positive.get(p)
               for p in zero.keys() | positive.keys() if p.count("B") >= 2)

    # An interior example on each side. The whole strip is handled by the inequalities.
    t, v = (h+1-tau)/2, F(".30")
    u, w = t-v, 1-t
    assert beta < u < gamma < v < d < tau < w < h

    def visible(groups):
        return sorted(sub for g in groups for k in range(len(g)+1)
                      for sub in combinations(g, k) if sum(sub) <= h)

    assert visible([(1,), (1,), (u, v, w)]) == visible([(u, 1-u), (v, 1-v), (w, t)])
    print(f"  same divisor data to h={h}, prime masses 0 and {2*m}")


def check(case):
    zero = {p: F(w) for p, w in BASE[case].items()}
    assert all(len(p) % 2 == 0 for p in zero)
    assert verify(case, zero)[7:10] == [0, 0, 0]
    cells = regions(case)
    print(f"{case.name}: " + " ".join(f"{p}:{a}{b}{c}" for p, (a, b, c) in cells.items()))
    zero = active_weights(case)
    totals = verify(case, zero)
    assert totals[7:10] == [F(".02"), F(".05"), F(".04")]
    print("  zero-prime totals:", " ".join(f"{float(x):.6f}" for x in totals))
    test_exchange(case, zero, totals)


if __name__ == "__main__":
    check(TWINS)
    check(GOLDBACH)
