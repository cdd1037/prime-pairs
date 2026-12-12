"""Exact rational enclosures for the constants in switch_band.md (stdlib only).

Run with Python 3.10+. No prime samples or numerical quadrature packages.
The analytic hypotheses of the sieve argument are not verified by this script.
"""

from fractions import Fraction as F

from sieve_bounds import enclosure


def show_bounds():
    # Q*=X^0.449, R*=X^0.121 is a common split on both half-bands.
    q, r = F(449, 1000), F(121, 1000)
    a, b, c = F(45, 100), F(47, 100), F(49, 100)
    assert q + r == F(57, 100)
    margins = (a - q, 1 - (c + q) / 2 - 4 * r,
               1 - (23 * c + 16 * q + 107 * r) / 32)
    assert min(margins) > F(1, 10000)
    print("Type-II exponent margins:", *margins)
    for left, right, target in [(b, c, "0.284"), (a, b, "0.284"), (a, c, "0.568")]:
        for theta in (F(1, 2), q + r, None):
            lo, hi = enclosure(left, right, fixed=theta)
            if theta != F(1, 2):
                assert hi < F(target)
            print(f"{left}..{right} @ {theta or 'variable'}: {float(lo):.10f} .. {float(hi):.10f}")
    _, mixed = enclosure(a, F(1, 2))
    assert mixed < F("0.668050")
    print("Mixed cell upper bound:", mixed)
    for exponent, keep in [("0.700", "0.062"), ("0.695", "0.036"),
                           ("0.690", "0.011"), ("0.688", "0.0006")]:
        beta = F(exponent)
        lo, hi = enclosure(beta / (1 + beta), F(1, 2), n=50000)
        gap = F("1.2759") - hi
        print(f"beta={exponent}  loss {float(lo):.10f} .. {float(hi):.10f}  gap >= {gap}")
        assert gap > F(keep)


if __name__ == "__main__":
    show_bounds()
