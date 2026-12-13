"""Same-candidate sieve, deep split by residues and local factors."""
from fractions import Fraction as F
from math import gcd, isqrt, log, prod

from arithmetic import floor_power, prime_table, rough_mask
from sieve_bounds import log_bounds


def check_constants():
    lo, hi = log_bounds(F(11, 9), terms=12)
    assert F("0.4013413909") < 2*lo < 2*hi < F("0.4013413910")
    assert 4*hi < F("0.802683")
    assert 2*hi < F("0.668050") < F("0.669")
    print(f"2H = {float(2*lo):.12f}, 4H = {float(4*lo):.12f}")
    print("ell   previous cap    double cap     ratio    parity model")
    for ell in (3, 5, 11, 101):
        denom = (ell-1)*(ell-2)
        old = F("0.668050") / (ell-1)
        new = 4*hi / denom
        assert (new < old) == (ell >= 5)
        if ell == 11:
            assert F("0.009") - new > F("0.000081302")
        print(f"{ell:3}  {float(old):.10f}  {float(new):.10f}  "
              f"{float(old/new):7.3f}  {float(2*lo/denom):.10f}")


def check_split_norms():
    """Outward bounds for the two half-dimensional sieves and switched losses."""
    a, b, u, v = map(F, (".02", ".38", ".04", ".459"))
    assert u == 2*a and 1 < v/b < 2 and u*v < F(".1355")**2
    assert F("1.41421")**2 < 2
    assert F("1.09903")**2 < v/b and F(".45595")**2 < v/b-1
    margin = log_bounds("2.41421")[0] + log_bounds("1.55498")[0] - 1
    lower = 4*margin / (F(22, 7)*F(".1355"))

    # Row j stores coefficients of P^j / j! through degree 49.
    def log_up(x):
        return F(int(log_bounds(x, terms=12)[1]*10**8)+1, 10**8)

    weights = [log_up(F(i+1, i))/2 for i in range(1, 50)]
    kernel = [log_up(F(31-k, 19))*F(25, 50-k) for k in range(12)]
    row = [F(1)] + [F(0)]*49
    inert = split = 0
    for j in range(50):
        inert += sum(row[k]*w for k, w in enumerate(kernel))
        if j >= 5:
            split += sum(row)
        row = [sum((row[k-i]*weights[i-1] for i in range(1, k+1)), F(0))/(j+1)
               for k in range(50)]
    loss = 2*(inert+split)/(u+v)
    assert inert < F(".583") and split < F(".117")
    assert lower > F("3.03") and loss < F("2.81")
    print("split norms: lower > 3.03, loss < 2.81")


def check_local_factors():
    """Average the model's finite Euler factors over an entire period."""
    primes = (3, 5, 7, 11)
    period = 2 * prod(primes)
    c2 = prod(1 - F(1, (p-1)**2) for p in primes)
    for w in (1, 3, 11, 15):
        phi_w = prod(p-1 for p in primes if w % p == 0)
        for d in (1, 5, 7, 35):
            if gcd(w, d) > 1:
                continue
            phi_d = prod(p-1 for p in primes if d % p == 0)
            sums = [F(0)] * w
            for m in range(d, period, 2*d):
                if gcd(m-2, w) == 1:
                    sums[m % w] += 2*c2*prod(F(p-1, p-2) for p in primes
                                              if (m*w) % p == 0)
            for a, total in enumerate(sums):
                expected = F(1, phi_w*phi_d) if gcd(a-2, w) == 1 else 0
                assert total / period == expected
    print("Finite Euler factors and residue classes: passed")


def semiprimes(x, prime, z):
    """Enumerate unordered prime factors independently of the rough sieve."""
    pairs = {}
    for r in range(z+1, isqrt(x)+1):
        if prime[r]:
            for q in range(max(r, x//(2*r)+1), x//r+1):
                if prime[q]:
                    assert r*q not in pairs
                    pairs[r*q] = (r, q)
    return pairs


def check_split(x, z, candidates, twins, pairs, prime):
    # For W=1 the model includes even those products with composite m-2.
    model_mass = 0.0
    semis = {}
    for m, (r, q) in pairs.items():
        if r > z:
            model_mass += 4*(r-1)/(r-2)*((q-1)/(q-2) if q != r else 1)/log(m-2)
            if prime[m-2]:
                semis[m] = (r, q)
    assert candidates - twins == set(semis)
    print(f"X={x}, floor(z)={z}, P1={len(candidates)}, T={len(twins)}, "
          f"S={len(semis)}, squares={sum(r==q for r,q in semis.values())}")
    print(f"  model w+ / B(X) = {model_mass * log(x)**2 / x:.8f}")
    for ell in (3, 5, 11, 101):
        assert ell <= z
        progression = {m for m in candidates if m % ell == 1}
        true_marked = twins & progression
        both = {m for m, (r, q) in semis.items() if r % ell == q % ell == 1}
        cross = {m for m, (r, q) in semis.items()
                 if r % ell != 1 and (r*q) % ell == 1}
        assert progression == true_marked | both | cross
        assert len(progression) == len(true_marked) + len(both) + len(cross)
        print(f"  ell={ell:3}  m=1: {len(progression):5}   "
              f"T_ell={len(true_marked):5}   S_ell={len(both):4}   "
              f"cross={len(cross):4}")


def check(x, *, joint=True, split=False):
    assert x % 4 == 0
    n = 3*x//2
    prime = prime_table(x)
    z = floor_power(x, 9, 20)
    assert z < x//2 and (z+1)**3 > x
    rough = rough_mask(prime, z)
    window = range(x//2+1, x+1)
    assert z**20 <= x**9 < (z+1)**20
    semis = semiprimes(x, prime, 1 if joint else z)
    if split:
        deep = {m for m in window if prime[m-2] and rough[m]}
        check_split(x, z, deep, {m for m in deep if prime[m]}, semis, prime)
    if not joint:
        return

    for label, first, u, v in (("twins", lambda m: m-2, 3, 4),
                               ("goldbach", lambda m: n-m, 9, 10)):
        eligible = {m for m in window if prime[first(m)]}
        true = {m for m in eligible if prime[m]}
        upper = true | {m for m, (r, q) in semis.items()
                        if m in eligible and r**v <= q**u}
        deep = {m for m in eligible if rough[m]}
        band = {m for m, (r, q) in semis.items()
                if m in eligible and r**20 > x**9 and r**(u+v) <= m**u}
        assert deep-true == {m for m, (r, q) in semis.items() if m in eligible and r > z}
        assert upper & deep == true | band
        assert len(upper & deep)-len(band) == len(true)
        if label == "twins":
            assert 20*u < 9*(u+v) and not band
        # Marginal counts can both be positive with no shared candidate.
        assert upper-deep and deep-upper
        print(f"{label} X={x} upper={len(upper)} deep={len(deep)} "
              f"joint={len(upper & deep)} band={len(band)} true={len(true)}")


if __name__ == "__main__":
    check_constants()
    check_split_norms()
    check_local_factors()
    check(10**4)
    check(10**5)
    check(10**6, split=True)
    check(10**7, joint=False, split=True)
