"""Check constants and finite counting identities in deep_split.md.

Python 3.10+, standard library. This does not test asymptotic error terms.
"""

from fractions import Fraction as F
from math import gcd, isqrt, log, prod


def log_bounds(n=12):
    """log(11/9) = 2 atanh(1/10), with a geometric upper tail."""
    t = F(1, 10)
    low = 2 * sum(t ** (2*j + 1) / (2*j + 1) for j in range(n))
    return low, low + 2 * t ** (2*n + 1) / ((2*n + 1) * (1 - t*t))


def check_constants():
    lo, hi = log_bounds()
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


def cutoff(x):
    low, high = 0, isqrt(x) + 1
    while high - low > 1:
        mid = (low + high) // 2
        if mid**20 <= x**9:
            low = mid
        else:
            high = mid
    return low


def check_window(x):
    z = cutoff(x)
    assert z**20 <= x**9 < (z+1)**20 and (z+1)**3 > x
    prime = bytearray([1]) * (x+1)
    prime[:2] = bytes(2)
    rough = bytearray([1]) * (x+1)
    for r in range(2, isqrt(x)+1):
        if prime[r]:
            prime[r*r::r] = bytes(x//r - r + 1)
            if r <= z:
                rough[r::r] = bytes(x//r)
    candidates = {m for m in range(x//2+1, x+1) if prime[m-2] and rough[m]}
    twins = {m for m in candidates if prime[m]}
    semis = {}
    model_mass = 0.0
    for r in range(z+1, isqrt(x)+1):
        if prime[r]:
            for q in range(max(r, x//(2*r)+1), x//r+1):
                if not prime[q]:
                    continue
                # For W=1, w+ has support on all rough semiprimes,
                # regardless of primality of r*q-2. C2 cancels against B(X).
                model_mass += (4 * (r-1)/(r-2) * ((q-1)/(q-2) if q != r else 1)
                               / log(r*q-2))
                if prime[r*q-2]:
                    assert r*q not in semis
                    semis[r*q] = (r, q)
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


if __name__ == "__main__":
    check_constants()
    check_local_factors()
    for size in (10**6, 10**7):
        check_window(size)
