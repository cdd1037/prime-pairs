"""Same-candidate restrictions for p+2=m and p+m=N, using exact powers."""
from math import isqrt

from arithmetic import floor_power, prime_table, rough_mask


def check(x):
    assert x % 4 == 0
    n = 3*x//2
    prime = prime_table(x)
    z = floor_power(x, 9, 20)
    assert z < x//2 and (z+1)**3 > x
    rough = rough_mask(prime, z)
    window = range(x//2+1, x+1)
    # Enumerate unordered factors separately from the sieve of m.
    semis = {}
    for r in range(2, isqrt(x)+1):
        if prime[r]:
            for q in range(max(r, x//(2*r)+1), x//r+1):
                if prime[q]:
                    assert r*q not in semis
                    semis[r*q] = (r, q)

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
    for size in (10**4, 10**5, 10**6):
        check(size)
