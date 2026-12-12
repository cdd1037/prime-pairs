"""Finite checks for the signed four-part decomposition in mixed_terms.md."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod

from arithmetic import rough_mask, tables
from sieve_bounds import log_bounds


def check_constants():
    lo, hi = log_bounds(2)
    # For tau < 1/6, c = 2/(3 tau) > 4 and a = c log(2).
    # c - a(a-1) = c (1 + log(2) - c log(2)^2).
    assert 1+hi-4*lo**2 < 0
    a0, a1 = 6*lo, 6*hi
    assert F("9.9785") < (a0-1)**2 < (a1-1)**2 < F("9.9786")
    assert F("-7.1375") < 6-a1*(a1-1) < 6-a0*(a0-1) < F("-7.1374")
    print("tau=1/9: (a-1)^2 > 9.9785, c-a(a-1) < -7.1374")


def check_added_primes():
    # Model the artificial sieve events at primes dividing the target.
    target, ps = 60000, (3, 5, 7, 11)
    extra = {p for p in ps if target % p == 0}
    real = set(ps)-extra
    g = {p: F(1, p-1) for p in ps}
    choices = [(set(p for p, bit in zip(ps, mask) if bit))
               for mask in product((0, 1), repeat=len(ps))]
    raw = Counter()
    for m in range(25001, 25100, 2):
        if all(m % p for p in ps):
            raw[frozenset(p for p in real if (target-m) % p == 0)] += m
    extended = Counter()
    for hit, weight in raw.items():
        for subset in choices:
            if subset <= extra:
                extended[hit | subset] += weight*prod(
                    g[p] if p in subset else 1-g[p] for p in extra)
    assert extended.total() == raw.total()
    assert extended[frozenset()] == raw[frozenset()]*prod(1-g[p] for p in extra)

    def error(counts, subset):
        return (sum(w for hit, w in counts.items() if subset <= hit)
                - counts.total()*prod(g[p] for p in subset))

    for d in choices:
        assert error(extended, d) == prod(g[p] for p in d & extra)*error(raw, d & real)


def check_window(x, cut):
    # Evaluate the logarithmic identities exactly with an additive integer
    # function: assign each prime an integer in place of log(p).
    primes, mu = tables(x)
    rough = rough_mask(primes, cut)
    logs, lam = [0]*(x+1), [0]*(x+1)
    for p in range(2, x+1):
        if primes[p]:
            power = p
            while power <= x:
                lam[power] = p
                for n in range(power, x+1, power):
                    logs[n] += p
                power *= p

    short = [0]*(x+1)
    for d in range(1, cut+1):
        for n in range(d, x+1, d):
            short[n] += mu[d]*logs[n//d]
        for v in range(2, cut+1):
            if lam[v]:
                for n in range(d*v, x+1, d*v):
                    short[n] -= mu[d]*lam[v]

    values = {}
    for m in range(x//2+1, x+1):
        f = logs[m] if primes[m] else 0
        z = logs[m] if rough[m] else 0
        s = short[m]
        if rough[m]:
            assert z == s
        small, comp = z-s, z-f
        assert comp >= 0 and not small*comp
        assert f-s == small-comp
        values[m] = (f, z, s, comp, small)

    for sign, shift in ((1, 2), (-1, 3*x//2)):
        blocks = Counter()
        pairs = 0
        for m, (f, z, s, b, u) in values.items():
            n = sign*m+shift
            if n not in values:
                continue
            g, w, t, d, v = values[n]
            # Check the blocks both by support and by multiplication.
            direct = (f-s)*(g-t)
            blocks[rough[m], rough[n]] += direct
            assert (direct if not rough[m] and rough[n] else 0) == s*d-z*d
            assert (direct if rough[m] and not rough[n] else 0) == b*t-b*w
            assert (direct if not rough[m] and not rough[n] else 0) == u*v
            assert (direct if rough[m] and rough[n] else 0) == b*d
            main = s*g+f*t-s*t
            assert main + direct - b*d == f*w-z*d == g*z-b*w
            assert f*g == main + direct
            pairs += 1
        assert len(blocks) == 4 and all(blocks.values()) and blocks[1, 1] > 0
        print(f"X={x}, cut={cut}, sign={sign}, shift={shift}: {pairs} positions")


if __name__ == "__main__":
    check_constants()
    check_added_primes()
    for x, cut in ((4096, 5), (40000, 11)):
        check_window(x, cut)
