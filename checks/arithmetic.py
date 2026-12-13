"""Shared integer sieves. Index 0 is unused, and all upper bounds are inclusive."""
from math import isqrt


def prime_table(x):
    prime = bytearray([1]) * (x+1)
    prime[:2] = bytes(2)
    for p in range(2, isqrt(x)+1):
        if prime[p]:
            prime[p*p::p] = bytes(x//p - p + 1)
    return prime


def tables(x):
    """Return primality flags and signed Möbius values for 1..x."""
    prime = prime_table(x)
    # Flip 1 and -1 (byte 255), leaving square multiples at zero.
    mu = bytearray([1]) * (x+1)
    flip = bytes.maketrans(b"\x01\xff", b"\xff\x01")
    for p in range(2, x+1):
        if prime[p]:
            mu[p::p] = mu[p::p].translate(flip)
            if p*p <= x:
                mu[p*p::p*p] = bytes(x//(p*p))
    return prime, memoryview(mu).cast("b")


def divisor_table(x):
    ds = [[] for _ in range(x+1)]
    for d in range(1, x+1):
        for n in range(d, x+1, d):
            ds[n].append(d)
    return ds


def rough_mask(prime, z):
    """Mark numbers with no prime factor <= z."""
    mask = bytearray([1]) * len(prime)
    for p in range(2, z+1):
        if prime[p]:
            mask[p::p] = bytes((len(prime)-1)//p)
    return mask


def floor_power(x, a, b):
    """Compute floor(x**(a/b)) exactly for x >= 1 and 0 < a < b."""
    assert x >= 1 and 0 < a < b
    target = x**a
    lo, hi = 1, x+1
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**b <= target:
            lo = mid
        else:
            hi = mid
    return lo
