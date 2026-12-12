"""Finite checks for prime_rows.md. Python 3.10+, no dependencies."""
from math import exp, fsum, isclose, isqrt, log, sqrt


def tables(x):
    prime = bytearray([1]) * (x+1)
    prime[0:2] = bytes(2)
    # Codes 1, 2, 0 represent mu = 1, -1, 0.
    code = bytearray([1]) * (x+1)
    flip = bytes.maketrans(bytes([1, 2]), bytes([2, 1]))
    for p in range(2, x+1):
        if prime[p]:
            code[p::p] = code[p::p].translate(flip)
            if p*p <= x:
                prime[p*p::p] = bytes(x//p - p + 1)
                code[p*p::p*p] = bytes(x//(p*p))
    return prime, code.translate(bytes.maketrans(bytes([2]), bytes([255])))


def rough_mask(prime, z):
    mask = bytearray([1]) * len(prime)
    for p in range(2, z+1):
        if prime[p]:
            mask[p::p] = bytes((len(prime)-1)//p)
    return mask


def root(x, a, b):
    lo, hi = 0, x
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**b <= x**a:
            lo = mid
        else:
            hi = mid
    return lo


def check_rows(x, prime, mu, z, modulus):
    lo, hi = root(x, 9, 20), root(x, 49, 100)
    assert lo**3 > x
    rows = [q for q in range(lo+1, hi+1)
            if prime[q] and (q-1) % modulus == 0]
    rough = rough_mask(prime, z)
    samples = {k: mu[k] for k in range(x//2+1, x+1)
               if prime[k-2] and rough[k] and mu[k] and (k-1) % modulus == 0}
    incidence = {k: [] for k in samples}
    for q in rows:
        for k in range((x//(2*q)+1)*q, x+1, q):
            if k in samples:
                incidence[k].append(q)
    assert all(len(v) <= 2 for v in incidence.values())
    total = sum(map(len, incidence.values()))
    double = sum(len(v) == 2 for v in incidence.values())
    for use_log in (False, True):
        weights = {k: v * (log(k-2) if use_log else 1) for k, v in samples.items()}
        signed, absolute, diagonal = [], [], []
        positive = set()
        for q in rows:
            values = [weights[k] for k in range((x//(2*q)+1)*q, x+1, q)
                      if k in weights]
            value = fsum(values) if use_log else sum(values)
            if value >= 0:
                positive.add(q)
            signed.append(abs(value))
            absolute.append(sum(map(abs, values)))
            diagonal.append(sum(v*v for v in values))
        def score(chosen):
            # 3 + (-1)^j - 4*0^j = 2*j on j=0,1,2.
            parts = [0, 0, 0]
            for k, v in weights.items():
                j = sum(q in chosen for q in incidence[k])
                parts[j] += v
            return 3*sum(parts) + parts[0]-parts[1]+parts[2] - 4*parts[0]
        lhs = score(positive) - score(set(rows)-positive)
        rhs = 2 * sum(signed)
        if use_log:
            assert isclose(lhs, rhs, rel_tol=1e-9, abs_tol=1e-7)
            ratio = sum(signed)/sum(absolute) if sum(absolute) else None
            if z >= root(x, 11, 40):
                assert ratio in (None, 1.0)
            print(f"  Z={z:4}, W={modulus:2}, rows={len(rows):3}, "
                  f"incidences={total:5}, double={double:3}, B/U={ratio}")
        else:
            assert lhs == rhs
            assert sum(absolute) == total
            for q, v, u, d in zip(rows, signed, absolute, diagonal):
                assert d == u
                off = off_abs = 0
                earlier = count = 0
                for k in range((x//(2*q)+1)*q, x+1, q):
                    if k in weights:
                        off += 2 * earlier * weights[k]
                        off_abs += 2 * count
                        earlier += weights[k]
                        count += 1
                assert (v*v-d, u*u-d) == (off, off_abs)
                if z >= root(x, 11, 40):
                    assert off == off_abs


def check_models(x, prime, mu):
    # Toy cutoffs, not a test of any asymptotic estimate.
    w, y = 7, 31
    first, second = rough_mask(prime, w), rough_mask(prime, y)
    z = root(x, 9, 20)
    rough = rough_mask(prime, z)
    counts = [0, 0, 0]  # primes, squarefree semiprimes, squares
    for k in range(x//2+1, x+1):
        if not first[k-2] or not rough[k]:
            continue
        assert second[k] and (z+1)**3 > x
        i = 0 if prime[k] else (2 if isqrt(k)**2 == k else 1)
        counts[i] += 1
        assert (1 + mu[k], 1 - mu[k]) == ((0, 2), (2, 0), (1, 1))[i]
    print("  toy presieved positions (prime, semiprime, square):", counts)


if __name__ == "__main__":
    for size in (10**6, 10**7):
        print("X =", size)
        primes, codes = tables(size)
        mobius = memoryview(codes).cast("b")
        for cutoff in (3, int(exp(sqrt(log(size)))), root(size, 11, 40),
                       root(size, 9, 20)):
            for mod in (1, 11):
                check_rows(size, primes, mobius, cutoff, mod)
        check_models(size, primes, mobius)
