"""Finite checks for prime_rows.md. Python 3.10+, no dependencies."""
from math import exp, fsum, isclose, isqrt, log, sqrt

from arithmetic import floor_power, rough_mask, tables


def check_rows(x, prime, z, modulus, candidates):
    lo, hi = floor_power(x, 9, 20), floor_power(x, 49, 100)
    assert lo**3 > x
    same_sign = z >= floor_power(x, 11, 40)
    rows = [q for q in range(lo+1, hi+1) if prime[q] and (q-1) % modulus == 0]
    samples = {k: v for k, v in candidates.items() if (k-1) % modulus == 0}
    incidence = {k: [] for k in samples}
    multiples = {q: [k for k in range((x//(2*q)+1)*q, x+1, q) if k in samples]
                 for q in rows}
    for q, keys in multiples.items():
        for k in keys:
            incidence[k].append(q)
    assert all(len(v) <= 2 for v in incidence.values())
    total = sum(map(len, incidence.values()))
    double = sum(len(v) == 2 for v in incidence.values())
    for use_log in (False, True):
        weights = {k: v * (log(k-2) if use_log else 1) for k, v in samples.items()}
        signed, absolute, diagonal = [], [], []
        positive = set()
        for q in rows:
            values = [weights[k] for k in multiples[q]]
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
            if same_sign:
                assert ratio in (None, 1.0)
            print(f"  Z={z:4}, W={modulus:2}, rows={len(rows):3}, "
                  f"incidences={total:5}, double={double:3}, B/U={ratio}")
        else:
            assert lhs == rhs
            assert sum(absolute) == total
            for q, v, u, d in zip(rows, signed, absolute, diagonal):
                assert d == u
                off = off_abs = 0
                earlier = 0
                for count, k in enumerate(multiples[q]):
                    off += 2 * earlier * weights[k]
                    off_abs += 2 * count
                    earlier += weights[k]
                assert (v*v-d, u*u-d) == (off, off_abs)
                if same_sign:
                    assert off == off_abs


def check_models(x, prime, mu):
    # Toy cutoffs, not a test of any asymptotic estimate.
    w, y = 7, 31
    first, second = rough_mask(prime, w), rough_mask(prime, y)
    z = floor_power(x, 9, 20)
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
        primes, mobius = tables(size)
        squarefree = {k: mobius[k] for k in range(size//2+1, size+1)
                      if primes[k-2] and mobius[k]}
        for cutoff in (3, int(exp(sqrt(log(size)))), floor_power(size, 11, 40),
                       floor_power(size, 9, 20)):
            rough = rough_mask(primes, cutoff)
            selected = {k: v for k, v in squarefree.items() if rough[k]}
            for mod in (1, 11):
                check_rows(size, primes, cutoff, mod, selected)
        check_models(size, primes, mobius)
