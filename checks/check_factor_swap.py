"""Factor exchange, a sparse coefficient array and a tail-energy cap."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, prod

from arithmetic import prime_table, rough_mask
from sieve_bounds import log_bounds


def check_exchange():
    # Two disjoint rows. In each, enumerate all prime r,q with srq in the row.
    hi = 2**18
    prime = prime_table(hi)
    primes = [p for p in range(2, hi+1) if prime[p]]
    base = rough_mask(prime, 3)
    deep = rough_mask(prime, 13)
    count = 0
    for upper in (hi//2, hi):
        for s in (1, 5, 17, 25):
            left, right, thin, cut = (Counter() for _ in range(4))
            for r in primes:
                if r < 17:
                    continue
                if 17*s*r > upper:
                    break
                for q in primes:
                    v = s*r*q
                    if v > upper:
                        break
                    if q < 17 or 2*v <= upper:
                        continue
                    # Use an integer weight symmetric in r,q. The label
                    # depends only on v-2 and need not be prime for symmetry.
                    w = (1+r % 13)*(1+q % 13)
                    if prime[v-2]:
                        left[r, q] += w
                        right[q, r] += w
                        count += 1
                    assert base[v] and deep[s*r] == deep[s*q] == deep[v]
                    thin[r, q] += w*deep[s*r]
                    cut[r, q] += w*(s*r <= 101)
            assert left == right and left
            assert all(thin[r, q] == thin[q, r] for r, q in list(thin))
            if s == 1:
                assert any(cut[r, q] != cut[q, r] for r, q in list(cut))
    print("Ordered prime factorizations:", count)
    return count


def check_sparse_array():
    top, y, z = 2400, 3, 13
    prime = prime_table(top)
    base, deep = rough_mask(prime, y), rough_mask(prime, z)
    lam = [1]*(top+1)
    for r in range(2, top+1):
        if prime[r]:
            power = r
            while power <= top:
                for n in range(power, top+1, power):
                    lam[n] *= -1
                power *= r
    e = [-lam[n]*deep[n] for n in range(top+1)]
    assert e[1] == -1
    for d in range(1, 67):
        if base[d]:
            lhs = sum(F(e[n], n) for n in range(d, top+1, d) if base[n])
            rhs = F(e[d], d)*sum(F(lam[h]*deep[h], h) for h in range(1, top//d+1))
            assert lhs == rhs
    assert sum(F(e[n]**2, n) for n in range(60, top+1) if base[n]) == sum(
        F(1, n) for n in range(60, top+1) if deep[n])
    # Finite analogue of the common label. Any prime v has probability zero.
    rough_mask_big = rough_mask(prime, z*z)
    eligible = 0
    for v in range(z*z+5, top+1):
        if not base[v]:
            continue
        density = (deep[v-2]-int(rough_mask_big[v-2]))*(1+lam[v]*deep[v])
        if density:
            eligible += 1
            assert not prime[v-2] and not prime[v] and (v+2) % 3 == 0
            for q in range(z+1, v+1):
                if prime[q] and v % q == 0:
                    assert 1+lam[v]*deep[v] == 1+e[v//q]
    assert eligible > 0
    print("Sparse array: divisor slices, energy and support OK")


def check_blocks():
    # Exact independent-divisibility model for the nonnegative bracket gap.
    blocks = ((5, 7, 11), (13, 17, 19), (23, 29, 31, 37, 41))
    orders = (0, 2, 4)
    primes = sum(blocks, ())
    gap, mass = F(0), F(0)
    for bits in product((0, 1), repeat=len(primes)):
        present = {r for r, bit in zip(primes, bits) if bit}
        probability = prod(F(1 if bit else r-1, r) for r, bit in zip(primes, bits))
        counts = [len(present.intersection(block)) for block in blocks]
        upper = [sum((-1)**k*comb(n, k) for k in range(h+1))
                 for n, h in zip(counts, orders)]
        loss = sum(comb(n, h+1)*prod(upper[:i]+upper[i+1:])
                   for i, (n, h) in enumerate(zip(counts, orders)))
        assert prod(upper)-loss <= int(not present) <= prod(upper)
        gap += loss*probability
        mass += prod(upper)*probability

    def moment(block, k):
        return sum(F(1, prod(c)) for c in combinations(block, k))

    means = [sum((-1)**k*moment(block, k) for k in range(h+1))
             for block, h in zip(blocks, orders)]
    assert mass == prod(means)
    assert gap == sum(moment(block, h+1)*prod(means[:i]+means[i+1:])
                      for i, (block, h) in enumerate(zip(blocks, orders)))
    print("Block inclusion-exclusion: 2048 subsets and exact gap OK")


def check_cap():
    # Envelope (x-1)^2 <= 1 + c*x + U*(U-2-c)_+ on [0,U].
    for u in range(4, 17):
        for c in range(2, 8):
            for j in range(8*u+1):
                x = F(j, 8)
                assert (x-1)**2 <= 1+c*x+u*max(0, u-2-c)
    # Alternating Taylor series and certified log(2).
    lo = sum(F((-1)**k, 8**k*factorial(k)) for k in range(10))
    upper = lo+F(1, 8**10*factorial(10))
    log_lo, log_hi = log_bounds(F(2))
    assert 32*(1-upper)-F(49, 50)+4*log_lo > F(555268, 100000)
    assert 32*(1-lo)-F(49, 50)+4*log_hi < F(555269, 100000)
    print("Tail constant lies in (5.55268, 5.55269)")


if __name__ == "__main__":
    assert check_exchange() == 5559
    check_sparse_array()
    check_blocks()
    check_cap()
