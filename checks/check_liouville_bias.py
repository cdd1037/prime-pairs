"""Exact sign, convolution and prefix checks. These do not test asymptotics."""
from itertools import product
from math import gcd, prod

from arithmetic import prime_table


def auxiliary_tables(limit):
    """Prime-divisor table and Liouville signs."""
    primes = prime_table(limit)
    divisor = [0] * (limit + 1)
    for p in range(2, limit + 1):
        if primes[p]:
            for m in range(p, limit + 1, p):
                divisor[m] = p
    lam = [1] * (limit + 1)
    for m in range(2, limit + 1):
        lam[m] = -lam[m // divisor[m]]
    return primes, divisor, lam


def extend(signs, divisor):
    """Completely multiplicative extension and the correction to lambda."""
    f, h = [1] * len(divisor), [1] * len(divisor)
    for m in range(2, len(divisor)):
        p = divisor[m]
        a = m // p
        f[m] = signs[p] * f[a]
        h[m] = h[a] * (0 if signs[p] < 0 else (1 if a % p == 0 else 2))
    return f, h


def check_model():
    # All sign choices at the six smallest primes, including both signs at 2.
    n = 350
    prime, divisor, lam = auxiliary_tables(n)
    for choices in product((-1, 1), repeat=6):
        signs = dict.fromkeys((p for p in range(2, n+1) if prime[p]), -1)
        signs.update(zip((2, 3, 5, 7, 11, 13), choices))
        f, h = extend(signs, divisor)
        result = [0] * (n + 1)
        for d in range(1, n+1):
            for m in range(1, n//d + 1):
                result[d*m] += h[d] * lam[m]
        assert result[1:] == f[1:]
        for w in (2, 5, 13):
            modulus = prod(p for p in range(2, w+1) if prime[p])
            target = sum(f[j+2] for j in range(1, n-1) if gcd(j, modulus) == 1)
            for cut in (0, 9, n):
                totals = [0, 0]
                for d in range(1, n+1, 2):
                    for m in range(1, n//d + 1, 2):
                        if d*m >= 3 and gcd(d*m-2, modulus//2) == 1:
                            totals[d > cut] += h[d]*lam[m]
                assert sum(totals) == target


def check_quota_identity():
    # Positive choices with target a/b; count skips when the quota is full.
    for events in product((0, 1), repeat=9):
        for a, b in ((0, 1), (1, 5), (1, 2), (1, 1)):
            hits = taken = backlog = 0
            for k, event in enumerate(events, 1):
                hits += event
                quota = a*k//b
                taken += int(event and taken < quota)
                backlog = max(backlog, hits - quota)
                assert taken == hits - backlog


def check_construction():
    limit = 100_000
    prime, divisor, lam = auxiliary_tables(limit+4)
    ps = [p for p in range(5, limit+1) if prime[p]]
    order = ps.copy()
    for i, p in enumerate(ps):
        if prime[p+2]:
            if i+1 == len(ps):
                order.append(p+2)
            order[i], order[i+1] = p+2, p
    assert sorted(order) == sorted(set(order))
    samples = {
        (0, 0): (0, -18, 18),
        (1, 0): (958, -36, 1952),
        (0, 1): (959, -106, -1812),
        (2, 2): (3835, 250, -252),
    }
    for plus, minus in (*samples, (2, 1), (1, 3)):
        signs = {2: -1, 3: -1}
        chosen = {1: 0, -1: 0}
        for k, p in enumerate(order, 1):
            sign, a = 1, p+2
            while a > 1:
                sign *= signs[divisor[a]]
                a //= divisor[a]
            quota = (plus if sign == 1 else minus) * k // 10
            signs[p] = 1 if chosen[sign] < quota else -1
            chosen[sign] += int(signs[p] == 1)
        for p in range(5, limit+5):
            if prime[p]:
                signs.setdefault(p, -1)
        f, _ = extend(signs, divisor)
        total = corr = bsum = 0
        by_sign = {1: 0, -1: 0}
        for k, p in enumerate(ps, 1):
            total += f[p] == 1
            by_sign[f[p+2]] += f[p] == 1
            corr += f[p] * f[p+2]
            bsum += f[p+2]
            assert total <= (plus+minus)*k//10 + 1
            assert corr + bsum == 2*(by_sign[1] - by_sign[-1])
            assert abs(corr + bsum) <= 2*total
        if (plus, minus) in samples:
            assert k == 9590
            assert (total, bsum, corr) == samples[plus, minus]
        if plus == minus == 0:
            assert f == lam
            twins = sum(prime[p+2] for p in ps)
            odd_composites = sum(not prime[p+2] and f[p+2] == -1 for p in ps)
            assert 2*(twins + odd_composites) == len(ps) - bsum
        print(f"quotas={plus}/10,{minus}/10; primes={k}, positive={total}, "
              f"correlation_sum={corr}, shift_sum={bsum}")


if __name__ == "__main__":
    check_model()
    check_quota_identity()
    check_construction()
