"""Finite checks for large_divisor_phase.md. Standard library only."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb, fsum, isclose, isqrt, log, prod

from check_prime_rows import tables, rough_mask


def check_blocks():
    # Signed delta approximations on three disjoint blocks.
    # Coordinate Q has weight sum_{Q subset T subset S, |T|<h} (-1)^|T-Q|.
    def delta(n, h):
        return [sum((-1)**i * comb(n-j, i) for i in range(h-j))
                for j in range(n+1)]
    for ns in product(range(7), repeat=3):
        hs = (2, 3, 4)
        vectors = [delta(n, h) for n, h in zip(ns, hs)]
        norms = [sum(comb(n, j)*abs(v) for j, v in enumerate(vec))
                 for vec, n in zip(vectors, ns)]
        at_point = prod(vec[-1] for vec in vectors)
        error = prod(norms)-abs(at_point)+abs(at_point-1)
        assert error <= prod(1+(1+3**h)*comb(n, h) for n, h in zip(ns, hs))-1
    # Exact marked-divisor identities, using arbitrary integer lengths.
    for b in range(1, 12):
        lengths = list(range(1, b+1))
        total = sum(lengths)
        sums = [sum(sum(c) for c in combinations(lengths, j))
                for j in range(1, b+1)]
        assert sums == [total*comb(b-1, j) for j in range(b)]
        assert sum((-2)**(j+1)*v for j, v in enumerate(sums)) == 2*total*(-1)**b
    # Signed expectation under exponential tilt, rational version.
    ps = [7, 11, 13, 17]
    for scale in (1, 2, 3):
        expected = prod(1-Fraction(1+scale, p-1) for p in ps)
        expanded = sum(prod(Fraction(-scale if bit else p-2, p-1)
                            for p, bit in zip(ps, bits))
                       for bits in product((0, 1), repeat=len(ps)))
        assert expanded == expected


def check_generating_function():
    # Exact finite Euler products for the two signs in section 5.
    assert 0.03*log(200) < 0.2
    primes = (7, 11, 13, 17, 19, 23)
    for u in (Fraction(-1, 100), Fraction(0), Fraction(1, 100)):
        for band in (0, 1):
            def local(p):
                return (-1 if int(p > 13) == band else 1)*(1+u)**int(p > 13)
            lhs = prod(1+local(p)/p for p in primes)
            rhs = Fraction(0)
            for size in range(len(primes)+1):
                for subset in combinations(primes, size):
                    rhs += prod(local(p)/p for p in subset)
            assert lhs == rhs
        for a, b in product(range(6), range(1, 12)):
            sigma, tau = (-1)**a, (-1)**b
            value = sigma*(1+sigma*tau)*(1+u)**(b-1)
            assert value == (sigma+tau)*sum(comb(b-1, j)*u**j for j in range(b))
            assert (sigma+tau)*sum(comb(b-1, j)*(-2)**j for j in range(b)) == -(1+sigma*tau)


def run(x, y, z):
    prime, code = tables(x)
    mu = memoryview(code).cast('b')
    rough = rough_mask(prime, y)
    D = isqrt(x)//2
    assert y < z < D
    samples = {k: [] for k in range(x//2+1, x+1)
               if prime[k-2] and rough[k] and mu[k]}
    for p in range(y+1, x+1):
        if prime[p]:
            for k in range((x//(2*p)+1)*p, x+1, p):
                if k in samples:
                    samples[k].append(p)
    data = Counter()
    L = log(x)
    for k, factors in samples.items():
        assert prod(factors) == k
        big = [p for p in factors if p > z]
        b = len(big)
        n = prod(big)
        sigma = (-1)**(len(factors)-b)
        assert sigma*(-1)**b == mu[k]
        weight = log(k-2)
        signed = weight*sigma
        high = [p for p in big if p > D]
        H = fsum(log(p)/L for p in high)
        J = len(high)
        assert J*log(D)/L <= H+1e-12 and H <= J
        assert abs(H - (log(k)/L - fsum(log(p)/L for p in factors if p <= D))) < 1e-12
        data['W'] += weight
        data['full'] += weight*mu[k]
        data['H'] += weight*H
        data['sigmaH'] += signed*H
        data['sigmaJ'] += signed*J
        data['sigma'] += signed
        data['sigmaSmallPrimes'] += signed*(b-J)
        data['cases'] += 1
        if not b:
            data['empty'] += signed
            continue
        total = 0
        for j in range(1, b+1):
            layer = 0
            for subset in combinations(big, j):
                d = prod(subset)
                v = (-2)**j*log(d)/(2*log(n))
                layer += v
                key = 'low' if d <= D else ('one' if j == 1 else 'rest')
                data[key] += signed*v
                if j == 2:
                    data['low2' if d <= D else 'high2'] += signed*v
            assert abs(layer-(-2)**j*comb(b-1, j-1)/2) < 1e-10
            total += layer
        assert abs(total-(-1)**b) < 1e-10
    assert isclose(data['full'], fsum(data[t] for t in ('empty','low','one','rest')),
                   abs_tol=1e-7)
    pair = 2*(data['sigmaJ']+data['sigmaSmallPrimes']-data['sigma']+data['empty'])
    assert isclose(data['high2']+data['low2'], pair, abs_tol=1e-7)
    print(f"X={x}, y={y}, z={z}, D={D}, candidates={data['cases']}")
    for keys in (('H', 'sigmaH', 'sigmaJ', 'high2'),
                 ('empty', 'low', 'one', 'rest', 'full')):
        print('  ' + ' '.join(f"{t}/W={data[t]/data['W']:.8f}" for t in keys))


if __name__ == '__main__':
    check_blocks()
    check_generating_function()
    for size in (10**5, 10**6, 10**7):
        run(size, 5, 31)
    print("All checks passed.")
