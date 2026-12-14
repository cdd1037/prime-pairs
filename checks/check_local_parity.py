"""Exact finite identities for local parity and separated twin windows."""
from collections import Counter
from fractions import Fraction as F
from math import gcd, lcm, prod

from arithmetic import divisor_table, prime_table, tables


def check_shell():
    limit = 165
    prime, mu = tables(limit)
    div = divisor_table(limit)
    phi = [sum(mu[d]*(n//d) for d in div[n]) for n in range(limit+1)]
    for lo, hi in [(1, 55), (7, 110), (25, 165)]:
        support = {n for n in range(lo+1, hi+1) if mu[n] and gcd(n, 6) == 1}
        z = sum(F(1, phi[n]) for n in support)
        coeff = Counter()
        for n in support:
            for d in div[n]:
                coeff[d] += F(mu[d]*d, phi[n])/z
        assert coeff[1] == 1
        for a in range(1, limit+1):
            lhs = sum(coeff[d] for d in div[a])
            rhs = sum(F(prod(1-r for r in div[n] if prime[r] and a % r == 0),
                        phi[n]) for n in support)/z
            assert lhs == rhs
        square = Counter()
        for d, x in coeff.items():
            for e, y in coeff.items():
                square[lcm(d, e)] += x*y
        assert sum(u/k for k, u in square.items()) == 1/z
        for r in range(5, hi+1):
            if not prime[r]:
                continue
            lhs = -sum(u/k for k, u in square.items() if k % r == 0)
            rhs = sum((2*int(n//r in support)-1+F(1, r-1))/phi[n]
                      for n in support if n % r == 0)/z**2
            assert lhs == rhs
    print("Three divisor shells: coefficients, square and prime moments OK")


def check_cutoff():
    cap, cutoff, short = 900, 91, 70
    prime = prime_table(cap)
    lam = [1]*(cap+1)
    for n in range(2, cap+1):
        r = next(p for p in range(2, n+1) if prime[p] and n % p == 0)
        lam[n] = -lam[n//r]
    rough = [a for a in range(1, cap+1) if gcd(a, 6) == 1]
    e = {a: -lam[a] if a <= cutoff else 0 for a in rough}
    for d in rough:
        if d > short:
            continue
        lhs = sum(F(e[a], a) for a in rough if a % d == 0)
        rhs = -F(lam[d], d)*sum(F(lam[h], h) for h in rough if d*h <= cutoff)
        assert lhs == rhs
    assert e[1] == -1 and all(e[a] == 0 for a in rough if a > cutoff)
    assert sum(F(e[a], a) for a in rough if a % 89 == 0) == F(1, 89)
    print("Truncated parity: all finite divisor identities OK")


def check_windows():
    # Use different integer weights at the two ends to expose index swaps.
    prime = prime_table(2**16)
    cap, cutoff = 55, 27
    coeffs = [a for a in range(2, cap+1) if gcd(a, 6) == 1]
    band = [5, 7, 11, 13]
    rows = []
    for power in (12, 14, 16):
        points = []
        for q in range(5, 2**power):
            if not prime[q]:
                continue
            for a in coeffs:
                v = a*q
                if 2**(power-1) < v <= 2**power and prime[v-2]:
                    points.append((v-2, q, a))
        rows.append(points)

    def weight(p, q):
        return (1+p % 7)*(1+q % 11)

    # Compare weighted determinant matches with the product of the two counts.
    count = 0
    for i, j in ((0, 1), (0, 2), (1, 2)):
        by_a = Counter()
        for p, q, a in rows[i]:
            for u, v, b in rows[j]:
                assert (a == b) == (p*v-u*q == 2*(q-v))
                if a == b:
                    by_a[a] += weight(p, q)*weight(u, v)
        assert sum(by_a.values()) > 0
        count += sum(1 for _, _, a in rows[i] for _, _, b in rows[j] if a == b)
        for a in coeffs:
            assert by_a[a] == prod(sum(weight(p, q) for p, q, b in row if a == b)
                                    for row in (rows[i], rows[j]))
    assert count == 15103
    # Distinct q imply an integer slope even before imposing divisibility.
    for p in (11, 13, 19, 23, 31):
        for u in range(37, 241):
            if not prime[u]:
                continue
            for q in (5, 7, 11, 13):
                for v in (7, 11, 13, 17, 19, 23):
                    if q != v:
                        assert (p*v-u*q == 2*(q-v)) == (
                            (p+2) % q == (u+2) % v == 0 and (p+2)//q == (u+2)//v)
    # Keep both finite remainders. The asymptotic cancellation is not exact.
    e = {a: sum(F(a*sum(weight(p, q) for p, q, b in row if b == a), 2**k)
                for row, k in zip(rows, (12, 14, 16)))/3-1 for a in coeffs}
    _, mu = tables(9)
    support = [5, 7]
    z = sum(F(1, n-1) for n in support)
    c = {d: sum(F(mu[d]*d, n-1) for n in support if n % d == 0)/z
         for d in (1, 5, 7)}

    def g(h):
        return sum(w for d, w in c.items() if h % d == 0)

    for r in band:
        total = sum(w*sum(e[a]/a for a in coeffs if a % (d*r) == 0)
                    for d, w in c.items())
        small = sum(g(a//r)*e[a]/a for a in coeffs if r < a <= cutoff and a % r == 0)
        large = sum(g(a//r)*e[a]/a for a in coeffs if cutoff < a and a % r == 0)
        assert total == e[r]/r+small+large
        if r == 5:
            assert small != 0 and large != 0
    print(f"Twin windows: {count} common-coefficient pairs and transfer identity OK")


def check_constants():
    b, d, a = F(23, 100), F(1, 4), F(3, 4)
    half = F(1, 2)
    assert b/F(11, 100)-half == F(35, 22)
    assert (a-b)/F(11, 100) == F(104, 22)
    assert a/(d-b)+1-(b+d)/(2*(d-b))-1 == F(51, 2)
    assert (F(61, 80)-b)/(F(19, 80)-b)-half == F(141, 2)
    assert F(61, 80)-F(21, 20)/2 == 1-F(61, 80) == F(19, 80)
    print("Rational constants OK")


if __name__ == "__main__":
    check_shell()
    check_cutoff()
    check_windows()
    check_constants()
