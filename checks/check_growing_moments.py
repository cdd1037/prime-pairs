"""Exact algebra checks for growing_moments.md, not an asymptotic proof."""

from fractions import Fraction as F
from math import comb, factorial, prod


def square_nodes(m):
    # x_i = (i^2 + 1/8)/(m^2 + 1/8)
    return [F(8*i*i + 1, 8*m*m + 1) for i in range(m+1)]


def check_nodes(m):
    x = square_nodes(m)
    weights = [prod(v/(v-u) for v in x if v != u) for u in x]
    assert weights[0] >= 1 and sum(weights) == 1
    assert sum(abs(w) for w in weights[1:]) < F(3, 5)
    assert all(abs(sum(weights[i:])) < F(3, 5) for i in range(1, m+1))
    # In row i of the inverse, the sum of absolute polynomial coefficients
    # is exact at -1 since all roots of the cardinal polynomial are positive.
    for i, u in enumerate(x):
        den = prod(abs(u-v) for v in x if v != u)
        exact = F(factorial(m)**2 if i == 0 else
                  factorial(m-i)*factorial(m+i)//2, 1) / (m*m+F(1,8))**m
        assert den == exact
        assert prod(1+v for v in x if v != u) / den < 64**m
    # Denominators common to a row. Avoid repeated rational exponentiation.
    moments = weights[:]
    for _ in range(1, m+1):
        moments = [v*u for v, u in zip(moments, x)]
        assert sum(moments) == 0
    assert sum(v*u for v, u in zip(moments,x)) == (-1)**m * prod(x)
    return float(sum(abs(w) for w in weights[1:]))


def multiply(p, q):
    result = [0]*(len(p)+len(q)-1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            result[i+j] += a*b
    return result


def kernel(n):
    # U_{n-1}(sqrt(1-x))^2 / n^2 = (1-T_n(1-2x))/(2*n^2*x).
    prev, cur = [1], [1,-2]
    for _ in range(1,n):
        nxt = multiply(cur,[2,-4])
        for i, v in enumerate(prev):
            nxt[i] -= v
        prev, cur = cur, nxt
    assert cur[0] == 1
    p = [F(-v, 2*n*n) for v in cur[1:]]
    return multiply(p, p)


def integral_at(poly, x):
    acc = F(0)
    for i in range(len(poly)-1, -1, -1):
        acc = (acc+poly[i]/(i+1))*x
    return acc


def check_kernel(ell):
    n = 20*ell
    a = F(1,16*ell**2)
    p = kernel(n)
    assert p[0] == 1 and len(p) == 2*n-1
    mass = integral_at(p, F(1))
    assert mass >= F(1,8*n*n)
    tail = 1-integral_at(p,a)/mass
    assert 0 <= tail <= 8/(a*n*n) < F(1,2)
    assert sum(abs(v) for v in p)/mass < 100**(2*n)
    return float(tail)


def check_derivative(k):
    # Differentiate the interpolation polynomial at zero for both node sets.
    for squared in (False, True):
        nodes = [i**(2 if squared else 1) for i in range(1,k+1)]
        weights = [prod(F(b,b-a) for b in nodes if b != a)/a for a in nodes]
        for i, coeff in enumerate(weights,1):
            exact = (F((-1)**(i-1)*2*factorial(k)**2,
                       i*i*factorial(k-i)*factorial(k+i)) if squared else
                     F((-1)**(i-1)*comb(k,i),i))
            assert coeff == exact
        if squared:
            assert sum(abs(v) for v in weights) < F(10,3)
        for r in range(1,k+1):
            assert sum(w*a**r for w,a in zip(weights,nodes)) == int(r == 1)


if __name__ == "__main__":
    for order in (1, 2, 4, 8, 16, 32, 64):
        print(f"m={order:2}: absolute mass outside smallest node = {check_nodes(order):.9f}")
        check_derivative(order)
    for scale in (1, 2, 4, 8):
        print(f"ell={scale:2}: normalized kernel tail = {check_kernel(scale):.9f}")
    print("All rational checks passed.")
