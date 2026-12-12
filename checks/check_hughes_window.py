"""Finite checks of the identities in hughes_window.md, Python 3.10+."""

from cmath import exp as cexp
from fractions import Fraction as F
from math import ceil, exp, factorial, fsum, isclose, log, pi

from check_prime_rows import rough_mask, tables


def evaluate(coeff, z):
    value = 0
    for a in reversed(coeff):
        value = value*z + a
    return value


def project(coeff, h):
    # g(k) = mu(k)^2 R_y(k) z^omega(k); coefficients use A-M.
    roots = [cexp(2j*pi*t/h) for t in range(h)]
    samples = [evaluate(coeff, z) for z in roots]
    estimate = sum(z.conjugate()*v for z, v in zip(roots, samples))/h
    direct = sum(coeff[1::h])
    assert abs(estimate-direct) < 1e-10 * max(1, sum(map(abs, coeff)))
    return estimate.real, max(map(abs, samples))


def exact_interpolation(k):
    # Discrete identities on every basis vector x^r, r=1,...,k.
    weights = [F(2*(-1)**(i-1)*factorial(k)**2,
                 i*i*factorial(k-i)*factorial(k+i)) for i in range(1, k+1)]
    extended = [v/(1+i*i) for i, v in enumerate(weights, 1)]
    extra = F(-1)
    for i in range(1, k+1):
        extra *= F(i*i, i*i+1)
    for r in range(1, k+1):
        row = [i**(2*r) for i in range(1, k+1)]
        assert sum(v*x for v, x in zip(weights,row)) == (r == 1)
        assert sum(v*x for v, x in zip(extended,row))+extra*(-1)**r == (r == 1)
    assert sum(map(abs, extended)) < F(6, 5)
    # A test with nonzero aliased coefficients, even when h < degree.
    coeff = [0]+[(-1)**r*(r*r+1) for r in range(1,k+1)]
    for h in (2, 3, 5, 7):
        project(coeff,h)


def check(x):
    L = log(x)
    U = log(L)**3
    K = ceil(U)-1
    w = int(exp(L**0.5/2))
    y = int(exp(L/U))
    h = ceil(3*log(U))
    prime, code = tables(x)
    mu = memoryview(code).cast("b")
    pre, rough = rough_mask(prime,w), rough_mask(prime,y)
    norm = F(1)
    omega = bytearray(x+1)
    inc = bytes(list(range(1,256))+[255])
    for p in range(2,x+1):
        if prime[p]:
            omega[p::p] = omega[p::p].translate(inc)
            if p <= w:
                norm *= F(p,p-1)
    count = [0]*(K+1)
    logs = [[] for _ in range(K+1)]
    mass = [0]*(K+1)
    direct_abs = []
    for k in range(x//2+1,x+1):
        if not rough[k] or not mu[k]:
            continue
        r = omega[k]
        assert 1 <= r <= K and mu[k] == (-1)**r
        if prime[k-2]:
            assert pre[k-2]
            count[r] += 1
            logs[r].append(log(k-2))
        if pre[k-2]:
            mass[r] += 1
            direct_abs.append(abs((log(k-2) if prime[k-2] else 0)-float(norm)))
    observed = [fsum(values) for values in logs]
    predicted = [float(v*norm) for v in mass]
    coeff = [a-m for a,m in zip(observed,predicted)]
    twin_logs = [log(k-2) for k in range(x//2+1,x+1) if prime[k] and prime[k-2]]
    assert isclose(fsum(twin_logs),observed[1])
    assert isclose(fsum(direct_abs), sum(observed)+sum(predicted)-2*float(norm)*sum(count))
    assert float(norm)<log(x//2-2)
    filtered, phase_max = project(coeff,h)
    assert isclose(filtered-coeff[1],sum(coeff[1+h::h]),abs_tol=1e-6)
    # Lower cutoff h=2 tests actual mixing of r=1,3,5,...
    project(coeff,2)
    print(f"X={x}, floor(w)={w}, floor(y)={y}, K={K}, H={h}, twins={len(twin_logs)}")
    print(f"  max observed degree={max(r for r in range(K+1) if mass[r])}")
    print(f"  scaled by X/log X: A1={observed[1]*L/x:.8f}, M1={predicted[1]*L/x:.8f}, "
          f"filtered={filtered*L/x:.8f}, max phase={phase_max*L/x:.8f}")
    print(f"  scaled signed j=1 sum={evaluate(coeff,-1)*L/x:.8f}, "
          f"absolute sum={fsum(direct_abs)*L/x:.8f}")


if __name__ == "__main__":
    for degree in (1,2,8,24,64):
        exact_interpolation(degree)
    print("Interpolation and phase checks passed.")
    for size in (10**5,10**6,10**7):
        check(size)
