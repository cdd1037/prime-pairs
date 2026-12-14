"""Check prime-power inversion, the Fourier kernel and a truncated explicit formula."""
from collections import Counter
from cmath import exp as cexp
from math import cos, exp, fsum, log, pi
from pathlib import Path

from arithmetic import tables


def bump(t):
    return exp(-1/(1-t*t)) if abs(t) < 1 else 0.0


def window(t):
    # A compact finite sample with an exact plateau.
    if not 1 < t < 2:
        return 0.0
    v = 8*min(t-1, 2-t)-1
    if v <= 0:
        return 0.0
    if v >= 1:
        return 1.0
    a, b = exp(-1/v), exp(-1/(1-v))
    return a/(a+b)


def weights(a):
    v = a % 1
    chi = bump(a-2.5)/sum(bump(v+k-2.5) for k in range(1, 4))
    return chi*cos(4*pi*a), bump(3*(a-2.5))-bump(3*(a-1.5))


def check_periodization():
    values = []
    for n in (128, 512, 2048):
        moments = []
        for i in range(n):
            u = (i+0.5)/n
            row = [weights(k+u) for k in (1, 2, 3)]
            assert abs(sum(z[0] for z in row)-cos(4*pi*u)) < 1e-13
            assert abs(sum(z[1] for z in row)) < 1e-13
            moments.append([sum(z[j]*log(k+u) for k, z in enumerate(row, 1))
                            for j in range(2)])
        values.append([fsum(line)/n for line in zip(*moments)])
    c, b = values[-1]
    assert b > 0 and max(abs(x-y) for x, y in zip(values[-1], values[-2])) < 1e-12
    print('integrals H0 log, B log, tuning coefficient', c, b, (1-c)/b)


def check_window(x):
    limit = 2*x
    flags, mu = tables(limit)
    coeff = Counter()
    for p in range(2, limit+1):
        if not flags[p]:
            continue
        q = p
        while q <= limit:  # q is a prime power in the explicit formula.
            term = q
            r = 1
            while term <= limit:
                if term > x:
                    coeff[term] += mu[r]
                term *= q
                r += 1
            q *= p
    assert all(coeff[m] == flags[m] for m in range(x+1, limit+1))
    primes = [m for m in range(x+1, limit+1) if flags[m]]
    a = {p: log(p)*window(p/x) for p in primes}
    direct = fsum(a[p]*a[p+2] for p in primes if p+2 in a)
    # M > x+2 avoids spurious differences congruent to ±2.
    size = x+3
    terms = []
    for i in range(size):
        u = i/size
        h = sum(weights(k+u)[0] for k in (1, 2, 3))
        total = sum(v*cexp(-2j*pi*u*(p-x)) for p, v in a.items())
        terms.append(h*abs(total)**2)
    recovered = fsum(terms)/size
    assert abs(recovered-direct) < 1e-8
    print('X, prime powers removed, direct, Fourier', x,
          sum(not flags[m] for m in coeff), round(direct, 8), round(recovered, 8))


def check_explicit(x, grid, count):
    """Numerical spot check with both signs of the first count zero ordinates."""
    data = Path(__file__).with_name("zeta_ordinates.txt").read_text().split()
    ordinates = list(map(float, data[:count]))
    assert len(ordinates) == count and all(0 < a < b for a, b in zip(ordinates, ordinates[1:]))
    limit = int(2*x)
    flags, mu = tables(limit)
    samples = []
    for j in range(grid):
        u = 1+(j+0.5)/grid
        if not window(u):
            continue
        t = x*u
        density = 0.0
        for r in range(1, limit.bit_length()+1):
            if not mu[r]:
                continue
            y = log(t)/r
            zeros = 2*exp(y/2)*fsum(cos(gamma*y) for gamma in ordinates)
            density += mu[r]*(exp(y)-1/(exp(2*y)-1)-zeros)/r
        samples.append((t, window(u)*density/(grid*u)))
    a = {p: log(p)*window(p/x) for p in range(2, limit+1) if flags[p]}
    direct = fsum(a[p]*a[p+2] for p in a if p+2 in a)
    terms, errors = [], []
    for j in range(128):
        freq = 1+(j+0.5)/128
        z = sum(v*cexp(-2j*pi*freq*t) for t, v in samples)
        exact = sum(v*cexp(-2j*pi*freq*p) for p, v in a.items())
        errors.append(abs(exact-z))
        terms.append(cos(4*pi*freq)*abs(z)**2)
    approx = fsum(terms)/128
    print('explicit: X, grid, zeros, max error, direct, approximation',
          x, grid, count, round(max(errors), 7), round(direct, 7), round(approx, 7))
    return max(errors), abs(approx-direct)


if __name__ == '__main__':
    check_periodization()
    for scale in (64, 256, 1024, 2048):
        check_window(scale)
    for scale in (6.25, 7.5, 8):
        check_explicit(scale, 1024, 100)
        errors = check_explicit(scale, 1024, 400)
        refined = check_explicit(scale, 2048, 400)
        assert max(abs(a-b) for a, b in zip(errors, refined)) < 1e-7
        assert errors[0] < 0.15 and errors[1] < 0.07
