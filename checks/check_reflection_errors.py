"""Finite checks of the reflection error split, cyclic shifts and cell weights."""
from cmath import exp
from collections import Counter
from fractions import Fraction
from math import fsum, log, pi

from arithmetic import prime_table


def check(m):
    # Rows use offsets 0..m-1. Sum indices and the kernel translate by 2*(m+1).
    prime = prime_table(12*m+2)
    rows = range(m)
    size = 2*m-1
    grid = range(size)
    w, bins = 5, 4
    left = [6*(m+i+1)-1 for i in rows]
    right = [n+2 for n in left]
    a = [int(prime[n]) for n in left]
    b = [int(prime[n]) for n in right]
    cells = [(i*bins//m, (m+i+1) % w) for i in rows]
    counts = Counter(cells[i] for i in rows if b[i])
    kept = Counter(cells[i] for i in rows if b[i] and not a[i])
    assert counts.keys() == kept.keys()
    weights = [Fraction(counts[c], kept[c]) if b[i] and not a[i] else Fraction(0)
               for i, c in enumerate(cells)]
    totals = Counter()
    for i, c in enumerate(cells):
        totals[c] += weights[i]
        assert not weights[i] or (b[i] and not a[i])
    assert totals == counts
    excess = sum(t*t-t for t in weights)
    assert excess == sum(Fraction(n*(n-kept[c]), kept[c]) for c, n in counts.items())
    assert excess >= sum(a[i]*b[i] for i in rows)

    def model(numbers):
        return [3*w/((w-1)*log(n)) if n % w else 0.0 for n in numbers]

    def conv(x, y):
        out = [0.0]*size
        for i, v in enumerate(x):
            if v:
                for j, t in enumerate(y):
                    out[i+j] += v*t
        return out

    roots = [exp(2j*pi*j/size) for j in grid]
    phase = []
    for j in grid:
        z = sum(roots[i*j % size] for i in rows if a[i])**2
        phase.append(z.conjugate()/abs(z) if abs(z) > 1e-10 else 1.0)
    kernel = [fsum((phase[j]*roots[s*j % size]).real for j in grid)/size for s in grid]

    def project(q, h=0):
        return fsum(kernel[s]*q[(s+h) % size] for s in grid)

    def corr(x, y, h=0):
        return fsum(x[i]*y[i+h] for i in rows if 0 <= i+h < m)

    def diff(x, y):
        return [v-t for v, t in zip(x, y)]

    a0, b0 = model(left), model(right)
    da = diff(a, a0)
    local, mixed_a = conv(a0, b0), conv(da, b0)
    pos = fsum(max(0, kernel[s])*local[s] for s in grid)
    neg = fsum(max(0, -kernel[s])*local[s] for s in grid)
    assert abs(pos-neg-project(local)) < 1e-8
    tent = [float(m//16 <= i < m-m//16) for i in rows]
    assert abs(project(conv(tent, tent))) <= sum(tent)+1e-8
    for name, y in (("primes", b), ("balanced", list(map(float, weights)))):
        dy = diff(y, b0)
        mixed_b, joint, q = conv(a0, dy), conv(da, dy), conv(a, y)
        assert max(abs(q[s]-local[s]-mixed_a[s]-mixed_b[s]-joint[s])
                   for s in grid) < 1e-8
        for h in range(1-m, m):
            assert abs(project(q, h)-corr(a, y, h)) < 1e-8
            # The mixed term cancels the finite discrepancy of the joint term.
            assert abs(project(joint, h)-corr(da, dy, h)
                       +project(mixed_b, h)-corr(a0, dy, h)) < 1e-8
            assert abs(project(local, h)+project(mixed_a, h)-corr(a, b0, h)) < 1e-8
        if name == "balanced":
            assert corr(a, y) == 0
        print(f"M={m} {name} T={corr(a, y):.0f} local+={pos:.5f} local-={neg:.5f}"
              f" local={project(local):.5f} mixed={project(mixed_a)+project(mixed_b):.5f}"
              f" joint={project(joint):.5f} joint_inner={corr(da, dy):.5f}")


if __name__ == "__main__":
    for length in (256, 512, 1024):
        check(length)
