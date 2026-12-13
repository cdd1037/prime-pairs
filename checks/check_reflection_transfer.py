"""Recover correlations from observed sums and check the four error terms."""
from cmath import exp
from collections import Counter
from fractions import Fraction
from math import fsum, log, pi
from operator import mul

from arithmetic import prime_table


def convolve(a, b):
    return Counter(i+j for i in a for j in b)


def check(m):
    prime = prime_table(12*m+2)
    indexes = range(m+1, 2*m+1)
    a = {i for i in indexes if prime[6*i-1]}
    b = {i for i in indexes if prime[6*i+1]}
    twins = a & b
    left, cross, right = convolve(a, a), convolve(a, b), convolve(b, b)
    all_primes = {p for p in range(6*m+5, 12*m+2) if prime[p]}
    assert len(all_primes) == len(a)+len(b)
    assert sum(p+2 in all_primes for p in all_primes) == len(twins)
    counts = convolve(all_primes, all_primes)
    sums = range(2*m+2, 4*m+1)
    for s in sums:
        assert counts[6*s-2] == left[s]
        assert counts[6*s] == 2*cross[s]
        assert counts[6*s+2] == right[s]
    after = b-a
    assert not (after & a)
    loss = convolve(a, twins)
    assert cross-convolve(a, after) == loss
    assert sum(loss.values()) == len(a)*len(twins)
    right_loss = right-convolve(after, after)
    assert right_loss == convolve(twins, b)+convolve(after, twins)
    bound = convolve(b, twins)
    assert all(right_loss[s] <= 2*bound[s] for s in sums)

    # Evaluate using only the two observed Goldbach channels.
    size = 2*m-1
    roots = [exp(2j*pi*j/size) for j in range(size)]
    phase = []
    for j in range(size):
        z = sum(v*roots[j*s % size] for s, v in left.items())
        # At a zero, either the value of the multiplier or the zero
        # itself may be used. Guard against floating-point roundoff.
        phase.append(z.conjugate()/abs(z) if abs(z) > 1e-10 else 1.0)
    kernel = {s: fsum((phase[j]*roots[s*j % size]).real for j in range(size))/size
              for s in sums}
    assert abs(fsum(v*v for v in kernel.values())-1) < 1e-9
    for i in indexes:
        assert abs(fsum(kernel[i+j] for j in a)-int(i in a)) < 1e-8
    def recover(seq):
        return fsum(kernel[s]*v for s, v in seq.items())
    assert abs(recover(cross)-len(twins)) < 1e-8
    assert abs(recover(convolve(a, after))) < 1e-8
    assert abs(recover(convolve(a, indexes))-len(a)) < 1e-8
    assert abs(recover(left)-len(a)) < 1e-8
    pos = fsum(max(0, v) for v in kernel.values())
    neg = fsum(max(0, -v) for v in kernel.values())
    assert abs(pos-neg-1) < 1e-9
    assert pos*max(left.values()) >= len(a)-1e-8
    print(f"M={m} A={len(a)} B={len(b)} twins={len(twins)} recovered={recover(cross):.8f}"
          f" positive={pos:.6f} negative={neg:.6f} max_cross_loss={max(loss.values(), default=0)}")

    if m >= 256:
        # Reindex both prime rows from zero. Their sums shift by 2*(m+1).
        check_errors(m, [int(i in a) for i in indexes],
                     [int(i in b) for i in indexes],
                     [kernel[s] for s in sums])


def check_errors(m, a, b, kernel):
    rows = range(m)
    size = len(kernel)
    grid = range(size)
    w, bins = 5, 4
    left = [6*(m+i+1)-1 for i in rows]
    right = [n+2 for n in left]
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

    def project(q, h=0):
        return fsum(map(mul, kernel, q[h:]+q[:h]))

    def corr(x, y, h=0):
        # Unlike the cyclic projection, only multiply the overlapping entries.
        return fsum(map(mul, x[max(0, -h):], y[max(0, h):]))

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
    for h in range(1-m, m):
        assert abs(project(local, h)+project(mixed_a, h)-corr(a, b0, h)) < 1e-8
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
        if name == "balanced":
            assert corr(a, y) == 0
        print(f"M={m} {name} T={corr(a, y):.0f} local+={pos:.5f} local-={neg:.5f}"
              f" local={project(local):.5f} mixed={project(mixed_a)+project(mixed_b):.5f}"
              f" joint={project(joint):.5f} joint_inner={corr(da, dy):.5f}")


if __name__ == "__main__":
    for length in (64, 256, 512, 1024):
        check(length)
