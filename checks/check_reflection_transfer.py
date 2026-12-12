"""Finite checks for notes/core/reflection_transfer.md, standard library only."""
from cmath import exp
from collections import Counter
from math import fsum, pi

from arithmetic import prime_table


def convolve(a, b):
    return Counter(i+j for i in a for j in b)


def check(m):
    prime = prime_table(12*m+2)
    indexes = set(range(m+1, 2*m+1))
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
    def transform(seq, j):
        return sum(v*roots[j*s % size] for s, v in seq.items())
    phase = []
    for j in range(size):
        z = transform(left, j)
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


if __name__ == "__main__":
    for length in (64, 256, 512, 1024):
        check(length)
