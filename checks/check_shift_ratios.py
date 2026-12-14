"""Exact finite tests of the p/(p +/- 2) relations and sign interpolation."""
from functools import cache
from itertools import product
from math import gcd, isqrt, prod

from arithmetic import prime_table


@cache
def factors(n):
    out = []
    for d in range(2, isqrt(n) + 1):
        while n % d == 0:
            out.append(d)
            n //= d
    if n > 1:
        out.append(n)
    return tuple(out)


def determinant(matrix):
    """Integer Laplace expansion independent of the block decomposition."""
    if not matrix:
        return 1
    return sum((-1)**j * x * determinant([row[:j] + row[j+1:] for row in matrix[1:]])
               for j, x in enumerate(matrix[0]) if x)


def check_box(ps, shifts, caps):
    ns = [p + h for p, h in zip(ps, shifts)]
    pairs = [(i, j) for i, p in enumerate(ps) for j, q in enumerate(ps)
             if i < j and ns[i] == q and ns[j] == p]
    paired = {i for edge in pairs for i in edge}
    for z in (-2, -1, 0, 1, 2, 3):
        matrix = [[int(p == q) - z * factors(n).count(q) for q in ps]
                  for p, n in zip(ps, ns)]
        assert determinant(matrix) == (1 - z*z) ** len(pairs)

    values = set()
    for exponents in product(*(range(k+1) for k in caps)):
        values.add(prod(p**e * n**(k-e)
                        for p, n, k, e in zip(ps, ns, caps, exponents)))
    predicted = prod(caps[i] + caps[j] + 1 for i, j in pairs)
    predicted *= prod(k + 1 for i, k in enumerate(caps) if i not in paired)
    assert len(values) == predicted
    a, b = min(values), max(values)
    assert gcd(*values) == 1
    assert gcd(*(v-a for v in values)) == 2
    assert (b-a)//2 + 1 >= prod(k + 1 for k in caps)

    # Assign +1 outside the tested primes. Enumerate all prime signs inside.
    output = set()
    for signs in product((-1, 1), repeat=len(ps)):
        f = dict(zip(ps, signs))
        output.add(tuple(f[p] * prod(f.get(q, 1) for q in factors(n))
                         for p, n in zip(ps, ns)))
    for bits in product((-1, 1), repeat=len(ps)):
        assert (bits in output) == all(bits[i] == bits[j] for i, j in pairs)


def check_forward():
    limit = 30_000
    prime = prime_table(limit+4)
    ps = [p for p in range(5, limit+1) if prime[p]]
    # A finite stress test with deliberately free signs, not a density test.
    free = {p: (-1)**i for i, p in enumerate(ps) if not prime[p+2] and i % 5 == 0}
    wanted = {p: (-1)**(p // 7) for p in ps}
    f = {2: 1, 3: -1}

    def value(n):
        return prod(f[q] for q in factors(n))

    for p in ps:
        if p in f:
            continue
        if prime[p+2]:
            f[p+2] = free[p+2] if p+2 in free else wanted.get(p+2, 1) * value(p+4)
        f[p] = free[p] if p in free else wanted[p] * value(p+2)
    assert free and all(f[p] == v for p, v in free.items())
    assert all(f[p] * value(p+2) == wanted[p] for p in ps if p not in free)
    assert any(f[p] * value(p+2) != wanted[p] for p in free)
    assert any(prime[p+2] and p+2 in free for p in ps)
    print(f"Forward signs: {len(ps)} primes, {len(free)} free choices.")


def main():
    count = 0
    for ps in ((5,), (5, 7, 11, 13, 17, 19), (5, 7, 23, 29, 47),
               (11, 13, 37, 41, 43), (101, 103, 107, 109)):
        for shifts in product((-2, 2), repeat=len(ps)):
            for caps in ((1,) * len(ps), tuple(1 + i % 3 for i in range(len(ps)))):
                check_box(ps, shifts, caps)
                count += 1
    print(f"Determinants, products and attainable signs: {count} boxes.")
    check_forward()


if __name__ == "__main__":
    main()
