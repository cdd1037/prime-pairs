"""Sparse visible divisor identity. All boundary and coefficient checks are exact."""
from fractions import Fraction as F
from itertools import combinations
from math import comb, factorial, prod

from arithmetic import prime_table
from sieve_bounds import GOLDBACH, TWINS, level, log_bounds


# Row j-1 is indexed by the number of small entries among j-1 other labels.
Q = (
    (1,),
    (-F(1, 2), -1),
    (F(1, 6), F(1, 2), F(3, 2)),
    (0, -F(1, 6), -F(5, 6), -F(7, 2)),
    (-F(1, 30), 0, F(1, 3), F(13, 6), F(23, 2)),
)


def check_residual(k):
    # Once y is selected, exactly the empty complement and single small
    # complements are invisible. Include the empty selected subset.
    for n in range(1, k+1):
        for m in range(n+1):
            value = sum(comb(m, i)*comb(n-m, j)*Q[i+j][i]
                        for i in range(m+1) for j in range(n-m+1)
                        if n-m-j or m-i >= 2)
            if m < n:
                assert value == int(n == 1)
            elif n == k:
                assert value == (-1)**n*factorial(n-1)
    # All possible counts in the exceptional sum for a single large label.
    for m in range(14):
        residue = sum((-1)**i*factorial(i)*comb(m, i)
                      for i in range(min(m, k-1)+1) if m-i <= 1)
        assert residue == int(m == 0) + int(m == k)*(-1)**(k-1)*factorial(k)


def marked_coefficient(k, j, small):
    base = (-1)**j*factorial(j-1) if small == j-1 else 0
    return base+k*Q[j-1][small]


def layer_bounds(a, k):
    b = (k+1)*a/k
    assert b < 2*a and k*b == (k+1)*a < F(1, 2)
    caps = [F(1)]
    for j in range(1, k+1):
        small = factorial(j)*(1-(j-1)*a) if j < k else factorial(j)*b
        mixed = factorial(j-1)*(1-b-(j-1)*a)
        marked = (1-k*a)*max(abs(marked_coefficient(k, j, s)) for s in range(j))
        caps.append(max(small, mixed, marked))
    return caps


def coefficients(k, selected, small, marked):
    """Write the visible weight as a constant plus a sum of individual logs."""
    j = len(selected)
    if not j:
        return 1, 0, ()
    if j > k:
        return 0, 0, ()
    large = [i for i in selected if not small[i]]
    if not large:
        sign = (-1)**j
        if j == k:
            return 0, sign*factorial(j-1), selected
        return sign*factorial(j), -sign*(j-1)*factorial(j-1), selected
    for i in large:
        if marked[i]:
            return 0, marked_coefficient(k, j, j-len(large)), (i,)
    if len(large) == 1:
        return 0, (-1)**j*factorial(j-1), large
    return 0, 0, ()


def check_tuple(k, small, marked, visible, exponents=None, caps=None):
    """Compare log coefficients label by label, using sum x_i = 1."""
    n = len(small)
    assert sum(marked) <= 1
    result = [F(0)]*n
    const = 0
    for j in range(min(n, k)+1):
        for selected in combinations(range(n), j):
            if not visible(selected):
                continue
            c, w, indices = coefficients(k, selected, small, marked)
            if exponents is not None:
                assert abs(c+w*sum(exponents[i] for i in indices)) <= caps[j]
            const += c
            for i in indices:
                result[i] += w
    target = [int(n == 1)+k*int(n == 2 and mark) for mark in marked]
    assert [v+const for v in result] == target, (small, marked, result, const, target)


def check_patterns(a, k, caps):
    b = (k+1)*a/k

    def check(x):
        assert sum(x) == 1 and min(x) >= a
        small = [t < b for t in x]
        marked = [k*a <= 1-t < (k+1)*a for t in x]
        check_tuple(k, small, marked, lambda s: sum(x[i] for i in s) <= 1-b, x, caps)

    # Endpoints, including the interior cut b and an all-small residual.
    for r in (a, b, k*a, (k+1)*a, F(1, 2)):
        check((r, 1-r))
    for n in range(1, int(1/a)+1):
        check((F(1, n),)*n)
    for r in (a, (a+b)/2):
        check((r,)*k+(1-k*r,))
    check((a,)*(k-1)+(b, 1-(k-1)*a-b))

    # Exhaust the combinatorial types, including some geometrically empty ones.
    count = 0
    for n in range(1, int(1/a)+1):
        for s in range(n+1):
            if s*a+(n-s)*b > 1 or (s == n and n*b <= 1):
                continue
            small = [i < s for i in range(n)]
            for flag in (False, True):
                if flag and (s == n or not 2 <= n <= k+1 or (s == n-1 and s != k)):
                    continue
                if not flag and n == k+1 and s == k:
                    continue
                marked = [flag and i == n-1 for i in range(n)]

                def visible(subset):
                    missing = n-len(subset)
                    return missing >= 2 or (missing == 1 and sum(i >= s for i in subset) < n-s)

                check_tuple(k, small, marked, visible)
                count += 1
    return count


def check_integers(a, k, stop=4096):
    """Test actual divisors. Compare integer powers without evaluating logarithms."""
    b = (k+1)*a/k
    low, high = 1-(k+1)*a, 1-k*a
    prime = prime_table(stop)
    factors = [[] for _ in range(stop+1)]
    for p in range(2, stop+1):
        if prime[p]:
            for m in range(p, stop+1, p):
                factors[m].append(p)
    count = 0
    for m in range(2, stop+1):
        ps = factors[m]
        if prod(ps) != m or ps[0]**a.denominator < m**a.numerator:
            continue
        small = [p**b.denominator < m**b.numerator for p in ps]
        marked = [m**low.numerator < p**low.denominator
                  and p**high.denominator <= m**high.numerator for p in ps]
        check_tuple(k, small, marked,
                    lambda s: prod(ps[i] for i in s)**b.denominator <= m**(b.denominator-b.numerator))
        count += 1
    return count


def check_cost(case, k):
    # Conditional arithmetic inputs are separate from these integral calculations.
    lower, upper = [case.scale*k*v for v in log_bounds(F(k+1, k))]
    if case == TWINS:
        assert F("3.570296") < lower < upper < F("3.570297")
        a, b = F(2, 5), F(5, 12)
        assert level(a) == F(11, 20) and level(b) == F(9, 16)
        split = [16*u+32*v for u, v in zip(log_bounds(F(6, 5)),
                 log_bounds(b*(1+3*a)/(a*(1+3*b))), strict=True)]
        assert F("3.504317") < split[0] < split[1] < F("3.504318")
    else:
        assert F("7.292862") < lower < upper < F("7.292863")


if __name__ == "__main__":
    for case, k, expected in ((TWINS, 4, F(46, 3)), (GOLDBACH, 5, F(101, 2))):
        a = case.cuts[0]
        check_residual(k)
        caps = layer_bounds(a, k)
        assert sum(caps) == expected
        patterns = check_patterns(a, k, caps)
        integers = check_integers(a, k)
        check_cost(case, k)
        print(f"{case.name}: {patterns} label patterns, {integers} squarefree integers, "
              f"layer bounds {', '.join(map(str, caps))}, sum {expected}")
