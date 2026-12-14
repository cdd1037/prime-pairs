"""Finite checks for the nine correlations and the two-cutoff Gram bound."""
from itertools import product
from math import fsum, gcd, isclose, log, prod, sqrt

from arithmetic import tables

IDX = range(4)
ENTRIES = list(product(IDX, repeat=2))


def det(v):
    return v[0]*v[3]-v[1]*v[2]


def gram(columns):
    return [[fsum(v[i]*v[j] for v in columns) for j in IDX] for i in IDX]


def close(a, b):
    return all(isclose(a[i][j], b[i][j], rel_tol=1e-10, abs_tol=1e-6)
               for i, j in ENTRIES)


def split(matrix):
    # Start with Cholesky columns, then rotate opposite determinants to zero.
    root = [[0.0]*4 for _ in IDX]
    for i in IDX:
        for j in range(i+1):
            t = matrix[i][j]-fsum(root[i][k]*root[j][k] for k in range(j))
            if j == i:
                assert t > 0
                root[i][j] = sqrt(t)
            else:
                root[i][j] = t/root[j][j]
    cols = list(zip(*root))
    done = []
    while len(cols) > 1:
        cols.sort(key=det)
        a, b = cols.pop(0), cols.pop()
        if det(a)*det(b) >= 0:
            done.extend([a, b])
            break
        # det(a+t*b) has a positive root.
        linear = det([x+y for x, y in zip(a, b)])-det(a)-det(b)
        disc = sqrt(linear**2-4*det(a)*det(b))
        t = (-2*det(a)/(linear+disc) if linear >= 0 else (disc-linear)/(2*det(b)))
        norm = sqrt(1+t*t)
        done.append([(x+t*y)/norm for x, y in zip(a, b)])
        cols.append([(y-t*x)/norm for x, y in zip(a, b)])
    done.extend(cols)
    assert max(abs(det(c)) for c in done) < 1e-6
    assert close(gram(done), matrix)


def window(x, r, d, y, expected):
    prime, mu = tables(x)
    logs = [0.0]+[log(j) for j in range(1, x+1)]
    lo = x//2+1
    def sums(t):
        s = [0.0]*(x+1)
        for j in range(1, t+1):
            if mu[j]:
                for n in range((lo+j-1)//j*j, x+1, j):
                    s[n] += mu[j]*logs[n//j]
        return s
    sr, sd = sums(r), sums(d)
    def b(n):
        denom = 2*sqrt(logs[n])
        return (sr[n]+sd[n])/denom, (sr[n]-sd[n])/denom
    small = [p for p in range(2, y+1) if prime[p]]
    vectors, singles, comp, pairs = [], [], [], []
    for m in range(lo, x-1):
        n = m+2
        if any(m%p == 0 or n%p == 0 for p in small):
            continue
        v = [a*b0 for a in b(m) for b0 in b(n)]
        vectors.append(v)
        if prime[m]:
            singles.append(v)
        if prime[n]:
            singles.append(v)
        if prime[m] and prime[n]:
            pairs.append(logs[m]*logs[n])
        if not prime[m] and not prime[n]:
            comp.append(v)
    full, strips, g = map(gram, (vectors, singles, comp))
    zero = [[full[i][j]-strips[i][j] for j in IDX] for i in IDX]
    check = [row[:] for row in zero]
    check[0][0] += fsum(pairs)
    assert close(g, check)
    assert isclose(zero[0][3], zero[1][2], abs_tol=1e-6)
    reduced = [row[:] for row in zero]
    for k in (3, 2, 1):
        if reduced[k][k] == 0:
            assert all(reduced[i][k] == 0 for i in range(k))
            continue
        assert reduced[k][k] > 0
        for i, j in product(range(k), repeat=2):
            reduced[i][j] -= reduced[i][k]*reduced[k][j]/reduced[k][k]
    margin = reduced[0][0]
    if expected == 'singular':
        assert zero[3][3] == 0 and margin > 0
    elif expected == 'negative':
        assert margin < 0
    else:
        assert expected == 'positive' and margin > 0
        split(zero)
    print('X, R, D, y, overlap, last pivot:', x, r, d, y, len(pairs), round(margin, 3))


def integer_certificate():
    """Use two single-prime sums. No test here asks whether both ends are prime."""
    x = 100000
    prime, mu = tables(x)

    def b(n):
        def short(t):
            return sum(mu[d]*((n//d).bit_length()-1)
                       for d in range(1, t+1) if n%d == 0)
        r, d = short(31), short(11)
        return r+d, r-d

    def weight(m):
        a, u = b(m)
        c, v = b(m+2)
        return (4*a*c+3*a*v+3*u*c+2*u*v)**2

    rows = [(m, weight(m)) for m in range(x//2+1, x-1) if gcd(m*(m+2), 30) == 1]
    full = sum(t for m, t in rows)
    left = sum(t for m, t in rows if prime[m])
    right = sum(t for m, t in rows if prime[m+2])
    cap = (16*(x.bit_length()-1)**2)**2
    bound = (left+right-full+cap-1)//cap
    assert (full, left, right) == (30560280516, 16086201236, 15745522852)
    assert bound == 76
    print('Integer excess, cap, pair lower bound:', left+right-full, cap, bound)


def rectangles():
    # Condition on left 3, right 5. Use exact integer weights in place of logs.
    r, d = 23, 11
    prime, mu = tables(r)
    free = [p for p in range(7, r+1) if prime[p]]
    cuts = (r, d)
    boxes = [[p for p in free if t < 2*p <= 2*t] for t in cuts]
    def sums(n):
        return [sum(mu[j]*(30-j) for j in range(1, t+1) if n%j == 0) for t in cuts]
    # Independent CRT classes of the free primes, including multiplicities.
    rows = []
    for state in product((0, 1, 2), repeat=len(free)):
        weight = prod(p-2 for p, side in zip(free, state) if side == 0)
        left, right = [sums(s*prod(p for p, side in zip(free, state) if side == k))
                       for k, s in ((1, 3), (2, 5))]
        rows.append((state, weight, [a*b for a in left for b in right]))
    assert sum(w for _, w, _ in rows) == prod(free)
    for i, j in product(range(2), repeat=2):
        found = 0
        for a, b in product(boxes[i], boxes[j]):
            if a == b:
                continue
            found += 1
            # Centered coefficient by mixed finite difference, averaging other primes.
            total = [0]*4
            for state, w, row in rows:
                sa, sb = state[free.index(a)], state[free.index(b)]
                if sa == 2 or sb == 1:
                    continue
                w //= (1 if sa else a-2)*(1 if sb else b-2)
                for t in IDX:
                    total[t] += w*(1 if bool(sa) == bool(sb) else -1)*row[t]
            assert total[2*i+j] == (30-a)*(30-b)*(prod(free)//(a*b))
            assert all(total[t] == 0 for t in IDX if t//2 > i or t%2 > j)
        assert found


if __name__ == '__main__':
    integer_certificate()
    rectangles()
    window(10000, 10, 4, 1, 'positive')
    window(10000, 10, 4, 5, 'singular')
    window(100000, 17, 7, 5, 'positive')
    window(100000, 31, 11, 5, 'negative')
