"""Check exact signed decompositions, not asymptotic cancellation."""
from math import fsum, gcd, isqrt, log

from arithmetic import tables


def test_window(x, dmax):
    r = isqrt(isqrt(x))
    assert 1 < dmax < r and dmax**5 > x
    prime, mu = tables(x)
    lam = [0.0]*(x+1)
    short = [0.0]*(x+1)
    logn = [0.0]+[log(n) for n in range(1, x+1)]
    small = [[] for _ in range(x+1)]
    divisors = [[] for _ in range(x+1)]
    high_power = bytearray(x+1)
    marks = [[] for _ in range(x+1)]
    for p in range(2, x+1):
        if not prime[p]:
            continue
        power = p
        while power <= x:
            lam[power] = logn[p]
            if power <= dmax or power == p:
                for n in range(power, x+1, power):
                    (small if power <= dmax else marks)[n].append(power)
            else:
                for n in range(power, x+1, power):
                    high_power[n] = 1
            power *= p
    for d in range(1, r+1):
        if not mu[d]:
            continue
        for n in range(d, x+1, d):
            short[n] += mu[d]*logn[n//d]
            divisors[n].append(d)
    rows = range(x//2+1, x+1)
    f = [float(prime[n])*logn[n] for n in range(x+1)]
    b = [u-v for u, v in zip(f, short)]
    overflow = bytearray(x+1)
    for n in rows:
        if prime[n]:
            assert b[n] == 0
        if marks[n] and marks[n][-1]*r > x and not prime[n]:
            assert abs(b[n]+lam[n//marks[n][-1]]) < 1e-11
        radical = 1
        for d in divisors[n]:
            if prime[d]:
                radical *= d
        overflow[n] = radical > r
        if b[n] > 1e-10:
            assert overflow[n]
        if not overflow[n] and not prime[n]:
            expected = logn[n] if radical == 1 else lam[radical]
            assert abs(b[n]+expected) < 1e-10
    full, filtered, tagged, baseline, raw = [], [], [], [], []
    pos = neg = count = 0
    outside = []
    moments = [[0.0]*(dmax+1) for _ in range(dmax+1)]
    for m in range(x//2+1, x-1):
        n = m+2
        value = b[m]*b[n]
        raw.append(f[m]*f[n])
        baseline.append(f[m]*short[n]+short[m]*f[n]-short[m]*short[n])
        full.append(value)
        left = [(1, 1.0)]+[(d, -lam[d]/logn[m]) for d in small[m]]
        right = [(1, 1.0)]+[(d, -lam[d]/logn[n]) for d in small[n]]
        for d, u in left:
            for e, v in right:
                moments[d][e] += u*v*value
        z = value*fsum(u for d, u in left)*fsum(v for e, v in right)
        filtered.append(z)
        tag = 0.0
        for p in marks[m]:
            for q in marks[n]:
                assert p != q and gcd(m//p, n//q) in (1, 2)
                tag += value*logn[p]*logn[q]/(logn[m]*logn[n])
        tagged.append(tag)
        assert abs(tag) <= abs(z)+1e-8
        if abs(tag-z) > 1e-8:
            count += 1
            assert high_power[m] or high_power[n]
        if not overflow[m] and not overflow[n]:
            assert tag > -1e-9
            outside.append(tag)
        if tag < -1e-9:
            neg += 1
            assert any(b[j] > 0 and max(marks[j])*r <= x for j in (m, n))
        if tag > 1e-9:
            pos += 1
    assert abs(fsum(raw)-fsum(baseline)-fsum(full)) < 1e-7
    assert abs(fsum(filtered)-fsum(map(fsum, moments))) < 1e-7
    print('X R D, tagged positive/negative rows, prime-power differences:',
          x, r, dmax, pos, neg, count)
    print('discarded positive mass / X, retained sum / X:',
          round(fsum(outside)/x, 5), round((fsum(tagged)-fsum(outside))/x, 5))
    print('full, filtered, prime tags:', *(round(fsum(s), 3) for s in (full, filtered, tagged)))


def check_capacity(limit):
    prime, _ = tables(limit+2)
    closed = {}
    for p in range(3, limit+1, 2):
        if not prime[p]:
            continue
        reached = {p}
        if not prime[p+2]:
            n = p+2
            for r in range(3, isqrt(n)+1, 2):
                if n % r == 0:
                    reached.update(closed[r])
                    while n % r == 0:
                        n //= r
            if n > 1:
                reached.update(closed[n])
        closed[p] = reached
        for y in (3, 5, 10, 20, 50, 100):
            hits = [q for q in reached if y < q <= 2*y]
            assert fsum(log(q/2) for q in hits) <= log(p/2)+1e-10
    print('capacity: roots, bands', len(closed), 6)


if __name__ == '__main__':
    check_capacity(30000)
    test_window(10000, 7)
    test_window(100000, 13)
    test_window(200000, 17)
