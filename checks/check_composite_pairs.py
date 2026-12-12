"""Exact checks for joint rough composites. Analytic distribution is external."""
from fractions import Fraction as F
from math import ceil, floor, isqrt

from arithmetic import prime_table
from sieve_bounds import log_bounds

N = 4000
SCALE = 10**12


def ceil_div(a, b):
    return -(-a//b)


def buchstab():
    # Grid indexed by v*N. K(v)=v*w(v) is increasing in the weak sense.
    low = [SCALE]*(2*N+1)
    high = low.copy()
    for j in range(N, 8*N):
        # Increment on [1+j/N, 1+(j+1)/N] is integral of K(v)/v.
        low.append(low[-1]+low[j]//(j+1))
        high.append(high[-1]+ceil_div(high[j+1], j))
    assert low[3*N] <= SCALE*(1+log_bounds(2)[0]) <= high[3*N]
    return low, high


def log_grid():
    # log(j/(2N)), for arguments from 1 to 5/2.
    low, high = [0]*(2*N+1), [0]*(2*N+1)
    for j in range(2*N+1, 5*N+1):
        l, h = log_bounds(F(j, 2*N), terms=12)
        low.append(floor(SCALE*l))
        high.append(ceil(SCALE*h))
    return low, high


def bounds():
    k0, k1 = buchstab()
    l0, l1 = log_grid()
    # A(t) = integral from 2 to t of log(w-1)/w.
    a0, a1 = [0]*(2*N+1), [0]*(2*N+1)
    for j in range(2*N, 7*N//2):
        a0.append(a0[-1]+l0[2*(j-N)]//(j+1))
        a1.append(a1[-1]+ceil_div(l1[2*(j+1-N)], j))
    # Lower f(9/2), upper F(9/2), after normalization.
    extra = sum(a0[j-N]//(j+1) for j in range(3*N, 7*N//2))
    lower = 4*(log_bounds(F(7, 2))[0]+F(extra, SCALE))
    upper = 4*(1+F(a1[-1], SCALE))
    gap9 = ((F(k0[9*N], SCALE)-1)*lower-upper,
            (F(k1[9*N], SCALE)-1)*upper-lower)
    gap6 = ((F(k0[6*N], SCALE)-1)*4*log_bounds(2)[0]-4,
            (F(k1[6*N], SCALE)-1)*4-4*log_bounds(2)[0])
    gap3_upper = 4*log_bounds(2)[1]
    # Endpoint lower sum of 4(K(v)-1)*log(v/2-2)/(v/2-1), v in [6,9].
    direct = F(sum(8*(k0[j]-SCALE)*l0[j-4*N]//((j+1-2*N)*SCALE)
                   for j in range(6*N, 9*N)), SCALE)
    k3_upper = 1+log_bounds(2)[1]
    double = lower*(F(k0[9*N], SCALE)-k3_upper)-upper*k3_upper
    assert lower > F("5.0209") and upper < F("5.0861")
    assert F(k0[9*N], SCALE) > F("5.0526") and k3_upper < F("1.69315")
    assert double > F("8.25")
    print("Both least factors in the band, lower bound:", float(double))
    print("K(9):", k0[9*N]/SCALE, k1[9*N]/SCALE)
    print("Linear factors:", float(lower), float(upper))
    print("D(1/9), D(1/6):", *(float(x) for x in gap9+gap6))
    print("Marked, difference to 1/6, difference to 1/3:",
          *(float(x) for x in (direct, gap9[0]-gap6[1], gap9[0]-gap3_upper)))
    assert F("15.26") < gap9[0] < gap9[1] < F("15.60")
    assert F("2.56") < gap6[0] < gap6[1] < F("6.71")
    assert direct > F("7.36")
    assert gap9[0]-gap6[1] > F("8.55")
    assert gap9[0]-gap3_upper > F("12.48")


def check_window(x):
    primes = prime_table(x)
    least = list(range(x+1))
    for p in range(isqrt(x), 1, -1):
        if primes[p]:
            for n in range(p*p, x+1, p):
                least[n] = p

    def entry(m, n, power):
        z, w = least[m]**power > x, least[n]**power > x
        p, q = primes[m], primes[n]
        b, d = z-p, w-q
        assert b >= 0 and d >= 0
        gap = z*d-p*w
        assert b*d-gap == p*q
        return b*d, gap

    samples = {}
    for sign, shift in ((1, 2), (-1, 3*x//2)):
        totals = [0, 0, 0]
        double = 0
        marked = [0, 0]
        for m in range(x//2+1, x+1):
            n = sign*m+shift
            if not x//2 < n <= x:
                continue
            both, gap = entry(m, n, 9)
            for j, power in enumerate((6, 3)):
                rest, later = entry(m, n, power)
                band = both and min(least[m], least[n])**power <= x
                assert both-rest == gap-later == band
                totals[j] += band
            totals[2] += both
            zm, zn = least[m]**9 > x, least[n]**9 > x
            wm, wn = least[m]**3 > x, least[n]**3 > x
            paired = (zm-wm)*(zn-wn)
            assert paired == (both and max(least[m], least[n])**3 <= x)
            assert paired == (zm-wm)*zn-zm*wn+wm*wn
            double += paired
            if both:
                for i, (a, b) in enumerate(((m, n), (n, m))):
                    r = least[a]
                    if r**6 <= x and least[a//r] > r and least[b] > r:
                        assert r**9 > x and shift % r != 0
                        assert b % r == (shift if not i else -sign*shift) % r
                        marked[i] += 1
        assert 0 < min(marked) and sum(marked) <= totals[0] < totals[1] < totals[2]
        assert 0 < double < totals[1]
        # Same column order as the unweighted sample table in section 5.
        samples[shift] = (totals[2], totals[1], double)
        print(f"X={x} shift={shift}: sample={samples[shift]}, "
              f"band to 1/6={totals[0]}, marked={marked}")
    return samples


if __name__ == "__main__":
    bounds()
    assert check_window(10**6) == {
        2: (49977, 48507, 32551),
        1500000: (102314, 98470, 71498),
    }
