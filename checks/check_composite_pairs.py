"""Exact checks for joint rough composites. Analytic distribution is external."""
from fractions import Fraction as F
from math import ceil, floor, gcd, isqrt

from arithmetic import prime_table, tables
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


def check_proper_divisor_bound():
    """Outward bounds for the two sieve corrections in the gap-two window."""
    theta, a, steps = F(".4899"), F(".1"), 1024
    s = theta/a
    assert 4 < s < 5 and 1 < (theta-F(1, 3))/a < 3
    dv, du = (s-4)/steps, (F(1, 3)-a)/steps
    correction = triples = corr_lo = triples_lo = 0
    for i in range(steps+1):
        u = a+i*du
        # Convex triple integrand: upper trapezoids and lower midpoints.
        h = log_bounds(2-3*u, 10)[1]/(u*(1-u))
        triples += ceil(SCALE*du*h/(2 if i in (0, steps) else 1))
        if i < steps:
            v = 2+i*dv
            mid = u+du/2
            triples_lo += floor(SCALE*du*log_bounds(2-3*mid, 10)[0]/(mid*(1-mid)))
            corr_lo += floor(SCALE*dv*log_bounds(v-1, 10)[0]/(v+dv)
                             *log_bounds((s-1)/(v+dv+1), 10)[0])
            left = log_bounds(v+dv-1, 10)[1]/v
            right = log_bounds((s-1)/(v+1), 10)[1]
            correction += ceil(SCALE*dv*left*right)
    first = log_bounds(s-1)
    second = log_bounds((theta-a)/(a*(3*theta-1)), 64)
    p_lower = (2*first[0]-second[1]-F(2*correction, SCALE))/theta
    lower = p_lower-F(triples, SCALE)/theta
    upper = (2*first[1]-second[0]-F(2*corr_lo+triples_lo, SCALE))/theta
    assert F(".186078") < lower <= upper < F(".186365")
    assert 2*lower-F(".365") > 2*F(".0035")
    assert 4+2*F(triples, SCALE)-p_lower < F("3.794")
    # b_* = log(18)/2. Bound the cancellation ratio in the zero-pair model.
    lo, hi = log_bounds(18, 96)
    assert F(".9355") < 1-upper/lo <= 1-lower/hi < F(".9357")
    assert 1-(F(".365")-lower)/lo > F(".9380")
    print("Gap-two ordinary term:", float(lower), float(upper))


def check_reflected_sieve(limit=512):
    """Sieve out common factors by scaling full reflected Liouville sums."""
    prime, mu = tables(limit)
    lam = [1]*(limit+1)
    for p in range(2, limit+1):
        if prime[p]:
            power = p
            while power <= limit:
                for k in range(power, limit+1, power):
                    lam[k] *= -1
                power *= p
    full = [sum(lam[k]*lam[n-k] for k in range(1, n)) for n in range(limit+1)]
    for n in range(2, limit+1):
        direct = sum(lam[k]*lam[n-k] for k in range(1, n) if gcd(k, n) == 1)
        assert direct == sum(mu[d]*full[n//d] for d in range(1, n+1) if n % d == 0)


def check_window(x):
    primes = prime_table(x)
    least = list(range(x+1))
    for p in range(isqrt(x), 1, -1):
        if primes[p]:
            for n in range(p*p, x+1, p):
                least[n] = p
    parity = bytearray(x+1)
    for n in range(2, x+1):
        parity[n] = 1-parity[n//least[n]]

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
        mass = left = right = joint = deduction = true = 0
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
            if wm and wn:
                a, b = 1-2*parity[m], 1-2*parity[n]
                mass += 1
                left += a
                right += b
                joint += a*b
                deduction += 1-primes[m]-primes[n]
                true += primes[m]*primes[n]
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
        assert left+right == 2*deduction
        assert mass+joint-2*deduction == 4*true
        assert 4*mass*true == (mass-left)*(mass-right)+mass*joint-left*right
        assert true == totals[2]-totals[1]-deduction
        print(f"X={x} shift={shift}: rough={mass}, signs={left,right,joint}, "
              f"D={deduction}, prime pairs={true}")
        # Same column order as the unweighted sample table in section 5.
        samples[shift] = (totals[2], totals[1], double)
        assert (mass, left, right, joint, deduction, true) == {
            2: (9706, -2094, -2174, 442, -2134, 3604),
            1500000: (25808, -5724, -5724, 1016, -5724, 9568),
        }[shift]
        print(f"X={x} shift={shift}: sample={samples[shift]}, "
              f"band to 1/6={totals[0]}, marked={marked}")
    return samples


if __name__ == "__main__":
    bounds()
    check_proper_divisor_bound()
    check_reflected_sieve()
    assert check_window(10**6) == {
        2: (49977, 48507, 32551),
        1500000: (102314, 98470, 71498),
    }
