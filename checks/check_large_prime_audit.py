"""Finite tests for notes/phases/large_prime_audit.md. Standard library only."""
from math import fsum, isclose, isqrt, log, prod

from arithmetic import rough_mask, tables


def check_vaughan():
    # Work multiplicatively: exp(Lambda(n)) is a prime or 1.
    limit, cut = 2400, 7
    prime, mu = tables(limit)
    power = [1]*(limit+1)
    divisors = [[] for _ in range(limit+1)]
    for d in range(1, limit+1):
        if prime[d]:
            t = d
            while t <= limit:
                power[t] = d
                t *= d
        for n in range(d, limit+1, d):
            divisors[n].append(d)
    alpha = [sum(mu[a] for a in ds if a > cut) for ds in divisors]
    for n in range(cut+1, limit+1):
        terms = [(n//a, mu[a]) for a in divisors[n] if a <= cut]
        terms += [(power[b], -mu[a]) for a in divisors[n] if a <= cut
                  for b in divisors[n//a] if b <= cut]
        terms += [(power[b], alpha[n//b]) for b in divisors[n] if b > cut]
        assert prod(p**e for p, e in terms if e > 0) == (
            power[n]*prod(p**(-e) for p, e in terms if e < 0))
    print(f"Vaughan: {limit-cut} exact prime-power identities")


def run(x, w, y, t, *, feasible):
    prime, mu = tables(x)
    pre, outer, inner = (rough_mask(prime, a) for a in (w, y, t))
    root, L = isqrt(x), log(x)
    assert w <= y < t < root and y*y < root
    interval = range(x//2+1, x+1)
    h = [0.0]*(x+1)
    mark = bytearray(x+1)
    log_small = [0.0]*(x+1)
    for p in range(2, root+1):
        if prime[p]:
            height = log(p)/L
            for k in range((x//(2*p)+1)*p, x+1, p):
                log_small[k] += height
                mark[k] += int(p > t)
    # Independent row enumeration, including r=1 and the cutoff r<=y^2.
    model_scale = prod(p/(p-1) for p in range(2, w+1) if prime[p])

    def diff(k):
        return (log(k-2) if prime[k-2] else 0) - model_scale*pre[k-2]

    sums, short = [], []
    for q in range(root+1, x+1):
        if not prime[q]:
            continue
        for r in range(x//(2*q)+1, x//q+1):
            k = r*q
            assert q*q > x and r*r < x and not h[k]
            h[k] = log(q)/L
            if outer[r] and mu[r]:
                assert mu[k] == -mu[r]
                term = mu[r]*h[k]*diff(k)
                sums.append(term)
                if r <= y*y:
                    assert r == 1 or (r > y and prime[r])
                    short.append(term)
    candidates = [k for k in interval if outer[k] and mu[k]]
    for k in candidates:
        assert abs(h[k]+log_small[k]-log(k)/L) < 2e-14
    total = -fsum(mu[k]*h[k]*diff(k) for k in candidates)
    assert isclose(total, fsum(sums), abs_tol=1e-8)
    assert isclose(fsum(short), fsum(h[k]*diff(k)*(1 if prime[k] else -1)
                                    for k in candidates if h[k] and
                                    (prime[k] or any(prime[p] and k%p == 0 and prime[k//p]
                                                     for p in range(y+1, y*y+1)))),
                   abs_tol=1e-8)
    # The rescaled model M is 1 on its support. Use measured centering.
    middle = [k for k in candidates if pre[k-2] and not inner[k]]
    deep = [k for k in candidates if pre[k-2] and inner[k]]
    c = len(deep)/len(middle)
    mean = fsum(mark[k] for k in middle)/len(middle)
    h0 = fsum(h[k] for k in deep)-c*fsum(h[k] for k in middle)
    covariance = fsum((mark[k]-mean)*h[k] for k in middle)
    assert h0 > 0 > covariance
    tilt = -h0/covariance

    def phi(k):
        return 1 if inner[k] else -c+tilt*(mark[k]-mean)

    weights = [1+mu[k]*phi(k) for k in middle+deep]
    assert (0 <= min(weights) and max(weights) <= 2) == feasible
    assert all(not prime[k] or 1+mu[k]*phi(k) == 0 for k in deep)
    err0 = fsum(phi(k) for k in middle+deep)
    err1 = -fsum(h[k]*phi(k) for k in middle+deep)
    assert max(abs(err0), abs(err1)) < 1e-8
    print(f"feasible={feasible}, X={x}, w={w}, y={y}, t={t}, middle={len(middle)}, deep={len(deep)}")
    print(f"  c={c:.8f}, tilt={tilt:.8f}, middle coefficient range="
          f"[{min(map(phi,middle)):.8f}, {max(map(phi,middle)):.8f}]")
    print(f"  two-band error={-h0:.8f}, calibrated errors={err0:.3g}, {err1:.3g}")
    print(f"  actual A-M row sum={total:.8f}, including r<=y^2 part={fsum(short):.8f}")


if __name__ == "__main__":
    check_vaughan()
    run(10**6, 2, 2, 31, feasible=True)
    run(10**6, 2, 3, 107, feasible=False)
