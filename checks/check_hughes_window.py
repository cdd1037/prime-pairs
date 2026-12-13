"""Square-node interpolation, root-of-unity projections and two-band signs."""

from cmath import exp as cexp
from collections import Counter
from fractions import Fraction as F
from math import ceil, comb, exp, factorial, fsum, isclose, log, pi, prod

from arithmetic import rough_mask, tables


def evaluate(coeff, z):
    value = 0
    for a in reversed(coeff):
        value = value*z + a
    return value


def project(coeff, h):
    # g(k) = mu(k)^2 R_y(k) z^omega(k); coefficients use A-M.
    roots = [cexp(2j*pi*t/h) for t in range(h)]
    samples = [evaluate(coeff, z) for z in roots]
    estimate = sum(z.conjugate()*v for z, v in zip(roots, samples))/h
    direct = sum(coeff[1::h])
    assert abs(estimate-direct) < 1e-10 * max(1, sum(map(abs, coeff)))
    return estimate.real, max(map(abs, samples))


def exact_interpolation(k):
    # Discrete identities on every basis vector x^r, r=1,...,k.
    weights = [F(2*(-1)**(i-1)*factorial(k)**2,
                 i*i*factorial(k-i)*factorial(k+i)) for i in range(1, k+1)]
    extended = [v/(1+i*i) for i, v in enumerate(weights, 1)]
    extra = F(-1)
    for i in range(1, k+1):
        extra *= F(i*i, i*i+1)
    for r in range(1, k+1):
        row = [i**(2*r) for i in range(1, k+1)]
        assert sum(v*x for v, x in zip(weights,row)) == (r == 1)
        assert sum(v*x for v, x in zip(extended,row))+extra*(-1)**r == (r == 1)
    assert sum(map(abs, extended)) < F(6, 5)
    # A test with nonzero aliased coefficients, even when h < degree.
    coeff = [0]+[(-1)**r*(r*r+1) for r in range(1,k+1)]
    for h in (2, 3, 5, 7):
        project(coeff,h)


def factor_counts(prime, lo, hi):
    """Number of distinct prime factors in (lo, hi] for each integer."""
    counts = bytearray(len(prime))
    inc = bytes([*range(1, 256), 255])
    for p in range(lo+1, hi+1):
        if prime[p]:
            counts[p::p] = counts[p::p].translate(inc)
    return counts


def presieve(prime, w, y):
    norm = prod(F(p, p-1) for p in range(2, w+1) if prime[p])
    return rough_mask(prime, w), rough_mask(prime, y), norm


def check_window(x, prime, mu, omega):
    L = log(x)
    U = log(L)**3
    K = ceil(U)-1
    w = int(exp(L**0.5/2))
    y = int(exp(L/U))
    h = ceil(3*log(U))
    pre, rough, norm = presieve(prime, w, y)
    count = [0]*(K+1)
    logs = [[] for _ in range(K+1)]
    mass = [0]*(K+1)
    direct_abs = []
    for k in range(x//2+1,x+1):
        if not rough[k] or not mu[k]:
            continue
        r = omega[k]
        assert 1 <= r <= K and mu[k] == (-1)**r
        if prime[k-2]:
            assert pre[k-2]
            count[r] += 1
            logs[r].append(log(k-2))
        if pre[k-2]:
            mass[r] += 1
            direct_abs.append(abs((log(k-2) if prime[k-2] else 0)-float(norm)))
    observed = [fsum(values) for values in logs]
    model = [float(v*norm) for v in mass]
    coeff = [a-m for a,m in zip(observed,model)]
    twin_logs = [log(k-2) for k in range(x//2+1,x+1) if prime[k] and prime[k-2]]
    assert isclose(fsum(twin_logs),observed[1])
    assert isclose(fsum(direct_abs), sum(observed)+sum(model)-2*float(norm)*sum(count))
    assert float(norm)<log(x//2-2)
    filtered, phase_max = project(coeff,h)
    assert isclose(filtered-coeff[1],sum(coeff[1+h::h]),abs_tol=1e-6)
    # Lower cutoff h=2 tests actual mixing of r=1,3,5,...
    project(coeff,2)
    print(f"X={x}, floor(w)={w}, floor(y)={y}, K={K}, H={h}, twins={len(twin_logs)}")
    print(f"  max observed degree={max(r for r in range(K+1) if mass[r])}")
    print(f"  scaled by X/log X: A1={observed[1]*L/x:.8f}, M1={model[1]*L/x:.8f}, "
          f"filtered={filtered*L/x:.8f}, max phase={phase_max*L/x:.8f}")
    print(f"  scaled signed j=1 sum={evaluate(coeff,-1)*L/x:.8f}, "
          f"absolute sum={fsum(direct_abs)*L/x:.8f}")


def evaluate_bands(table, s, t):
    return sum(mass*s**a*t**b for (a, b), mass in table.items())


def check_polynomials():
    # Subset inversion on all subsets of an eight-element band.
    def subsets(mask):
        part = mask
        while part:
            yield part
            part = (part-1) & mask
        yield 0
    def g(mask):
        return (mask*mask + 3*mask) % 3 - 1
    coeff = [sum((-1)**(mask^q).bit_count()*g(q) for q in subsets(mask))
             for mask in range(256)]
    for mask in range(256):
        assert abs(coeff[mask]) <= 2**mask.bit_count()
        for degree in range(1,10):
            truncated = sum(coeff[t] for t in subsets(mask) if t.bit_count()<degree)
            assert abs(g(mask)-truncated) <= (1+3**degree)*comb(mask.bit_count(),degree)
    # Exact signed finite product and a correction for touching the endpoint.
    for sign in (-1, 1):
        probs = [F(1,p-1) for p in (7, 11, 13, 17, 19)]
        z = prod(1+(sign-1)*q for q in probs)
        by_subsets = sum(sign**mask.bit_count()*prod(
            p if mask & (1 << j) else 1-p for j,p in enumerate(probs))
            for mask in range(1 << len(probs)))
        assert z == by_subsets


def check_split(x, prime, mu, omega, w, y, z, h):
    assert 2 <= w < y < z < x//2 and h%2 == 0
    first, rough, norm = presieve(prime, w, y)
    small = factor_counts(prime, y, z)
    actual_logs, counts, model = {}, Counter(), Counter()
    signed = []
    for k in range(x//2+1,x+1):
        if not (first[k-2] and rough[k] and mu[k]):
            continue
        # rough[k] rules out p <= y, so the remaining factors exceed z.
        key = small[k], omega[k]-small[k]
        assert mu[k] == (-1)**sum(key)
        model[key] += 1
        if prime[k-2]:
            counts[key] += 1
            actual_logs.setdefault(key, []).append(log(k-2))
            signed.append(mu[k]*log(k-2))
    model = {key: n*norm for key, n in model.items()}
    actual = {key:fsum(v) for key,v in actual_logs.items()}
    W = fsum(actual.values())
    m = evaluate_bands(actual,-1,1)
    g = evaluate_bands(actual,1,-1)
    full = evaluate_bands(actual,-1,-1)
    corr = fsum(v*((-1)**a-m/W)*((-1)**b-g/W) for (a,b),v in actual.items())
    assert isclose(full,fsum(signed),abs_tol=1e-8)
    assert isclose(full,corr+m*g/W,abs_tol=1e-8)
    plus, minus = (W+m)/2, (W-m)/2
    p_plus = fsum(v for (a,b),v in actual.items() if a%2 == 0 and b%2)/plus
    p_minus = fsum(v for (a,b),v in actual.items() if a%2 and b%2)/minus
    assert isclose(full, W*(p_minus-p_plus)+m*(1-p_plus-p_minus),abs_tol=1e-8)
    # The parity-biased model has mass only where the full sign is +1.
    bad = {key:v*(1+(-1)**sum(key)) for key,v in model.items()}
    assert evaluate_bands(bad,-1,-1)-evaluate_bands(model,-1,-1) == sum(model.values())
    assert evaluate_bands(bad,-1,1)-evaluate_bands(model,-1,1) == evaluate_bands(model,1,-1)
    assert bad.get((0,1),0) == 0
    assert counts[0,1] == sum(1 for k in range(x//2+1,x+1) if prime[k] and prime[k-2])
    diff = {key:actual.get(key,0)-float(v) for key,v in model.items()}
    residue = [fsum(v for key,v in diff.items() if sum(key)%h == i) for i in range(h)]
    roots = [cexp(2j*pi*i/h) for i in range(h)]
    errors = [evaluate_bands(diff,u,u) for u in roots]
    assert isclose(sum(abs(e)**2 for e in errors)/h,sum(v*v for v in residue),rel_tol=1e-10)
    assert abs(errors[h//2]-(full-float(evaluate_bands(model,-1,-1)))) < 1e-7
    projection = sum(u.conjugate()*e for u,e in zip(roots,errors))/h
    assert abs(projection-residue[1]) < 1e-7
    for u in roots:
        assert abs(evaluate_bands(bad,u,u)-evaluate_bands(model,u,u)-evaluate_bands(model,-u,-u)) < 1e-6
    print(f"X={x}, w={w}, y={y}, z={z}, H={h}, cases={sum(counts.values())}, "
          f"twins={counts[0,1]}")
    print(f"  means: middle={m/W:.8f}, large={g/W:.8f}, full={full/W:.8f}, "
          f"covariance={corr/W:.8f}")
    print(f"  conditional large-odd probabilities: p+={p_plus:.8f} p-={p_minus:.8f}")
    print(f"  joint signs (++,+-,-+,--):",
          [sum(n for (a,b),n in counts.items() if 2*(a%2)+b%2 == s) for s in range(4)])
    print(f"  toy ratio E_pi/model mass={errors[h//2].real/float(sum(model.values())):.8f}, "
          "biased example ratio=1 exactly")


if __name__ == "__main__":
    for degree in (1,2,8,24,64):
        exact_interpolation(degree)
    print("Interpolation and phase checks passed.")
    check_polynomials()
    for size in (10**5, 10**6, 10**7):
        primes, mobius = tables(size)
        omega = factor_counts(primes, 1, size)
        check_window(size, primes, mobius, omega)
        check_split(size, primes, mobius, omega, 3, 5, 31, 6)
    print("All checks passed.")
