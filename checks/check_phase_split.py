"""Finite algebra and data checks for phase_split.md. Standard library only."""
from cmath import exp
from collections import Counter
from fractions import Fraction as F
from math import comb, fsum, isclose, log, pi, prod

from check_prime_rows import rough_mask, tables


def evaluate(table, s, t):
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


def check(x, w, y, z, h):
    assert 2 <= w < y < z < x//2 and h%2 == 0
    prime, codes = tables(x)
    mu = memoryview(codes).cast("b")
    first, rough = rough_mask(prime, w), rough_mask(prime, y)
    norm = prod(F(p,p-1) for p in range(2,w+1) if prime[p])
    small = bytearray(x+1)
    large = bytearray(x+1)
    inc = bytes(list(range(1,256))+[255])
    for p in range(y+1,x+1):
        if prime[p]:
            block = small if p <= z else large
            block[p::p] = block[p::p].translate(inc)
    actual_logs, counts, model = {}, Counter(), Counter()
    signed = []
    for k in range(x//2+1,x+1):
        if not (first[k-2] and rough[k] and mu[k]):
            continue
        key = small[k], large[k]
        assert mu[k] == (-1)**sum(key)
        model[key] += norm
        if prime[k-2]:
            counts[key] += 1
            actual_logs.setdefault(key, []).append(log(k-2))
            signed.append(mu[k]*log(k-2))
    actual = {key:fsum(v) for key,v in actual_logs.items()}
    W = fsum(actual.values())
    m = evaluate(actual,-1,1)
    g = evaluate(actual,1,-1)
    full = evaluate(actual,-1,-1)
    corr = fsum(v*((-1)**a-m/W)*((-1)**b-g/W) for (a,b),v in actual.items())
    assert isclose(full,fsum(signed),abs_tol=1e-8)
    assert isclose(full,corr+m*g/W,abs_tol=1e-8)
    plus, minus = (W+m)/2, (W-m)/2
    p_plus = fsum(v for (a,b),v in actual.items() if a%2 == 0 and b%2)/plus
    p_minus = fsum(v for (a,b),v in actual.items() if a%2 and b%2)/minus
    assert isclose(full, W*(p_minus-p_plus)+m*(1-p_plus-p_minus),abs_tol=1e-8)
    # The parity-biased model has mass only where the full sign is +1.
    bad = {key:v*(1+(-1)**sum(key)) for key,v in model.items()}
    assert evaluate(bad,-1,-1)-evaluate(model,-1,-1) == sum(model.values())
    assert evaluate(bad,-1,1)-evaluate(model,-1,1) == evaluate(model,1,-1)
    assert bad.get((0,1),0) == 0
    assert counts[0,1] == sum(1 for k in range(x//2+1,x+1) if prime[k] and prime[k-2])
    diff = {key:actual.get(key,0)-float(v) for key,v in model.items()}
    residue = [fsum(v for key,v in diff.items() if sum(key)%h == i) for i in range(h)]
    roots = [exp(2j*pi*i/h) for i in range(h)]
    errors = [evaluate(diff,u,u) for u in roots]
    assert isclose(sum(abs(e)**2 for e in errors)/h,sum(v*v for v in residue),rel_tol=1e-10)
    assert abs(errors[h//2]-(full-float(evaluate(model,-1,-1)))) < 1e-7
    projection = sum(u.conjugate()*e for u,e in zip(roots,errors))/h
    assert abs(projection-residue[1]) < 1e-7
    for u in roots:
        assert abs(evaluate(bad,u,u)-evaluate(model,u,u)-evaluate(model,-u,-u)) < 1e-6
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
    check_polynomials()
    for size in (10**5,10**6,10**7):
        check(size,3,5,31,6)
    print("All checks passed.")
