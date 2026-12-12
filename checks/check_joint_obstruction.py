"""Exact finite checks for the two cutoffs in joint_obstruction.md."""

from fractions import Fraction as F
from random import Random

from check_prime_rows import rough_mask, tables


def check(x, w, y, z, target):
    # Toy cutoffs. The proof uses logarithmic weights and growing cutoffs.
    assert w >= 3 and w < y < z < x // 2
    prime, codes = tables(x)
    mu = memoryview(codes).cast("b")
    pre, outer, inner = (rough_mask(prime, a) for a in (w, y, z))
    positions = [k for k in range(x//2+1, x+1) if pre[k-2]]
    middle = sum(mu[k]**2 for k in positions if outer[k] and not inner[k])
    deep = sum(mu[k]**2 for k in positions if inner[k])
    assert middle >= deep > 0
    c = F(deep, middle)
    # Uniform starting mass 1 instead of the constant M_w on its support.
    def perturb(k):
        return mu[k] * (inner[k] - c * (outer[k] - inner[k]))

    counts = {t: F(0) for t in range(1, y+1)}
    deep_count = F(0)
    selected_mass = {}
    removed = 0
    for k in positions:
        change = perturb(k)
        mass = 1 + change
        assert 0 <= mass <= 2
        if prime[k]:
            assert mass == 0
            removed += 1
        if change:
            for t in counts:
                # All modified positions have no prime factor <= y.
                assert k % t != 0 or t == 1
                counts[t] += change * mu[k]
            deep_count += inner[k] * change * mu[k]
        if mass and 2*(k-2) != target:
            selected_mass[k-2] = mass
    assert removed > 0 and not any(counts.values()) and deep_count == deep
    # Connect the positions, excluding the possible loop at target / 2.
    pool = set(selected_mass)
    rng = Random(20261212)
    subset = set()
    max_size = 0
    while pool:
        component = set()
        todo = [pool.pop()]
        while todo:
            v = todo.pop()
            component.add(v)
            for u in (v-2, v+2, target-v):
                if u in pool:
                    todo.append(u)
                    pool.remove(u)
        assert len(component) <= 4
        max_size = max(max_size, len(component))
        # Use an exact rational toy marginal mass/8 per vertex.
        total = 8 * middle
        draw = rng.randrange(total)
        for v in sorted(component):
            part = selected_mass[v] * middle
            assert part.denominator == 1
            draw -= int(part)
            if draw < 0:
                subset.add(v)
                break
    assert subset and not any(prime[n+2] or n+2 in subset or target-n in subset
                              for n in subset)
    print(f"X={x}, N={target}, w={w}, y={y}, z={z}, M={middle}, D={deep}, "
          f"c={c}, prime positions removed={removed}, max component={max_size}, "
          f"selected={len(subset)}")
    print(f"  signed error before sampling: t<=y: 0, t=z: {deep_count}")


if __name__ == "__main__":
    for size in (100_000, 1_000_000):
        check(size, 5, 7, 173, 3*size//2)
