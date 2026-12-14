"""Check a finite certificate for rigidity using only separated triple sums."""
from itertools import combinations

from arithmetic import prime_table
from window_data import factors, monoid_closure, private_large_factors


def check_local():
    x = 10_000
    n = 2 * x + 2
    prime = prime_table(n)
    gen = [m for m in range(5, n + 1, 2) if prime[m - 2]]
    _, proper = monoid_closure(gen, n)
    columns = {m: factors(m) for m in gen if m > x + 2}
    private = private_large_factors(columns, n)
    candidates = [m for m in private if not proper[m] and sum(columns[m].values()) % 2]
    assert len(candidates) == 182
    for h, expected in [(12, (18, 4)), (18, (6, 2))]:
        offsets = [t for t in range(-h, h + 1) if t not in (-2, 0, 2)]
        empty = {m for m in candidates if all(m + t not in columns for t in offsets)}
        hits = sum(prime[m] for m in empty)
        assert (hits, len(empty) - hits) == expected
        assert {10039, 16035} <= empty
        assert prime[10039] and not prime[16035] and private[16035] == 1069
        print(f"H={h} no edges: primes={hits} composites={len(empty)-hits}")
    assert 10039 + 11679 == 10603 + 11115
    assert {11679, 10603, 11115} <= columns.keys() - private.keys()


def common_differences(values, x):
    """Encode odd numbers in each block one bit per step of size two."""
    assert x % 32 == 0
    width = x // 16
    blocks = [0] * 16
    for m in values:
        i, offset = divmod(m - x - 2, width)
        assert 0 <= i < 16 and offset % 2 == 1
        blocks[i] |= 1 << (offset // 2)
    k = x // 100
    return {d for d in range(1, 2 * k + 1)
            if 2000 * d > x and all(bits & (bits >> d) for bits in blocks)}


def check_global():
    x = 256_000
    n = 2 * x + 2
    prime = prime_table(n)
    columns = {m: factors(m) for m in range(x + 3, n + 1, 2) if prime[m - 2]}
    private = private_large_factors(columns, n)
    all_values = set(columns)
    composites = {m for m in all_values if not prime[m]}
    retained = all_values - private.keys()
    assert retained < composites < all_values
    assert (len(all_values), len(composites), len(retained)) == (19920, 17904, 13882)
    a, b, c, d = 256365, 358449, 358911, 256035
    assert {a, b, c, d} <= retained and a * b == c * d and a + b != c + d
    assert all(abs(u - v) > x // 1000 for u, v in combinations((a, b, c, d), 2))
    for subset, gap in zip((all_values, composites, retained), (114, 114, 174)):
        values = sorted(subset)
        assert values[-1] - values[0] > 10 * (x // 1000)
        assert max(b - a for a, b in zip(values, values[1:])) == gap <= x // 1000
        positive = common_differences(values, x)
        k = x // 100
        missing = 2 * (2 * k - len(positive))
        assert missing == 256 and 4 * missing < k
        assert positive == set(range(129, 5121))
        print(f"size={len(values)} max_gap={gap} missing={missing}")


if __name__ == "__main__":
    check_local()
    check_global()
