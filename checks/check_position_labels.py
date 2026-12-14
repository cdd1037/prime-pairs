"""A six-step label separates one old pair but still leaves mixed classes."""
from collections import Counter

from arithmetic import prime_table
from window_data import factors, monoid_closure, private_large_factors


def check():
    x, shift = 10_000, 6
    limit = 2 * x + 2
    prime = prime_table(limit)
    generators = [p + 2 for p in range(3, limit - 1) if prime[p]]
    _, reducible = monoid_closure(generators, limit)
    columns = {n: factors(n) for n in generators if n > x + 2}
    # Compute uniqueness in the full window, before any filtering.
    private = private_large_factors(columns, limit)
    labels = {n: int(n + shift in columns) for n in private
              if n + shift <= limit and not reducible[n]
              and sum(columns[n].values()) % 2 == 1}

    # Only now consult the second endpoint's primality to audit each class.
    counts = Counter((bit, prime[n]) for n, bit in labels.items())
    assert counts == {(0, 1): 109, (0, 0): 34, (1, 1): 28, (1, 0): 11}
    assert labels[10009] != labels[17185]
    assert labels[10333] == labels[17185] == 1
    assert prime[10009] and prime[10333] and not prime[17185]
    assert private[17185] == 491 and private[10333] == 10333
    for n in (10009, 10333, 17185):
        assert [m for m in columns if m % private[n] == 0] == [n]
        assert labels[n] == prime[n + shift - 2]
    for bit in (0, 1):
        print(f"shift={shift} label={bit} primes={counts[bit, 1]} composites={counts[bit, 0]}")


if __name__ == "__main__":
    check()
