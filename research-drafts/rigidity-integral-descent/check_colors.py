"""Regression and exhaustive small tests for Section 29."""
from colors import (cubic_system, dot, factorint, gcd, kernel3, level,
                    patterns, prod, product, recover)


def canonical(v):
    a = tuple((x-v[0]) % 3 for x in v)
    return min(a, tuple(-x % 3 for x in a))


def blocks_for(f, primes, v):
    return [prod(p**(f[p] % 3) for p, c in zip(primes, v) if c == i)
            for i in range(3)]


def check():
    assert cubic_system(factorint(level(7))) == ([2, 17, 31], {31: [0, 2, 1]})
    assert (1 + 4*level(7)) % 27 == 9
    for p, y, z in [(5, 2, 4), (7, 3, 5)]:
        assert (y*z*(y+z)-level(7)) % p == 0
        assert y*(y+2*z) % p or z*(z+2*y) % p
    primes, rows = cubic_system(factorint(level(851)))
    assert list(map(canonical, patterns(primes, rows))) == [(0, 1, 2, 1)]
    count = 0
    for a, b in product(range(1, 46), repeat=2):
        f = factorint(a*b*(a+b))
        primes, rows = cubic_system(f)
        m, g = (a, b, a+b), gcd(a, b)
        v = [next(i for i, y in enumerate(m) if (y//g) % p == 0)
             for p in primes]
        assert all(dot(v, row) % 3 == 0 for row in rows.values())
        if len(set(v)) == 3:
            assert canonical(v) in map(canonical, patterns(primes, rows))
        blocks = blocks_for(f, primes, v)
        B = prod(p**(e//3) for p, e in f.items())
        if max(blocks) > 3*B**6:
            assert recover(blocks, B) == tuple(sorted(m))
            count += 1
    for x in range(-100, 101):
        primes, rows = cubic_system(factorint(abs(level(x))))
        n = len(primes)
        if not n:
            continue
        kernel = [v for v in product(range(3), repeat=n)
                  if all(dot(v, r) % 3 == 0 for r in rows.values())]
        assert len(kernel) == 3**len(kernel3(rows.values(), n))
        assert sorted(map(canonical, patterns(primes, rows))) == sorted(
            {canonical(v) for v in kernel if len(set(v)) == 3})
    print("2025 triples,", count, "short recoveries, 201 levels checked")


if __name__ == "__main__":
    check()
