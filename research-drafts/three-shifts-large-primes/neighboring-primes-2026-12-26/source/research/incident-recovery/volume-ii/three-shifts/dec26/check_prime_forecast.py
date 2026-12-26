"""Finite checks for prime-forecast.md. The sieve bounds are analytic."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import gcd, isqrt, lcm

# Use the outward constants from the cited single-site checks.
moment = sum(j * b for j, b in enumerate((0, 382712, 52427, 949)))
total = 3 * Fraction(1206, 1000) * Fraction(3, 2) * Fraction(moment, 10**6)
assert total < Fraction(2662, 1000)
assert Fraction(978, 1000) - total / 3 > Fraction(908, 10000)


def primes(n):
    return [r for r in range(2, n + 1)
            if all(r % q for q in range(2, isqrt(r) + 1))]


# The single-progression and complementary-cofactor sieve have
# respectively three distinct roots, when all classes are tested.
root_checks = 0
for a, b in product(range(1, 17), repeat=2):
    step = lcm(a, b)
    for i, j in combinations(range(3), 2):
        if (j - i) % gcd(a, b):
            continue
        start = next(t for t in range(step) if (t-i) % a == (t-j) % b == 0)
        for r in primes(41):
            if r <= 3:
                continue
            assert Fraction(r, r-3) <= 1 + Fraction(10, r)
            if step % r == 0:
                continue
            rows = []
            for n in range(r):
                t = start + n * step
                rows.append(((t-i)//a, (t-j)//b, t-(3-i-j)))
            assert all(sum(x % r == 0 for x in col) == 1 for col in zip(*rows))
            assert all(sum(x % r == 0 for x in row) <= 1 for row in rows)
            root_checks += 1


def scores(rows, split):
    u, v = Counter(), Counter()
    empty = clean = 0
    for row in rows:
        assert len(row) <= 2
        clean += all(p in split for p in row)
        if not row:
            empty += 1
            continue
        if len(row) == 1 or min(row) in split:
            u[max(row)] += 1
        if len(row) == 2:
            v[min(row)] += 1
    assert empty + sum(u[p] for p in split) == clean
    assert sum(v[p] for p in split) <= sum(u.values())
    assert empty + sum(u.values()) + sum(v.values()) >= len(rows)
    return u, v


# Exhaust all binary label tables on a weighted two-entry system.
names = tuple(p for p in primes(70) if p % 3 == 1)
rows = [row for k in range(3) for row in combinations(names, k)
        for _ in range(1 + sum(row) % 5)]
tables = {}
for bits in product((False, True), repeat=len(names)):
    tables[bits] = scores(rows, {p for p, flag in zip(names, bits) if flag})
for bits, (u, v) in tables.items():
    for i, p in enumerate(names):
        others = bits[:i] + (False,) * (len(names) - i)
        assert tables[others][0][p] == u[p]
        assert tables[(False,) * len(names)][1][p] == v[p]


# Check actual shift data using integer power comparisons, gamma=1/100.
X = 2**20
ps = primes(isqrt(2*X))
rows = []
for t in range(X + 1 + (3 - X - 1) % 108, 2*X + 1, 108):
    factors = Counter()
    for u in (t, t-1, t-2):
        for p in ps:
            if p*p > u:
                break
            while u % p == 0:
                factors[p] += 1
                u //= p
        if u > 1:
            factors[u] += 1
    if any(p**4 <= X and p % 3 == 1 and pow(2, (p-1)//3, p) != 1
           for p in factors):
        continue
    row = sorted(p for p in factors if p**4 > X and p % 3 == 1)
    if (len(row) > 2 or any(factors[p] > 1 or not X**26 <= p**100 <= X**99
                            for p in row)):
        continue
    if len(row) == 2 and row[1]**100 < row[0]**100 * X:
        continue
    rows.append(row)
assert all(any(len(row) == k for row in rows) for k in range(3))
split = {p for row in rows for p in row if pow(2, (p-1)//3, p) == 1}
scores(rows, split)
print(root_checks, "root checks,", len(tables), "tables,", len(rows), "actual rows")
