"""Exact checks of (1), the distinct labels and the variance in rough-rows.md."""

from collections import Counter
from math import gcd, isqrt

X, B, Z = 20_000_000, 256, 1031
assert 4 * B < Z
N = X // B + 1
sieve = bytearray(b'\1') * (N + 1)
sieve[:2] = b'\0\0'
for k in range(2, isqrt(N) + 1):
    if sieve[k]:
        sieve[k*k::k] = bytes((N - k * k) // k + 1)
primes = [r for r in range(2, N + 1) if sieve[r]]
assert N >= isqrt(2 * X) and N < Z * Z


def inert(r):
    return r > 3 and r % 3 == 1 and pow(2, (r - 1) // 3, r) != 1


def factors(a):
    for p in primes:
        if p * p > a:
            break
        while a % p == 0:
            yield p
            a //= p
    if a > 1:
        yield a


bad = [r for r in primes if r <= Z and inert(r)]
rows = {}
seen = set()
endpoint_clean = 0
pairs = 0
for m in primes:
    if m <= Z:
        continue
    first = B + (pow(m, -1, 54) - B) % 54
    counts = Counter()
    names = set()
    for b in range(first, 2 * B, 54):
        t = 2 * b * m + 1
        u = t - 2
        if not X < t <= 2 * X or any((b * t * u) % r == 0 for r in bad):
            continue
        assert t % 108 == 3 and gcd(u * t, m) == 1 and t not in seen
        seen.add(t)
        assert all(p <= Z for p in factors(b))
        assert (t - 1) // (2 * m) == b
        large = [p for a in (t, u) for p in factors(a) if p > Z]
        assert names.isdisjoint(large)
        names.update(large)
        counts[sum(map(inert, large))] += 1
    if counts:
        rows[m] = counts
        pairs += counts.total() * (counts.total() - 1)
        endpoint_clean += counts[0]

total = sum(rows.values(), Counter())
D = total.total()
E = sum(c.total() for m, c in rows.items() if not inert(m))
C = sum(c[0] for m, c in rows.items() if not inert(m))
degrees = range(max(total) + 1)
variance = sum((D*c[j] - c.total()*total[j])**2
               for c in rows.values() for j in degrees)
assert (D*C-E*endpoint_clean)**2 <= len(rows) * variance
assert pairs and 0 < C < E < D and endpoint_clean > C
print(len(rows), 'rough rows,', D, 'parameters,', pairs,
      'ordered pairs,', max(total) + 1, 'coefficients checked')
