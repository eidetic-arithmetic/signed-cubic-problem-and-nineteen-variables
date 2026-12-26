"""Exact finite checks for inert-ratios.md. W and Z are separated by hand."""

from collections import Counter
from fractions import Fraction
from math import gcd, isqrt

X, B, W, Z = 60_000_000, 128, 257, 1031
assert 2 * B < W and Z > 4 * B
N = X // B + 1
sieve = bytearray(b'\1') * (N + 1)
sieve[:2] = b'\0\0'
for i in range(2, isqrt(N) + 1):
    if sieve[i]:
        sieve[i*i::i] = bytes((N - i * i) // i + 1)
primes = [i for i in range(2, N + 1) if sieve[i]]


def inert(p):
    return p > 3 and p % 3 == 1 and pow(2, (p - 1) // 3, p) != 1


def inert_part(a):
    d = 1
    for p in primes:
        if p * p > a:
            break
        while a % p == 0:
            if inert(p):
                d *= p
            a //= p
    return d * a if inert(a) else d


def root(b, a, c):
    assert gcd(a, c) == gcd(2*b, a*c) == 1
    # 2bm-1 = 0 modulo a, 2bm+1 = 0 modulo c.
    r = pow(2*b, -1, a)
    s = -pow(2*b, -1, c)
    return (r + a * ((s - r) * pow(a, -1, c) % c)) % (a*c)


good = bytearray(b'\1') * (N + 1)
for p in primes:
    if p > Z:
        break
    if p <= W or inert(p):
        good[p::p] = bytes(N // p)
bad = [p for p in primes if p <= Z and inert(p)]
all_ratios = Counter()
clean_middle = Counter()
seen = set()
diagonal = 0
pairs = 0
for m in range(X // (4 * B), N + 1):
    if not good[m]:
        continue
    row = []
    for b in range(B + (pow(m, -1, 54) - B) % 54, 2 * B, 54):
        v = 2 * m * b + 1
        u = v - 2
        if not X < v <= 2 * X or any((b * v * u) % p == 0 for p in bad):
            continue
        assert v % 108 == 3 and v not in seen
        seen.add(v)
        a, c = inert_part(u), inert_part(v)
        assert root(b, a, c) == m % (a*c)
        assert root(b, u//a, v//c) == m % ((u//a)*(v//c))
        assert (a == c) == (a == c == 1)
        ratio = Fraction(a, c)
        all_ratios[ratio] += 1
        if inert_part(m) == 1:
            clean_middle[ratio] += 1
        for x, y in row:
            assert gcd(a*c, x*y) == 1
        row.append((a, c))
    diagonal += len(row)
    pairs += len(row) * (len(row) - 1)
assert diagonal == all_ratios.total() and pairs > 0
assert all_ratios[1] > clean_middle[1] > 0
print(diagonal, 'pairs (b,m),', pairs, 'ordered off-diagonal pairs,',
      len(all_ratios), 'inert ratios,', 2 * diagonal, 'CRT checks')
