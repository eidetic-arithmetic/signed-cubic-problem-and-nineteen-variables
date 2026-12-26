"""Finite checks of the common-seed rule in one-multiple.md."""
from collections import Counter, defaultdict
from math import isqrt

X = 2**19
y = isqrt(isqrt(X))
Z = 8
primes = [p for p in range(2, isqrt(2*X) + 1)
          if all(p % d for d in range(2, isqrt(p) + 1))]


def split(p):
    assert p % 3 == 1
    return pow(2, (p-1)//3, p) == 1


def factor(n):
    for p in primes:
        if p*p > n:
            break
        while n % p == 0:
            yield p
            n //= p
    if n > 1:
        yield n


# Gamma=1/100. The number of seeds is reduced in the explicit histogram.
seed_count = 2039
rows = defaultdict(list)
u = Counter()
v = Counter()
for t in range(X + 1 + (3-X-1) % 108, 2*X+1, 108):
    counts = Counter(p for n in range(t-2, t+1) for p in factor(n) if p % 3 == 1)
    if any(p <= Z and not split(p) for p in counts):
        continue
    large = sorted(p for p in counts if p > y)
    for p in large:
        if X**26 <= p**100 <= X**99:
            rows[p].append((large, counts))
    if len(large) not in (1, 2):
        continue
    if any(counts[p] > 1 or not X**26 <= p**100 <= X**99 for p in large):
        continue
    if len(large) == 2 and large[1]**100 < X*large[0]**100:
        continue
    if any(p <= y and not split(p) for p in counts):
        continue
    if len(large) == 1 or split(large[0]):
        u[large[-1]] += 1
    if len(large) == 2:
        v[large[0]] += 1

assert sum(u.values()) > 0 and sum(v.values()) > 0
checked = 0
for p, group in rows.items():
    m = len(group)
    visits = Counter(s*m//seed_count for s in range(seed_count))
    hits = Counter()
    for j, (large, counts) in enumerate(group):
        assert abs(visits[j]*m - seed_count) <= m
        if (len(large) > 2 or large[0]**100 < X**26 or large[-1]**100 > X**99
                or any(counts[q] != 1 for q in large)):
            continue
        if len(large) == 2 and large[1]**100 < large[0]**100 * X:
            continue
        rule = 'U' if p == large[-1] else 'V'
        queries = [q for q in counts if Z < q <= y or y < q < p]
        assert all(q**100 * X <= p**100 for q in queries)
        assert sum(q > y for q in queries) <= 1
        if all(split(q) for q in queries):
            hits[rule] += visits[j]
        checked += 1
    for name, score in [('U', u), ('V', v)]:
        assert abs(hits[name]*m - score[p]*seed_count) <= m*m
print(len(rows), 'prime lists,', checked, 'query sets,', seed_count, 'seeds')
