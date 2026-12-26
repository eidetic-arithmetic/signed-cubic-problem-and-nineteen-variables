"""Check row-projection.md divisibilities, prime lists and clean subtraction."""

from collections import Counter
from itertools import combinations
from math import gcd, isqrt, lcm

X, B, W, Z = 60_000_000, 512, 1061, 2111
assert 2 * B < W and 4 * B < Z
limit = X // B + 1
assert limit > isqrt(2 * X)
flags = bytearray(b'\1') * (limit + 1)
flags[:2] = b'\0\0'
for i in range(2, isqrt(limit) + 1):
    if flags[i]:
        flags[i*i::i] = bytes((limit - i*i) // i + 1)
primes = [i for i in range(2, limit + 1) if flags[i]]


def inert(p):
    return p > 3 and p % 3 == 1 and pow(2, (p - 1) // 3, p) != 1


def large_factors(n):
    result = []
    for p in primes:
        if p * p > n:
            break
        while n % p == 0:
            if p > Z:
                result.append(p)
            n //= p
    if n > Z:
        result.append(n)
    return result


def check_crt(m, left, right, d, e):
    b, sign, n, _ = left
    c, other, v, _ = right
    assert n % d == v % e == 0
    r, s = (-sign * pow(2*b, -1, d)) % d, (-other * pow(2*c, -1, e)) % e
    k = gcd(d, e)
    assert (s-r) % k == 0
    z = r + d * (((s-r)//k) * pow(d//k, -1, e//k) % (e//k))
    assert z == m % lcm(d, e)


good = bytearray(b'\1') * (limit + 1)
for p in primes:
    if p > Z:
        break
    if p <= W or inert(p):
        good[p::p] = bytes(limit // p)
bad = [p for p in primes if p <= Z and inert(p)]
counts = Counter()
for m in range(X // (4 * B), limit + 1):
    if not good[m]:
        continue
    row = []
    for b in range(B + (pow(m, -1, 54) - B) % 54, 2 * B, 54):
        v = 2 * m * b + 1
        u = v - 2
        if not X < v <= 2 * X or any((b*u*v) % p == 0 for p in bad):
            continue
        row.append([(b, s, n, large_factors(n)) for s, n in ((-1, u), (1, v))])
    for left, right in combinations(row, 2):
        counts['pairs'] += 1
        b, c = left[0][0], right[0][0]
        delta = 6 * b * c * (c - b) * (b + c)
        forms = left + right
        for (d, sign, n, _), (e, other, v, _) in combinations(forms, 2):
            determinant = 2 * abs(d * other - e * sign)
            assert delta % determinant == determinant % gcd(n, v) == 0
        occurrences = [(i, p) for i, (_, _, _, factors) in enumerate(forms)
                       for p in factors]
        bad_list = [(i, p) for i, p in occurrences if inert(p)]
        active = (any(i < 2 for i, _ in bad_list) and any(i >= 2 for i, _ in bad_list))
        if active:
            counts['active'] += 1
            signed = Counter()
            for i, p in bad_list:
                signed[p] += (1, -1, -1, 1)[i]
            assert sum(abs(x) for x in signed.values()) == len(bad_list)
        else:
            counts['subtracted'] += 1
        for (i, p), (j, q) in combinations(occurrences, 2):
            if p == q:
                assert i == j and forms[i][2] % (p*p) == 0
                counts['square'] += 1
                continue
            check_crt(m, forms[i], forms[j], p, q)
            counts['direct'] += 1
            if min(p, q)**2 > 2 * X:
                assert i != j
                d, e = forms[i][2] // p, forms[j][2] // q
                assert delta % gcd(d, e) == 0
                check_crt(m, forms[i], forms[j], d, e)
                counts['complement'] += 1
                if gcd(d, e) > 1:
                    counts['shared divisor'] += 1
assert counts['active'] + counts['subtracted'] == counts['pairs']
assert min(counts[k] for k in ('active', 'subtracted', 'direct', 'complement',
                                'shared divisor')) > 0
print(dict(counts))
