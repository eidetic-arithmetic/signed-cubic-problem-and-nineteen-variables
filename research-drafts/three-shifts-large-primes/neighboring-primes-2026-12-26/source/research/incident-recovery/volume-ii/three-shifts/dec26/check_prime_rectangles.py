"""Integer tests for prime-rectangles.md, using odd t to get finite small cycles."""

from collections import defaultdict
from itertools import combinations
from math import gcd, isqrt
from random import Random


def prime(n):
    return n > 1 and all(n % r for r in range(2, isqrt(n) + 1))


def marks(start):
    return [p for p in range(start, 2 * start) if p % 3 == 2 and prime(p)]


def trace(data):
    dots = defaultdict(int)
    for neighbors in data.values():
        for v, x in neighbors.items():
            for w, y in neighbors.items():
                dots[v, w] += x * y
    return sum(x * x for x in dots.values())


def check_graph():
    X, P, Q = 2**22, 128, 8192
    small, large = marks(P), marks(Q)
    rows, cols = defaultdict(dict), defaultdict(dict)
    edges = {}
    rng = Random(312232)
    for q in large:
        for n in range(X // q + 1, 2 * X // q + 1):
            t = n * q
            if t % 2 == 0:
                continue
            for p in small:
                m, rem = divmod(t - 2, p)
                if rem:
                    continue
                assert n > 2 * P and gcd(m, n) == 1
                assert (m, n) not in edges
                edges[m, n] = p, q
                rows[m][n] = cols[n][m] = rng.randrange(-9, 10)

    # Compute the two ways of tracing and remove repeated vertices explicitly.
    assert trace(rows) == trace(cols)
    repeated = sum(sum(x * x for x in row.values()) ** 2
                   for side in (rows, cols) for row in side.values())
    repeated -= sum(x**4 for row in rows.values() for x in row.values())
    incidences = defaultdict(list)
    for m, row in rows.items():
        for n, k in combinations(sorted(row), 2):
            a, q = edges[m, n]
            b, r = edges[m, k]
            g = gcd(n, k)
            assert g <= P and (a - b) % g == 0 and a != b and q != r
            assert (m + 2 * pow(a, -1, n)) % n == 0
            assert (m + 2 * pow(b, -1, k)) % k == 0
            assert gcd(m * a + 1, m * b + 1) == gcd(m * a + 1, a - b)
            assert gcd(m * a + 1, k) == gcd(2 * a - b, k)
            assert gcd(m * a + 1, r) == 1
            incidences[n, k].append(m)
    signed, total, distinct = 0, 0, 0
    for (n, k), ms in incidences.items():
        for s, t in combinations(ms, 2):
            total += 1
            signed += rows[s][n] * rows[s][k] * rows[t][n] * rows[t][k]
            (a, p), (b, q), (c, r), (d, v) = (
                edges[s, n], edges[s, k], edges[t, n], edges[t, k])
            if len({a, p, b, q, c, r, d, v}) < 8:
                continue
            distinct += 1
            det = a * d * q * r - b * c * p * v
            assert det != 0
            # Eliminate the columns to solve the two remaining equations.
            assert det * s == 2 * ((p - r) * q * d - (q - v) * p * c)
            assert det * t == 2 * ((p - r) * b * v - (q - v) * a * r)
    assert repeated + 4 * signed == trace(rows)
    assert distinct > 0
    return len(edges), 4 * total, 4 * distinct


def check_roots():
    cases = 0
    for r in range(7, 80):
        if not prime(r):
            continue
        for a in range(1, r):
            for b in range(1, r):
                roots = {0, *(-k * pow(p, -1, r) % r
                              for k in (1, 2) for p in (a, b))}
                exceptional = (a - b) * (2 * a - b) * (a - 2 * b)
                assert (len(roots) == 5) == (exceptional % r != 0)
                assert r * r <= (r + 50) * (r - 5)
                cases += 1
    return cases


if __name__ == "__main__":
    edges, cycles, distinct = check_graph()
    print(edges, "edges,", cycles, "ordered cycles,", distinct,
          "distinct-mark cycles,", check_roots(), "local cases")
