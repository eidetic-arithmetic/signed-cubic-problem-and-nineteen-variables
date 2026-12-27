"""Exact checks for path-cycle-cofactors.md. Standard library only."""
from fractions import Fraction as F
from itertools import product
from collections import Counter


def packing():
    tests = 0
    for n in (4, 8):
        for badmat in range(1 << n):
            e = badmat.bit_count()
            blocked = badmat | ((badmat << 1) & ((1 << n)-1)) | (badmat >> (n-1))
            for vertices in range(1 << n):
                v = vertices.bit_count()
                open_set = vertices & ~blocked
                j = 0
                while open_set:
                    k = (open_set & -open_set).bit_length() - 1
                    assert not badmat & ((1 << k) | (1 << ((k-1) % n)))
                    open_set &= ~sum(1 << ((k+i) % n) for i in (-1, 0, 1))
                    j += 1
                assert 3*j >= v-2*e
                assert e+2*j <= n
                assert e+v <= 3*(e+j)
                assert 98*e+100*j >= 20*(e+v)
                tests += 1
    return tests


def charges():
    count = 0
    options = [set(i for i, b in enumerate(v) if b)
               for v in product(range(2), repeat=4) if any(v)]
    for sets in product(options, repeat=4):
        appearances = Counter(q for row in sets for q in row)
        if all(any(appearances[q] > 1 for q in row) for row in sets):
            used = set()
            records = 0
            for row in sets:
                records += len(row & used)
                used.update(row)
            assert records >= 2
            count += 1
    return count


def multiply(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def transpose(a):
    return list(zip(*a))


def diagonal(v):
    return [[int(i == j)*x for j in range(len(v))] for i, x in enumerate(v)]


def kernel(rows, i):
    return [[F(int(x[i] == y[i]), 2) for y in rows] for x in rows]


def trace(a):
    return sum(row[j] for j, row in enumerate(a))


def check_edges():
    rows = list(product(range(2), repeat=2))
    a = kernel(rows, 0)
    b = kernel(rows, 1)
    tests = 0
    for values in product((1, -2), repeat=4):
        u = multiply(multiply(a, diagonal(values)), b)
        for x, y in product(((2, 5), (7, 3), (-1, 1)), repeat=2):
            da = diagonal([x[i] for i, j in rows])
            db = diagonal([y[j] for i, j in rows])
            p = multiply(multiply(u, db), multiply(transpose(u), da))
            left = trace(multiply(p, p))
            right = 0
            for t in product(range(4), repeat=4):
                v = F(1)
                for j, i in enumerate(t):
                    nxt = t[(j+1) % 4]
                    k = b if j % 2 == 0 else a
                    marker = y[rows[i][1]] if j % 2 == 0 else x[rows[i][0]]
                    v *= values[i]*k[i][nxt]*marker
                right += v
            assert left == right
            tests += 1
    return tests


if __name__ == "__main__":
    print(packing(), "cyclic positions of changed matrices and edge marks")
    print(charges(), "patterns requiring at least half as many repeated hits")
    print(check_edges(), "one-mark-per-edge trace identities")
