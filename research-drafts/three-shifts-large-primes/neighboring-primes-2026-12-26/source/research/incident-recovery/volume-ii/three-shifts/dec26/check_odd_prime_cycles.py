"""Exact finite identities in odd-prime-cycles.md. Standard library only."""
from fractions import Fraction as F
from itertools import product
from math import prod


def multiply(A, B):
    return [[sum(a*b for a, b in zip(row, col)) for col in zip(*B)]
            for row in A]


def trace(A):
    return sum(row[i] for i, row in enumerate(A))


def add_mark(poly, mask, coeff):
    poly[mask] = poly.get(mask, 0) + coeff


def marked_multiply(A, B):
    # Each mark has mean one and all higher analytic moments zero.
    C = [[{} for _ in B[0]] for _ in A]
    for i, row in enumerate(A):
        for j, col in enumerate(zip(*B)):
            for first, second in zip(row, col):
                for a, u in first.items():
                    for b, v in second.items():
                        if not a & b:
                            add_mark(C[i][j], a | b, u*v)
    return C


def cycles():
    # A directed edge stands for a single row of two eligible vertices.
    # Fiber lengths vary, vertices recur, and primes in
    # transient labels can recur in other rows or as distant vertices.
    def vertex(i, a):
        return 3*i+a

    def reading(i, a, b):
        return 4 if (a+2*b+i) % 5 == 0 else -1

    def length(i, a):
        return (i+2)*(a+3)

    def label(i, a, b):
        if (a, b) == (2, 0):
            return 16
        if (a, b) == (1, 1) and i == 2:
            return vertex(1, 0)
        return 20 + 9*i + 3*a + b

    def entry(i, a, b, signed):
        return F(reading(i, a, b) if signed else 1, length(i, a))

    def marks(i, a, b):
        return (1 << vertex((i+1) % 3, b)) | (1 << label(i, a, b))

    checked = []
    for r in (1, 3):
        n = 3*r
        totals, retained = [F(0), F(0)], [F(0), F(0)]
        count = 0
        for vertices in product(range(3), repeat=n):
            edges = [(s % 3, a, vertices[(s+1) % n]) for s, a in enumerate(vertices)]
            weight = F(1, prod(length(i, a) for i, a, b in edges))
            value = weight*prod(reading(*edge) for edge in edges)
            totals[0] += weight
            totals[1] += value
            labels = [vertex(i, a) for i, a, b in edges]
            labels.extend(label(*edge) for edge in edges)
            if len(set(labels)) == 2*n:
                retained[0] += weight
                retained[1] += value
                count += 1
        assert 0 < count < 3**n and retained[0] > 0
        for signed in range(2):
            M = [[int(a == b) for b in range(3)] for a in range(3)]
            U = [[{0: 1} if a == b else {} for b in range(3)] for a in range(3)]
            for s in range(n):
                i = s % 3
                B = [[entry(i, a, b, signed) for b in range(3)] for a in range(3)]
                V = [[{marks(i, a, b): B[a][b]} for b in range(3)] for a in range(3)]
                M = multiply(M, B)
                U = marked_multiply(U, V)
            assert trace(M) == totals[signed]
            assert sum(sum(U[i][i].values()) for i in range(3)) == retained[signed]
        checked.append(count)
    return checked


def top_frequency():
    def convolution(A, B):
        C = {}
        for i, u in A.items():
            for j, v in B.items():
                C[i+j] = C.get(i+j, 0) + u*v
        return C

    checked = 0
    for u, v in ((F(1, 5), F(7, 10)), (F(998, 1000), F(999, 1000))):
        z = {-1: (v-u)/4, 0: (u+v)/2, 1: (v-u)/4}
        for k, n in ((5, 3), (6, 9), (9, 9)):
            m = k*n
            # Under z=(u+v)/2+(v-u) cos(theta)/2, test all monomials.
            powers = {0: 1}
            for j in range(m+1):
                integral = F(powers.get(m, 0)+powers.get(-m, 0), 2)
                assert integral == (z[1]**m if j == m else 0)
                checked += 1
                powers = convolution(powers, z)
    return checked


def level_sets():
    f = [F(1, 3), F(3, 2), F(4, 1)]
    g = [F(3, 2), F(5, 3), F(1, 4), F(2, 3)]
    A = [[F(3+i*j, 1+i+j) for j in range(len(g))] for i in range(len(f))]
    rhs = sum(A[i][j]*min(x*x, y*y)
              for i, x in enumerate(f) for j, y in enumerate(g))
    prev = area = total = 0
    for level in sorted({x*x for x in f+g}):
        U = [i for i, x in enumerate(f) if x*x >= level]
        W = [j for j, y in enumerate(g) if y*y >= level]
        area += (level-prev)*sum(A[i][j] for i in U for j in W)
        total += (level-prev)*(len(U)+len(W))
        prev = level
    assert area == rhs
    assert total == sum(x*x for x in f+g)


def last_diagonal():
    P = [[F(1, 3)]*3 for _ in range(3)]
    checked = 0
    for a, b in product(range(-2, 3), repeat=2):
        diagonal = (a, b, 3-a-b)
        if max(map(abs, diagonal)) > 2:
            continue
        R = [[P[i][j]*diagonal[j] for j in range(3)] for i in range(3)]
        assert multiply(R, P) == P
        assert multiply(R, R) == R
        assert trace(R) == 1
        checked += 1
    return checked


if __name__ == "__main__":
    print(cycles(), "retained cycles for lengths 3 and 9")
    print(top_frequency(), "Fourier coefficient identities")
    level_sets()
    print("common level sets checked")
    print(last_diagonal(), "final diagonal identities")
