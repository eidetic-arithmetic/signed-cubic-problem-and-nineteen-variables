"""Exact checks of the cubic extension and the observation dichotomy."""

from fractions import Fraction
from itertools import product
from random import Random

from check_shadows import evaluate, four_squares

rng = Random(271226)


def kernel(rows, width):
    a = [list(map(Fraction, row)) for row in rows]
    pivots = []
    for j in range(width):
        i = len(pivots)
        k = next((r for r in range(i, len(a)) if a[r][j]), None)
        if k is None:
            continue
        a[i], a[k] = a[k], a[i]
        a[i] = [x/a[i][j] for x in a[i]]
        for k in range(len(a)):
            if k != i and a[k][j]:
                a[k] = [x - a[k][j]*y for x, y in zip(a[k], a[i], strict=True)]
        pivots.append(j)
    basis = []
    for j in range(width):
        if j not in pivots:
            v = [Fraction(0)]*width
            v[j] = Fraction(1)
            for i, c in enumerate(pivots):
                v[c] = -a[i][j]
            basis.append(v)
    return basis


def feasible(rows):
    # Eliminate variables from simultaneous strict homogeneous inequalities.
    while rows and rows[0]:
        plus = [r for r in rows if r[-1] > 0]
        minus = [r for r in rows if r[-1] < 0]
        keep = [r[:-1] for r in rows if r[-1] == 0]
        for p, n in product(plus, minus):
            keep.append([p[-1]*x - n[-1]*y for x, y in zip(n[:-1], p[:-1], strict=True)])
        rows = keep
    return not rows


def test_matrix(rows, d, blocks):
    basis = kernel(rows, blocks*d)
    frozen = [i for i in range(0, blocks*d, d)
              if all(not any(v[i+1:i+d]) for v in basis)]
    return feasible([[v[i] for v in basis] for i in frozen]), frozen


def test_observations():
    count = 0
    for d, blocks in product(range(2, 8), range(1, 5)):
        width = blocks*d
        unit = [[int(i == j) for i in range(width)] for j in range(width)]
        tails = [unit[i] for i in range(width) if i % d]
        first = [unit[i] for i in range(0, width, d)]
        for coeff in product((-1, 0, 1), repeat=blocks):
            obs = [sum(c*x for c, x in zip(coeff, col, strict=True)) for col in zip(*first)]
            easy, frozen = test_matrix(tails+[obs], d, blocks)
            assert len(frozen) == blocks
            assert easy == (not any(coeff) or min(coeff) < 0 < max(coeff))
            count += 1
        for k in range(1, d):
            rows = [[rng.randint(-2, 2) for _ in range(width)] for _ in range(k)]
            assert test_matrix(rows, d, blocks)[0]
            count += 1
    return count


def test_missing_plane():
    count = 0
    for c in range(-35, 36):
        if not c:
            continue
        delta = 8*abs(c)
        a = 1-4*delta
        assert a*a-2*delta**3 < 0
        for g, h in product(range(-2, 3), repeat=2):
            # The coefficient a is 1 modulo 8c.
            k = 0
            while True:
                u = h + 8*c*k
                b = (h-a*u)//(8*c)
                gap = g - (1+delta*delta-2*delta*(u*u+1)+b*b)
                if gap >= 0:
                    break
                k += 1
            v = (u, 1, 0, 0)
            y = [[x*z for x in v] for z in v]
            g0, h0 = evaluate(v, y, u*u+1-delta, four_squares(gap))
            assert (g0+b*b, h0+8*c*b) == (g, h)
            count += 1
    return count


if __name__ == "__main__":
    print("Observation matrices:", test_observations())
    print("Off-plane lifts:", test_missing_plane())
