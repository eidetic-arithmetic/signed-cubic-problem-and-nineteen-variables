"""Finite checks for Section 49, not a formalization of descent."""
from itertools import product
from math import lcm, prod
from fractions import Fraction
from sympy import factorint
from visible import exposure


def truncate(x, n):
    return prod(p**e for p, e in factorint(x).items() if exposure(p**e) <= n)


def readings(row, d=3):
    s = 1 + sum(t*t for t in row)
    return [s+t+j for t in (0, *row) for j in range(max(6, 2*d)+1)]


def check_pairs():
    # Exhaust pairs with both retained products >= A/2. Here v ranges
    # freely. The inputs need not satisfy any polynomial equation.
    seen = 0
    for A in [12, 60, 420]:
        table = {b*(1+a*A): (b, a) for a in range(1, 16)
                 for b in range(A//2, 4*A)}
        for v, (bk, ak) in table.items():
            for delta in range(1, 7):
                if v + delta not in table:
                    continue
                bj, aj = table[v+delta]
                assert (bj-bk-delta) % A == 0
                ell = (bj-bk-delta)//A
                assert aj*bj-ak*bk == -ell and aj != ak
                c = Fraction(-ell-aj*delta, aj-ak)
                assert bk == c - Fraction(aj*ell*A, aj-ak)
                assert ((v-c)*abs(aj-ak)) % A == 0
                seen += 1
    assert seen
    return seen


if __name__ == "__main__":
    for value in range(1, 1001):
        for n in range(1, 13):
            z = truncate(value, n)
            assert value % z == 0 and (z-value) % lcm(*range(1, n+1)) == 0
            for j in (1, 5, n, 13):
                assert truncate(z, j) == truncate(value, min(j, n))
    for row in product(range(-3, 4), repeat=3):
        for b in range(15):
            gap = sum(x*w for x, w in zip(row, (2, 5, 7))) - b
            Q = gap**2 + sum(x*(x-1) for x in row)
            for t in range(-2, 3):
                actual = (3*t+1)*Q-t == 0
                assert actual == (not gap and not t and set(row) <= {0, 1})
                if actual:
                    assert max(readings((*row, t))) <= 4+6+2
    print(check_pairs(), "large pairs. Truncation and smooth cubic reduction passed.")
