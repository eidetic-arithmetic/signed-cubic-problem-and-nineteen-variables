"""Reconstruct the base L-function and eight complementary polynomials."""

from fractions import Fraction
from math import comb
from pathlib import Path

rows = [list(map(int, line.split()))
        for line in Path(__file__).with_name("traces.txt").read_text().splitlines()]
assert [r[0] for r in rows] == list(range(1, 9))
assert all(len(r) == 10 for r in rows)


def coefficients(sums):
    result = [1]
    for j in range(1, len(sums) + 1):
        v = sum(sums[h - 1] * result[j - h] for h in range(1, j + 1))
        assert v % j == 0
        result.append(v // j)
    return result


# The point at infinity on both bases contributes the trace of v^2=u^3+2.
a = 7 - sum((v*v - u**3 - 2) % 7 == 0 for v in range(7) for u in range(7))
assert a == -1
traces = [2, a]
for j in range(2, 9):
    traces.append(a*traces[-1] - 7*traces[-2])
base = coefficients([r[1] + traces[i+1] for i, r in enumerate(rows)])
assert base == [1, 14, 147, 686, 2401, 0, 0, 0, 0]
assert sum(Fraction(c, 7**j) for j, c in enumerate(base)) == 9

for i, leading in enumerate([576, 324, 36, 1728, 36, 720, 144, 36]):
    half = coefficients([r[2+i] for r in rows])
    assert half[8]  # The functional equation sign must be positive.
    full = half + [7**(2*j) * half[8-j] for j in range(1, 9)]
    for order in range(17):
        value = sum(Fraction(c * comb(j, order) * (-1)**order, 7**j)
                    for j, c in enumerate(full))
        if value:
            break
    assert order == (2 if i in [3, 5] else 0)
    assert value == Fraction(leading, 49)
    print(i, "central coefficient", half[8], "order", order, "leading", value)
