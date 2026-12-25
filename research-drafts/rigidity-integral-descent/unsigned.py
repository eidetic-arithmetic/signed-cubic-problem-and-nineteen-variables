"""Seven-row inversion from nonnegative integer values, Section 54.

recover() also works on a short list if the greedy selection succeeds
and all seven chosen values are full. It cannot test that promise.
It never enumerates the formal n^6 coefficient box by default.
"""
from itertools import combinations, product
from fractions import Fraction


def determinant(rows):
    if not rows:
        return 1
    return sum((-1)**i * a * determinant([r[:i]+r[i+1:] for r in rows[1:]])
               for i, a in enumerate(rows[0]) if a)


def independent(rows):
    return any(determinant([tuple(row[j] for j in cols) for row in rows])
               for cols in combinations(range(4), len(rows)))


def select(table):
    rows = []
    for row, v in sorted(table.items(), key=lambda item: (-item[1], item[0])):
        if not v:
            break
        size = min(3, len(rows))
        if all(independent([*part, row]) for part in combinations(rows, size)):
            rows.append(row)
            if len(rows) == 7:
                return rows
    return None


def value(row, point):
    return row[0] + sum(a*b for a, b in zip(row[1:], point))


def recover(table, equation):
    """Keys (constant, a, b, c), values truncated unsigned products or zero.

    An equation callback takes x,y,z and returns its integer residual.
    Failure on a short or contaminated table has no implication for
    existence of an integral point.
    """
    rows = select(table)
    if rows is None:
        return None
    basis = rows[:4]
    denom = determinant(basis)
    for signs in product((-1, 1), repeat=4):
        rhs = [table[row]*s for row, s in zip(basis, signs)]
        point = []
        for j in range(4):
            matrix = [r[:j]+(y,)+r[j+1:] for r, y in zip(basis, rhs)]
            point.append(Fraction(determinant(matrix), denom))
        if point[0] != 1 or any(x.denominator != 1 for x in point):
            continue
        ans = tuple(map(int, point[1:]))
        if all(abs(value(r, ans)) == table[r] for r in rows) and equation(*ans) == 0:
            return ans
    return None
