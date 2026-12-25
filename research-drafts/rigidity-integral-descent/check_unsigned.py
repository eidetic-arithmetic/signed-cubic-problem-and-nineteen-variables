"""Finite tests for Section 54. Synthetic points on translated levels only."""
from itertools import combinations, product
from math import lcm, prod
from sympy import factorint
from unsigned import independent, recover, select, value
from visible import exposure, residual


def outputs(point, rows, n):
    table = {}
    for row in rows:
        v = abs(value(row, point))
        if not v:
            table[row] = 0
            continue
        factors = [p**e for p, e in factorint(v).items()]
        table[row] = prod(t for t in factors if exposure(t) <= n)
        assert v % table[row] == 0
        assert (v//table[row]-1) % lcm(*range(1, n+1)) == 0
    return table


def main():
    lost = recovered = 0
    for p in [(317, -83, 509), (-73, 291, -177), (0, -245, 12),
              (-1051, 0, 0), (71, 11, -113), (0, 0, 0)]:
        for n in [3, 4, 5, 7, 11]:
            table = outputs(p, product(range(-2, 3), repeat=4), n)
            selected = select(table)
            assert selected and all(independent(list(s)) for s in combinations(selected, 4))
            assert all(table[r] == abs(value(r, p)) for r in selected)
            lost += sum(table[r] != abs(value(r, p)) for r in table)
            for surface in (3, 4):
                level = residual(surface, *p)
                assert level
                def translated(x, y, z):
                    return residual(surface, x, y, z) - level
                assert recover(table, translated) == p
                assert recover(table, lambda *x: translated(*x)+1) is None
                bad = {r: table[r] for r in selected}
                bad[selected[-1]] += 1
                assert recover(bad, translated) is None
                recovered += 1
    assert lost
    assert recover({(i, 1, 0, 0): 100+i for i in range(30)}, lambda *x: 0) is None
    print(recovered, "translated tests passed,", lost, "incomplete entries across tables")


if __name__ == "__main__":
    main()
