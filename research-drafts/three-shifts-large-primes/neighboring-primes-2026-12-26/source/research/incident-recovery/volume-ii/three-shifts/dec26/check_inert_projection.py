"""Rational certificate for the five possible tags in inert-projection.md."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations
from math import prod

b = (F(0), F(55, 100), F(693, 1000), F(793, 1000))
a = tuple(x**3 for x in b)
c_triple = 6_524_903
c_zero = -9_793_700
table = {
    (0, 0): (3_392_848, 0, 0, 0, 0),
    (0, 1): (2_895_250, 0, 0, 0, 2_232_867),
    (0, 2): (0, -4_896_750, -2_205_862, 0, -1_978_090),
    (0, 3): (344_778, 0, -1_723_314, -254_776, -509_553),
    (1, 1): (4_656_483, 0, -9_793_500, 12_457_383, 12_457_383),
    (1, 2): (-7_970_562, -4_896_750, 3_929_176, -26_892_857, -26_892_857),
}


def w(j, tag):
    return b[j] if tag == 0 else int(tag > j)


def score(tags):
    value = (c_triple*prod(w(2, t) for t in tags)
             + c_zero*prod(w(0, t) for t in tags))
    for x, y, z in permutations(tags):
        for (j, k), row in table.items():
            contrast = w(j, y)*w(k, z) - (x > 0)*w(0, y)*w(0, z)
            value += F(row[x], 6)*contrast
    return F(value, 10**6)


if __name__ == '__main__':
    assert max([3*a[2]] + [2*(a[j]+a[k]) for j, k in table]) < F(999, 1000)
    margin = F(c_triple+c_zero+sum(row[0] for row in table.values()), 10**6)
    norm = F(abs(c_triple)+abs(c_zero)+sum(sum(map(abs, row)) for row in table.values()), 10**6)
    assert margin > F(499, 10000) and norm < 147
    assert margin - norm*F(3, 10000) > F(5, 1000)
    slacks = [int(tags == (0, 0, 0)) - score(tags)
              for tags in combinations_with_replacement(range(5), 3)]
    assert min(slacks) > F(19, 100000)
    print(f'{len(slacks)} triples passed, minimum slack {min(slacks)}, '
          f'main term {margin}, absolute coefficient sum {norm}.')
