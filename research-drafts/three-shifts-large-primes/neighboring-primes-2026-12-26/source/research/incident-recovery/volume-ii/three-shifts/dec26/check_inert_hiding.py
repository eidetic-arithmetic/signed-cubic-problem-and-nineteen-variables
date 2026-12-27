"""Rational checks of the density and its marginal cancellations in inert-hiding.md."""
from fractions import Fraction as F
from itertools import product
from math import prod


def density(e, states):
    c = [F(3)/(8-4*x) for x in e]
    u, y = zip(*states)
    return (1 + (sum(c)-1)*prod(u)
            - sum(c[i]*y[i]*u[(i+1)%3]*u[(i+2)%3] for i in range(3)))


def vertices():
    count = 0
    for e in product([F(0), F(2, 7)], repeat=3):
        states = [[(1, 1), (1, -x), (-2, -x)] for x in e]
        for triple in product(*states):
            d = density(e, triple)
            assert 0 <= d <= F(9, 4)
            if all(u == y == 1 for u, y in triple):
                assert d == 0
            count += 1
    return count


def check_marginals():
    count = 0
    e = [F(2, 7), F(1, 10), F(1, 16)]
    laws = []
    for x in e:
        r = x/(1+x)
        # C, nonclean U=+1, nonclean U=-2. Both signed variables have mean zero.
        laws.append([((1, 1), r), ((1, -x), F(2, 3)-r), ((-2, -x), F(1, 3))])
    for i in range(3):
        for (a, _), (b, _) in product(laws[(i+1)%3], laws[(i+2)%3]):
            total = F(0)
            for c, w in laws[i]:
                states = [None]*3
                states[i], states[(i+1)%3], states[(i+2)%3] = c, a, b
                total += w*density(e, states)
            assert total == 1
            count += 1
    return count


if __name__ == '__main__':
    a = [z**3 for z in (F(55, 100), F(693, 1000), F(793, 1000))]
    assert max(2*max(a), 3*a[1]) < F(999, 1000)
    assert F(2, 3)**4 < F(2, 9)
    print(f'{vertices()} vertices and {check_marginals()} pair marginals passed.')
