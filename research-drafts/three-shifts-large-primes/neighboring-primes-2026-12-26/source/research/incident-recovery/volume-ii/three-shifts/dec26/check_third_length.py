"""Integer checks for the localized trace inequality (1) of third-length.md."""
from itertools import product
from random import Random

rng = Random(483)


def transpose(a):
    return list(map(list, zip(*a)))


def mult(a, b):
    return [[sum(v*w for v, w in zip(x, y)) for y in transpose(b)] for x in a]


cases = 0
for _ in range(120):
    # Three source positions, each with two states of unit mass.
    f = [rng.randint(1, 3) for _ in range(3)]
    g = [rng.randint(1, 3) for _ in range(4)]
    sign = [[rng.choice((-1, 1)) for _ in g] for _ in f]
    matrix = [[rng.randrange(4) * s for s in sign[i//2]] for i in range(6)]
    chosen = [[rng.choice((True, False)) for _ in g] for _ in matrix]
    d = max(len({i//2 for i in range(6) if chosen[i][j] and matrix[i][j]})
            for j in range(4))
    p = sum(f[i//2] * abs(matrix[i][j]) * g[j] for i, j in product(range(6), range(4))
            if chosen[i][j])
    b = mult(matrix, transpose(matrix))
    power = b
    for r in range(1, 7):
        trace = sum(power[i][j] for i, j in product(range(6), repeat=2) if i//2 == j//2)
        assert p**(2*r) <= (d * sum(x*x for x in g))**r * (
            2 * sum(x*x for x in f))**(r-1) * max(f)**2 * trace
        power = mult(power, b)
        cases += 1
print(cases, "exact trace inequalities")
