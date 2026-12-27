"""Finite checks for short-forecast.md, using nonuniform rational measures."""
from fractions import Fraction as F
from itertools import product
from math import prod


def add(a, b, factor=1):
    return tuple(x + factor*y for x, y in zip(a, b))


def pairing(a, b):
    return sum(x*y for x, y in zip(a, b))


def inner(a, b):
    return sum(w*x*y for w, x, y in zip(tau, a, b))


def apply(matrix, x):
    return tuple(pairing(row, x) for row in matrix)


def outer(a, b):
    return tuple(tuple(x*y*w for y, w in zip(b, tau)) for x in a)


def change(matrix, delta, scale=1):
    return tuple(add(row, shift, scale) for row, shift in zip(matrix, delta))


def density(f):
    return tuple(sum(x*row[j] for row, x in zip(G, f))/w for j, w in enumerate(tau))


def energy(columns, f_list):
    return sum(s*inner(row, row) for s, row in zip(sigma, synthesis(columns, f_list)))


def synthesis(columns, f_list):
    return tuple(tuple(sum(f[i]*u[j] for f, u in zip(f_list, columns))
                       for j in range(len(tau))) for i in range(len(sigma)))


def inverse_checks(f_list):
    ident = tuple(tuple(F(i == j) for j in range(len(tau))) for i in range(len(tau)))
    matrix, inverse = ident, ident
    columns, scores = [], []
    for i, f in enumerate(f_list, start=1):
        h = density(f)
        u = apply(inverse, h)
        m = inner(h, u)
        assert m == inner(u, u) + sum(inner(u, density(v))**2 for v in f_list[:i-1])
        assert apply(matrix, u) == h
        matrix = change(matrix, outer(h, h))
        inverse = change(inverse, outer(u, u), -1/(1+m))
        for unit in ident:
            assert apply(matrix, apply(inverse, unit)) == unit
            assert apply(inverse, apply(matrix, unit)) == unit
        columns.append(u)
        scores.append(m)
        for x in tests:
            assert sum(inner(x, col)**2/(1+score)
                       for col, score in zip(columns, scores)) == inner(x, add(x, apply(inverse, x), -1))
            assert sum(inner(x, col)**2 for col in columns) <= (1+max(scores))*inner(x, x)
        fs = f_list[:i]
        assert energy(columns, fs) <= sum(sigma)*i*(1+max(scores))
        assert sum(scores) == sum(pairing(row, k) for row, k in zip(G, synthesis(columns, fs)))


def greedy_checks():
    # Restrict the separator tests to the displayed finite set in this check.
    outputs = []
    high, low = F(1, 16), F(1, 160)
    while True:
        permitted = [g for g in tests if all(abs(inner(h, g)) <= low for h in outputs)]
        candidate = next((h for h in map(density, binary)
                          if any(abs(inner(h, g)) >= high for g in permitted)), None)
        if candidate is None:
            break
        outputs.append(candidate)
    for g in tests:
        if any(abs(inner(density(f), g)) >= high for f in binary):
            assert any(abs(inner(h, g)) >= low for h in outputs)
    return len(outputs)


sigma = (F(1, 3), F(1, 5), F(1, 7))
tau = (F(1, 11), F(1, 13), F(1, 17))
tests = list(product((-1, 0, 1), repeat=len(tau)))
binary = list(product((0, 1), repeat=len(sigma)))
steps = greedy = 0
for seed in range(1, 13):
    G = tuple(tuple(F(((i+3)*seed + (i+1)*(j+2)) % 11, 37)
                    for j in range(len(tau))) for i in range(len(sigma)))
    for order in (binary, binary[::-1]):
        inverse_checks(order)
        steps += len(order)
    greedy += greedy_checks()
assert greedy > 0

split_tests = 0
for k in range(3):
    for labels in product((0, 1), repeat=k):
        lhs = F(1, 3**k)-prod(labels)
        rhs = sum(F((1-3*x)*prod(labels[:j]), 3**(k-j)) for j, x in enumerate(labels))
        assert lhs == rhs
        split_tests += 1

print(steps, "weighted rank-one inverse updates")
print(len(tests)*steps, "telescoping and synthesis checks")
print(greedy, "selected finite-test outputs")
print(split_tests, "split-label expansions")
