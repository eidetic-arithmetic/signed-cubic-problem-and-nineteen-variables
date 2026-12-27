"""Exact checks for path-cycles.md. Standard library only."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod


def moment(a, b=0):
    """Integral z^a * conjugate(z)^b for the stated circle density."""
    return F(2**(a+b)) * (F(a == b) + F(abs(a-b) == 1, 2))


def mixed(sets, selections):
    counts = [Counter(), Counter()]
    for i in selections:
        counts[i % 2].update(sets[i])
    return prod(moment(counts[0][p], counts[1][p]) for p in counts[0] | counts[1])


def centered(sets):
    n = len(sets)
    return sum((-1)**(n-sum(bits))*mixed(sets, [j for j in range(n) if bits[j]])
               for bits in product(range(2), repeat=n))


def laws():
    choices = [frozenset(i for i, b in enumerate(bits) if b)
               for bits in product(range(2), repeat=3)]
    tests = charges = 0
    for sets in product(choices, repeat=4):
        counts = Counter(p for v in sets for p in v)
        expected = prod(moment(k) for k in counts.values())
        assert expected == int(all(k == 1 for k in counts.values()))
        shared = all(any(counts[p] >= 2 for p in v) for v in sets)
        if not shared:
            assert centered(sets) == 0
        else:
            d = max(map(len, sets))
            charged = sum(bool(v & set().union(*sets[:i]))
                          for i, v in enumerate(sets))
            assert charged*(d+1) >= len(sets)
            charges += 1
        tests += 1
    return tests, charges


def multiply(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def transpose(a):
    return list(zip(*a))


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


def kernel(indices):
    return [[F(a == b, indices.count(a)) for b in indices] for a in indices]


def traces():
    # Two transverse partitions, both with genuine changes of row.
    ka = kernel([1, 1, 2, 2])
    kb = kernel([1, 2, 1, 2])
    assert multiply(ka, ka) == ka and multiply(kb, kb) == kb
    tests = 0
    for values in product((-1, F(1, 3)), repeat=4):
        d = [[values[i]*int(i == j) for j in range(4)] for i in range(4)]
        s = multiply(multiply(ka, d), kb)
        a = multiply(s, transpose(s))
        b = multiply(multiply(d, kb), multiply(d, ka))
        p, q = a, b
        for _ in range(8):
            assert trace(p) == trace(q) >= 0
            p, q = multiply(p, a), multiply(q, b)
            tests += 1
    return tests


def retained_square():
    # With transpose, each row contributes an analytic power of its variable.
    # Directly check the surviving signed four-step cycles on the square.
    ka = kernel([1, 1, 2, 2])
    kb = kernel([1, 2, 1, 2])
    total = kept = 0
    for readings in product(range(4), repeat=4):
        t = readings + (readings[0],)
        edge = prod((ka if i % 2 else kb)[t[i]][t[i+1]] for i in range(4))
        weight = edge * prod((1, -1, 1, 1)[i] for i in readings)
        keep = int(len(set(readings)) == 4)
        assert keep == prod(moment(c) for c in Counter(readings).values())
        total += weight
        kept += weight * keep
    assert total >= 0 and kept < 0
    return total, kept


if __name__ == "__main__":
    tests, charges = laws()
    print(tests, "collision indicators,", charges, "fully interacting patterns")
    print(traces(), "signed matrix trace identities")
    print(*retained_square(), "full and retained signed traces on the small square")
