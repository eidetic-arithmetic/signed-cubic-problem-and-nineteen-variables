"""Exact finite identities for free-paths.md. Standard library only."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import permutations, product
from math import prod


def check_profiles():
    # Each of two cells has a nonempty clean AB and BC population and no ABC.
    types = [v for v in product(range(2), repeat=3) if v != (1, 1, 1)]
    cells = []
    for counts in product(range(3), repeat=len(types)):
        b = sum(n * v[1] for n, v in zip(counts, types))
        ab = sum(n * v[0] * v[1] for n, v in zip(counts, types))
        bc = sum(n * v[1] * v[2] for n, v in zip(counts, types))
        c = sum(n * v[2] for n, v in zip(counts, types))
        if ab and bc:
            cells.append((sum(counts), b, ab, bc, c))
    for t, b, ab, bc, c in cells:
        assert -F(ab * c, t) <= -F(min(ab, bc)**2, t)
        for v in (F(0), F(1, 4), F(1)):
            cov = -ab * F(bc, b) - v * (bc - b * F(bc, b))
            assert cov == -F(ab * bc, b) <= -F(min(ab, bc)**2, t)
    return len(cells)


def integer(i, t):
    return (t - i) // (3 - i)


def build(rows, i, band):
    weights = defaultdict(dict)
    for t in rows:
        n = integer(i, t)
        labels = [a for a in band if n % a == 0]
        for a in labels:
            weights[n // a][t] = F(1, len(labels))
    graph = {t: defaultdict(F) for t in rows}
    for fiber in weights.values():
        z = sum(fiber.values())
        for t, u in product(fiber, repeat=2):
            graph[t][u] += fiber[t] * fiber[u] / z
    for t, row in graph.items():
        assert sum(row.values()) == 1
        for u, prob in row.items():
            assert prob == graph[u][t]
    return graph


def apply_kernel(graph, function):
    return {t: sum(w * function[u] for u, w in row.items())
            for t, row in graph.items()}


def mean(v):
    return sum(v.values()) / len(v)


def check_paths():
    # Actual progression. The synthetic test prime list lies above both bands.
    x = 108 * 2600 + 3
    bands = (range(1, 125), range(1, 172))
    rows = list(range(x + 108, 2*x, 108))
    A, B, C = 0, 1, 2
    choices = {i: [build(rows, i, band) for band in bands] for i in (A, B)}
    kernels = {i: {t: defaultdict(F) for t in rows} for i in (A, B)}
    for i in (A, B):
        for graph in choices[i]:
            for t in rows:
                for u, weight in graph[t].items():
                    kernels[i][t][u] += weight / len(bands)
    changes = sum(u != t for graph in kernels.values()
                  for t, row in graph.items() for u in row)
    assert changes > 0
    primes = [q for q in range(173, 410)
              if all(q % j for j in range(2, int(q**0.5) + 1))]
    # A prime greater than 171 cannot divide any moving label.
    d = {i: {t: sum(integer(i, t) % p == 0 for p in primes) for t in rows}
         for i in (A, B, C)}
    g = {t: F(d[B][t] == 0) for t in rows}
    assert apply_kernel(kernels[B], g) == g
    tests = 0
    for z, centered in product((F(0), F(-1), F(2, 3)), (False, True)):
        f = {t: z ** d[A][t] for t in rows}
        h = {t: z ** d[C][t] for t in rows}
        if centered:
            a0 = sum(f[t]*g[t] for t in rows) / sum(g.values())
            h0 = sum(h[t]*g[t] for t in rows) / sum(g.values())
            f = {t: (f[t]-a0)/2 for t in rows}
        else:
            h0 = mean(h)
        h = {t: (h[t]-h0)/2 for t in rows}
        assert apply_kernel(kernels[A], f) == f
        p = mean({t: f[t]*h[t]*g[t] for t in rows})
        v = f
        for j in range(1, 8):
            v = apply_kernel(kernels[B if j % 2 else A], {t: v[t]*h[t] for t in rows})
            if j % 2:
                moment = mean({t: f[t]*h[t]*v[t] for t in rows})
                assert moment >= p**(j+1)
                tests += 1
    return changes, tests


def check_affine():
    # Division is made exact by solving the successive congruences on the root.
    primes = (11, 13, 17, 19, 23, 29)
    total = 0
    for i, j in permutations(range(3), 2):
        for g, a, h, b, k, c in permutations(primes):
            steps = ((i, g, a), (j, h, b), (i, k, c))
            slope = F(1)
            shift = F(0)
            base, modulus = 0, 1
            for pivot, old, new in steps:
                for u in range(old):
                    t = base + modulus*u
                    if (slope*t + shift - pivot) % old == 0:
                        base = t
                        break
                else:
                    raise AssertionError("missing residue")
                modulus *= old
                slope *= F(new, old)
                shift = pivot + (shift - pivot) * F(new, old)
            x = base + 10**15 * modulus
            y = x
            for pivot, old, new in steps:
                assert (y - pivot) % old == 0
                y = pivot + (y-pivot)//old*new
            assert y == slope*x + shift
            assert F(y, x).limit_denominator(prod(primes)) == slope
            assert Counter(q for q in primes if slope.numerator % q == 0) == Counter((a,b,c))
            assert Counter(q for q in primes if slope.denominator % q == 0) == Counter((g,h,k))
            total += 1
    return total


if __name__ == "__main__":
    print(check_profiles(), "profile count tables")
    changes, tests = check_paths()
    print(changes, "nonconstant transitions and", tests, "spectral inequalities")
    print(check_affine(), "integral paths with the slope recovered from the ends")
