"""Exact path, congruence, pruning and exponent checks for fresh-prime-trees.md."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, isqrt, lcm, prod


def primes():
    for n in range(5+108*500, 5+108*1000, 108):
        if all(n % d for d in range(2, isqrt(n)+1)):
            yield n


def step(state, i, p, q):
    a, f, d = state
    return q*a, q*f+(p-q)*i*d, p*d


def value(state, t):
    a, f, d = state
    y, rem = divmod(a*t+f, d)
    assert not rem
    return y


def path_state(path):
    state = (1, 0, 1)
    for i, p, q in path:
        state = step(state, i, p, q)
    return state


def recover_root(paths):
    # The deleted primes in these paired examples are disjoint.
    t, modulus = 3, 108
    for path in paths:
        a, f, d = path_state(path)
        t += modulus*((-f-a*t)*pow(a*modulus, -1, d) % d)
        modulus *= d
    return t+modulus


def check_paths():
    names = list(primes())
    paths = []
    for index, (i, j) in enumerate((i, j) for i, j in product(range(3), repeat=2) if i != j):
        p, q, u, v = names[4*index:4*index+4]
        paths.append(((i, p, q), (j, u, v)))
    checks = 0
    for left, right in combinations(paths, 2):
        t = recover_root((left, right))
        readings = [(t-j, F(j)) for j in range(3)]
        for path in (left, right):
            current = t
            for h, (i, p, q) in enumerate(path, 1):
                state = path_state(path[:h])
                a, f, d = state
                assert (current-i) % p == 0
                current = i+q*((current-i)//p)
                assert current == value(state, t) and current % 108 == 3
                assert gcd(a, d) == 1
                for j in range(3):
                    if j != i:
                        preimage = F(j*d-f, a)
                        assert preimage.denominator == a
                        readings.append((current-j, preimage))
        for (u, x), (v, y) in combinations(readings, 2):
            determinant = x.numerator*y.denominator-y.numerator*x.denominator
            assert determinant and determinant % gcd(u, v) == 0
            checks += 1
    return checks


def check_overlap():
    # Test the reciprocal lcm cost when deleted names can agree across paths.
    counts = 0
    for p, q, u, v in product((5, 7, 11, 13), repeat=4):
        if p == q or u == v:
            continue
        assert lcm(p*q, u*v) == prod({p, q, u, v})
        counts += 1
    return counts


def check_pruning():
    # Ternary tree of depth two and two independent directions at the root.
    checks = 0
    for mask in range(1 << 13):
        removed = [(mask >> j) & 1 for j in range(13)]
        weight = 9*removed[0]+6*sum(removed[1:4])+4*sum(removed[4:])
        for j in range(3):
            if sum(removed[4+3*j:7+3*j]) >= 2:
                removed[j+1] = 1
        if removed[0] or sum(removed[1:4]) >= 2:
            assert weight >= 9
        checks += 1
    for bits in product((0, 1), repeat=7):
        if bits[0] or max(sum(bits[1:4]), sum(bits[4:])) >= 2:
            assert 3*bits[0]+2*sum(bits[1:]) >= 3
        checks += 1
    return checks


def check_thresholds():
    # Distinct prime names per leaf, with counts (1,0,1), (0,2,0).
    counts = Counter()
    for a, b, c, d in product(range(3), repeat=4):
        for u, v, w in product(range(4), repeat=3):
            first = a < u and b < w
            second = c < v and d < v
            counts[u, v, w, first, second] += 1
    for u, v, w in product(range(4), repeat=3):
        assert counts[u, v, w, True, True] == u*w*v*v
        assert counts[u, v, w, True, False] == u*w*(9-v*v)
        assert counts[u, v, w, False, True] == (9-u*w)*v*v
        assert counts[u, v, w, False, False] == (9-u*w)*(9-v*v)
    return 4**3


def check_powers():
    for j in range(1, 101):
        theta = F(j, 100)
        phi = max(theta/2, min(theta, F(1, 3)))
        eps = phi/10
        gamma = phi-eps/4
        for c in range(5):
            beta = 10**6
            cost = (c+10)*gamma/beta
            assert gamma-cost > phi-eps and 2*gamma < 1
            assert 2*gamma < theta or (cost+gamma < theta and cost+3*gamma < 1)


if __name__ == "__main__":
    check_powers()
    print(check_paths(), "nonzero path determinants")
    print(check_overlap(), "lcm patterns")
    print(check_pruning(), "charging patterns")
    print(check_thresholds(), "threshold triples")
