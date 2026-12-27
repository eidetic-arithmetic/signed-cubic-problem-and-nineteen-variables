"""Finite identities in joint-remainder.md. No asymptotic estimates are tested."""
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, prod
from random import Random

rng = Random(260312)


def subsets(values):
    for j in range(len(values)+1):
        yield from combinations(values, j)


def check_faces():
    # Evaluate every centered CRT coefficient on a complete period, by
    # counting its eight expanded terms. Include a small profile modulus.
    total = 0
    for s in (1, 7, 13, 91):
        for ds in product((1, 17, 19, 23, 29, 17**2, 19*23), repeat=3):
            if any(gcd(a, b) > 1 for a, b in combinations(ds, 2)):
                continue
            length_terms = sum(F((-1)**(3-len(J)), 108*s*prod(ds[j] for j in J)) *
                               prod(F(1, ds[j]) for j in range(3) if j not in J)
                               for J in subsets(range(3)))
            assert length_terms == 0
            if any(d == 1 for d in ds):
                assert all(prod(F(int((t-j) % ds[j] == 0)) - F(1, ds[j])
                                for j in range(3)) == 0 for t in (3, 111))
            total += 1
    return total


def check_profile_classes():
    count = 0
    for i in range(3):
        c = 3-i
        other = [j for j in range(3) if j != i]
        for t in range(111, 108*800+4, 108):
            origin = t-i
            g = prod(p for p in (7, 13, 19, 37) if origin % p == 0)
            h = prod(p for p in (7, 13, 19, 37)
                     if any((t-j) % p == 0 for j in other))
            b = prod(p for p in (41, 43, 47, 53)
                     if any((t-j) % p == 0 for j in other))
            q = (108//c)*h*b
            assert origin % (c*g) == 0
            n = origin//(c*g)
            assert gcd(n, q) == 1 and n % (108//c) == pow(g, -1, 108//c)
            for k in (-1, 1, 2):
                shifted = i+c*g*(n+k*q)
                assert (shifted-t) % (108*g*h*b) == 0
            count += 1
    return count


def check_expansions():
    total = 0
    for _ in range(1000):
        # Model rough parts including prime powers. Use arbitrary signed tests.
        ps = (11, 13, 17)
        es = tuple(rng.randrange(3) for p in ps)
        divisors = sorted(prod(p**e for p, e in zip(ps, exps))
                          for exps in product(*(range(e+1) for e in es)))
        values = {d: rng.randint(-7, 7) for d in divisors}
        lam = {}
        for d in divisors:
            lam[d] = sum((-1)**len(S)*values[d//prod(S)]
                         for S in subsets([p for p in ps if d % p == 0]))
            assert sum(lam[e] for e in divisors if d % e == 0) == values[d]
        total += len(divisors)
    return total


def check_partition():
    rows = 0
    for _ in range(400):
        t = 3 + 108*rng.randrange(1, 5000)
        indices = (1, 7, 11, 13, 17, 49, 53, 149)
        coeff = [{d: rng.randrange(-4, 5) for d in indices} for _ in range(3)]
        def centered(i, d):
            return coeff[i][d]*(int((t-i) % d == 0)-F(1, d))
        direct = prod(sum(centered(i, d) for d in indices) for i in range(3))
        parts = [F(0)]*4
        for ds in product(indices, repeat=3):
            pairs = list(combinations(ds, 2))
            small = sum(a*b <= 100 for a, b in pairs)
            if small >= 2:
                assert prod(ds) <= 100**2
            label = (0 if any(gcd(a,b) != 1 for a,b in pairs) else
                     1 if prod(ds) <= 100**2 else 2 if small else 3)
            parts[label] += prod(centered(i,d) for i,d in enumerate(ds))
        assert sum(parts) == direct
        rows += 1
    return rows


if __name__ == "__main__":
    print("Exact arithmetic only. No distributional or asymptotic claims.")
    print("Coprime CRT length cancellations", check_faces())
    print("Normalized profile classes", check_profile_classes())
    print("Prime-power divisor inversions", check_expansions())
    print("Centered row decompositions", check_partition())
