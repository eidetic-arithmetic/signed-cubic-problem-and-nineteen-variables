"""Finite checks for 'One surface, incompatible integral coordinates'.

Only Python's standard library is required. This does not certify purity,
cohomology, rigidity, or quantifiers over all primes and all genera.
"""
from itertools import combinations, count, islice, product
from math import gcd, isqrt, prod


def primes_after(n):
    return (k for k in count(n + 1)
            if all(k % d for d in range(2, isqrt(k) + 1)))


def crt(residues, moduli):
    m = prod(moduli)
    assert len(residues) == len(moduli)
    z = sum(r * (m // d) * pow(m // d, -1, d)
            for r, d in zip(residues, moduli)) % m
    assert all((z - r) % d == 0 for r, d in zip(residues, moduli))
    return z


def conics():
    sporadic = set()
    for D in range(1, 201):
        for x, y in product(range(-20, 21), repeat=2):
            u, v = (D - 1) * x + 2 * D * y, 2 * x + (1 - D) * y
            assert u + v == (D + 1) * (x + y)
            assert u*u + D*v*v == (D+1)**2 * (x*x + D*y*y)
            f, g = x*x + D*y*y - 1, x + y - 1
            if f and g and g % f == 0:
                assert max(abs(x), abs(y)) <= 2
                if D == 1:
                    sporadic.add((x, y))
    assert len(sporadic) == 9
    print("Norm reflection and sporadic bounds: 1<=D<=200, |X|,|Y|<=20")
    print("D=1 projections:", sorted(sporadic))

    def soluble(c, m):
        x, y = c
        return ((x + y - 1) % m == 0 or
                any((x-a) % m == (y-b) % m == 0 for a, b in sporadic))

    for r in range(2, 31):
        m = 2**r
        assert soluble((0, 0), m)
        for b in (2, m // 2):
            assert gcd(m, 2*b*b - 1) == 1 and not soluble((b, b), m)
    for k in range(1, 10):
        primes = list(islice(primes_after(6), k))
        m = prod(primes)
        classes = set()
        good = set()
        for bits in product(range(2), repeat=k):
            x = crt([-2 + b for b in bits], primes)
            y = crt([-1 - b for b in bits], primes)
            if bits == (0, 1):
                assert (x, y) == (54, 20)
            assert gcd(x*x + y*y - 1, m) == 1
            orbit = tuple(sorted((x, y)))
            classes.add(orbit)
            if soluble((x, y), m):
                good.add(orbit)
            assert soluble((x, y), m) == (len(set(bits)) == 1)
        assert len(good) == 1 and len(classes) == 2**(k - 1)
    print("Both dyadic families: r=2..30. CRT orbit counts: k=1..9.")


def gf2_rank(rows):
    basis = {}
    for row in rows:
        while row:
            i = row.bit_length() - 1
            if i not in basis:
                basis[i] = row
                break
            row ^= basis[i]
    return len(basis)


def parity(a, p):
    assert a
    bit = 0
    while a % p == 0:
        a //= p
        bit ^= 1
    return bit


def construction(h):
    n = 2*h + 2
    stream = primes_after(n)
    twists = [next(stream), next(stream)]
    edges = {(i, j): next(stream) for i in (0, 1) for j in range(2, n)}
    prescriptions = {q: [q*i for i in range(n-1)] + [1] for q in twists}
    for (i, j), p in edges.items():
        residues = list(range(n))
        residues[j] = residues[i] + p
        prescriptions[p] = residues
    moduli = [p*p for p in prescriptions]
    level = prod(moduli)
    roots = [crt(list(row), moduli) for row in zip(*prescriptions.values())]
    for i in range(1, n):
        roots[i] += (i if i < n-1 else 2*n) * level
    assert roots[0] == 0 and roots == sorted(set(roots))
    assert roots[-1] > 2*roots[-2]
    for q in twists:
        assert roots[-1] % q == 1
        assert all(r % q == 0 for r in roots[:-1])
        assert len({(r//q) % q for r in roots[:-1]}) == n - 1

    # At the branch itself the reciprocal of -H'(r_i) represents
    # the same squareclass as -H'(r_i).
    def evaluation(i, j):
        if i != j:
            return roots[i] - roots[j]
        return -prod(roots[i] - r for r in roots if roots[i] != r)

    quotients = [evaluation(0, j)*evaluation(1, j) for j in range(n)]
    rows = []
    for (i, j), p in edges.items():
        row = sum(parity(x, p) << t for t, x in enumerate(quotients))
        assert row == (1 << i) + (1 << j)
        rows.append(row)
    assert gf2_rank(rows) == n-1
    # Choose m without factoring all the branch differences.
    m = 4 * prod(b-a for a, b in combinations(roots, 2))
    assert m > roots[-1]
    t = twists[0]
    power = 1
    while m % (power*t) == 0:
        power *= t
    b = crt([-1, 1], [power, m // power])
    assert (b*b - 1) % m == 0 and 1 < b < m-1
    print("h=%d n=%d twists=%s rank=%d mixed sign excluded" %
          (h, n, twists, gf2_rank(rows)))
    if h == 1:
        print("h=1 roots:", roots)


def small_genus_one():
    roots = [0, 1, 2, 4]
    for p, expected in ((5, 8), (7, 4)):
        affine = sum((y*y + prod(x-r for r in roots)) % p == 0
                     for x, y in product(range(p), repeat=2))
        infinity = sum((y*y + 1) % p == 0 for y in range(p))
        assert affine + infinity == expected
    def value(x, r):
        return x-r if x != r else -prod(x-t for t in roots if t != x)
    v = [value(0, r)*value(4, r) for r in roots[:3]]
    assert v == [32, -3, -4]
    for n in range(1, 4):
        for subset in combinations(v, n):
            z = prod(subset)
            assert z < 0 or isqrt(z)**2 != z
    assert 5 % 4 == 1 and 5 % 3 == 2
    print("Quartic roots 0,1,2,4: counts 8,4, classes", v)


def failed_case():
    # Symmetric quartic. The character from the two middle roots
    # evaluates to the same squareclass at all four branch points.
    roots = [-2, -1, 1, 2]
    values = []
    for x in roots:
        slope = prod(x-t for t in roots if t != x)
        a = prod(x-t if t != x else -slope for t in (-1, 1))
        values.append(a)
    assert values == [3, 12, 12, 3]
    print("Failure control: symmetric quartic evaluation representatives", values)


if __name__ == "__main__":
    conics()
    failed_case()
    small_genus_one()
    for genus in range(1, 9):
        construction(genus)
