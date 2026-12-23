"""Finite checks for the two-witness decision.

No appeal to a search cutoff is used to infer global insolubility.
For the square family the positive witness is constructed from a prime.
"""
from itertools import permutations
from math import gcd
from sympy import factorint, jacobi_symbol, primerange, sqrt_mod


def bezout(a, b):
    if b == 0:
        return 1, 0
    x, y = bezout(b, a % b)
    return y, x - (a // b) * y


def F(a, t, X, u, v):
    return t*(t*u + X*v - a) + X**2


def check_square_family():
    assert F(5, 121, 44, 1, -3) == 0
    assert 121 % 40 == 1
    roots = {u for u in range(5) if u*u % 5 == 4}
    assert roots == {2, 3}
    assert all(jacobi_symbol(u, 5) == -1 for u in roots)
    for p in primerange(2, 400):
        m = p**5
        t = 9 if p != 3 else 49
        assert t % 40 == 9 and gcd(t, p) == 1
        assert F(5, t, 0, 5*pow(t, -1, m), 0) % m == 0
    count = 0
    primes = list(primerange(3, 30000))
    for a in range(5, 166, 4):
        if max(factorint(a).values()) != 1:
            continue
        classes = {u*u % a for u in range(1, a) if jacobi_symbol(u, a) == 1}
        for b in classes:
            r = next(p for p in primes if p*p % a == b and jacobi_symbol(a, p) == 1)
            Y = int(sqrt_mod(a, r))
            assert gcd(r, Y) == 1
            t, X = r*r, r*Y
            c = (a-Y*Y)//r
            u, v = bezout(r, Y)
            assert t % 8 == 1 and t % a == b
            assert F(a, t, X, c*u, c*v) == 0
            count += 1
        # Exhaust every X modulo t for these small t.  For fixed t, X
        # solving in u,v is equivalent to the single gcd divisibility.
        for t in range(-319, 321, 8):
            if gcd(a, t) == 1:
                for X in range(abs(t)):
                    if (t*a-X**2) % gcd(t*t, t*X) == 0:
                        assert t % a in classes
    print(count, "Jacobi classes constructed, all small signed levels checked")


def check_local_rules():
    for d in (2, 3):
        for g in permutations(range(d)):
            if any(i == g[i] for i in range(d)):
                continue
            for i in range(d):
                j = i
                for _ in range(d):
                    j = g[j]
                assert i == j
    # In the cubic case nonconstant D can require a prime cube.
    # Check uniform availability for irreducible binary-coefficient
    # polynomials in one variable when the prime is large enough.
    count = 0
    for p in primerange(29, 109):
        units = set(range(1, p))
        for d in (2, 3):
            powers = {pow(i, d, p) for i in units}
            for h in units:
                values = {(y*y-h) % p for y in range(p)}
                if 0 in values:
                    continue
                ratios = {(-x*pow(b, -1, p)) % p for x in powers for b in values}
                assert ratios == units
                count += 1
    print(count, "finite-field unit tests and all fixed-point-free permutations checked")


if __name__ == '__main__':
    check_square_family()
    check_local_rules()
