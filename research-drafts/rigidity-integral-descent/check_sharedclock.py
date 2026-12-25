"""Section 57 finite controls. The infinite construction uses prime theorems.
Run with Python 3 and SymPy from this directory.
"""
from itertools import product, combinations
from math import gcd, prod, lcm
from random import Random

from sympy import factorint, isprime, sqrt_mod, Matrix, Symbol, resultant
from visible import exposure, residual, gf_csolve
from check_threecuts import grad

indices = (1, 7, 13)


def f(P, t):
    x, y, z = P
    return t**3 + 2 + 4*x + 2*t*y + 2*t*t*z


def units(s, p):
    for P in product(([4] if p == 53 and s == 4 else range(p)), range(p), range(p)):
        if residual(s, *P) % p or not any(v % p for v in grad(s, *P)):
            continue
        if all(f(P, t) % p for t in indices):
            if s == 4 and p == 53:
                assert pow(3*P[0]-1, 26, 53) == 1
            return P
    raise AssertionError((s, p))


def contact(s, p, t):
    for x in range(min(100, p)):
        # Set z = z0 + l*y, and find roots of the cubic or quadratic in y.
        l = -pow(t, -1, p)
        z0 = -(t**3+2+4*x)*pow(2*t*t, -1, p) % p
        def pt(y):
            return x, y, (z0+l*y) % p
        d = (l*(1+l)) % p if s == 3 else 0
        c, fp, fm = [residual(s, *pt(y)) % p for y in (0, 1, -1)]
        b = ((fp-fm)*pow(2, -1, p)-d) % p
        a = (fp-d-b-c) % p
        if d:
            roots = gf_csolve([d, a, b, c], p)
        elif a:
            roots = [(-b+r)*pow(2*a, -1, p) % p
                     for r in sqrt_mod(b*b-4*a*c, p, all_roots=True)]
        elif b:
            roots = [-c*pow(b, -1, p) % p]
        else:
            roots = range(min(32, p)) if not c else []
        for y in roots:
            P = pt(y)
            assert residual(s, *P) % p == f(P, t) % p == 0
            if any(f(P, j) % p == 0 for j in indices if j != t):
                continue
            u, v, w = grad(s, *P)
            if (4*v-2*t*u) % p or (4*w-2*t*t*u) % p:
                return P
    raise AssertionError((s, p, t))


def transition(s, V, W):
    assert residual(s, *V) % 5 and residual(s, *W) % 7
    assert all(v % 6 == w % 6 for v, w in zip(V, W))
    for p in (2, 3, 5):
        Q = tuple(w % p for w in W)
        assert residual(s, *Q) % p == 0
        assert any(v % p for v in grad(s, *Q))
        assert all(f(Q, t) % p for t in indices)
        # A point agreeing modulo two suffices for agreement of f modulo four.
        if p == 2 and s == 4:
            assert Q == (0, 0, 1)  # use x=y=2, z^2=-7 for the Brauer condition
    assert Matrix([[4, 2*t, 2*t*t] for t in indices]).det() != 0
    used = set()
    factors = []
    for t in indices:
        q, rem = divmod(f(W, t), f(V, t))
        assert not rem and 53 < q < 2**64 and isprime(q)
        assert exposure(q) == 5 and f(V, t) % 5
        old = factorint(f(V, t))
        assert all(exposure(p**e) <= 4 for p, e in old.items())
        assert prod(p**e for p, e in old.items()) == f(V, t)
        for p in [*old, q]:
            p = int(p)
            assert isprime(p) and p > 5 and p != 53 and p not in used
            used.add(p)
            contact(s, p, t)
        factors.append(q)
    for p in range(7, 101):
        if isprime(p) and p not in used:
            units(s, p)
    # All p>100 outside the support are covered by the fiber bound of Section 56.
    print("surface", s, "products change by", factors, "contacts", len(used))


def resultant_test():
    rng = Random(5757)
    T = Symbol('T')
    overlaps = 0
    for i in range(600):
        V = tuple(rng.randrange(-100, 101) for _ in range(3))
        step = rng.choice((3, 5, 7, 9, 15))
        I = [1+step*j for j in range(rng.randrange(3, 12))]
        delta = lcm(*(abs(f(V, t)) for t in I[:i % 5]))
        W = tuple(x+rng.randrange(1, 80)*delta for x in V)
        d = [gcd(f(V, t), f(W, t)) for t in I]
        overlaps += prod(d) != lcm(*d)
        R = abs(int(resultant(f(V, T), f(W, T), T)))
        D = prod(b-a for a, b in combinations(I, 2))
        assert R and (R*D) % prod(d) == 0
    print("600 resultant tests,", overlaps, "with shared prime factors")


if __name__ == "__main__":
    transition(3, (1, 1, 1), (343655584801, 55765928989, 241261841239))
    transition(4, (34, 2, 15), (53276645044126, 38433324443828, 35553505792809))
    resultant_test()
