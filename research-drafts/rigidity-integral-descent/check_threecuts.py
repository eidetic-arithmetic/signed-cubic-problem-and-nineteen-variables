"""Exact finite controls for Section 56. Python 3 and SymPy.
For p > 300 outside the support use the fiber count in the paper.
"""
from itertools import product, combinations
from math import lcm, prod
from random import Random
from sympy import Matrix, factorint, isprime, primerange, sqrt_mod
from sympy.ntheory.modular import crt
from visible import exposure, residual, gf_csolve

rows = [(a, j) for a in range(1, 8) for j in (1, 2)]
start, stop = 13, 23


def reading(P, a, j):
    x, y, z = P
    return x + a*y + a*a*z + j


def grad(s, x, y, z):
    if s == 3:
        return -18*x*x-2*x, z*(2*y+z), y*(2*z+y)
    return 3*y*y+z*z-3*x*x, 2*y*(3*x-1), 2*x*z


def power(v, p):
    if not v:
        return 10**50
    t = 1
    while v % (t*p) == 0:
        t *= p
    return t


def short_lift(s, p):
    k = power(lcm(*range(1, stop+1)), p)
    # Search nonsingular points and continue until orders and units are fixed.
    rng = Random(s*1000+p)
    P, m = (0, 0, 0), 1
    for _ in range(24):
        choices = []
        for offsets in product(range(p), repeat=3):
            Q = tuple(v+m*t for v, t in zip(P, offsets))
            if s == 4 and p == 2 and (Q[0]-2) % min(m*p, 16):
                continue
            if residual(s, *Q) % (m*p) or not any(t % p for t in grad(s, *Q)):
                continue
            price = max(power(reading(Q, *row), p) for row in rows)
            choices.append((price, rng.random(), Q))
            if price*k <= m*p and len(choices) > 4:
                break
        price, _, P = min(choices)
        m *= p
        if price*k <= m:
            assert s != 4 or p != 2 or P[0] % 16 == 2
            return m, P
    raise AssertionError("local precision")


def local_contact(s, p, row):
    # Solve on the chosen plane, with x fixed. The product model can retain degree three.
    a, j = row
    inv = pow(a*a, -1, p)
    for x in range(min(80, p)):
        def pt(y):
            return x, y, (-(x+a*y+j)*inv) % p
        c, f1, fm = (residual(s, *pt(y)) % p for y in (0, 1, -1))
        cubic = (-a*inv*(1-a*inv)) % p if s == 3 else 0
        b = ((f1-fm)*pow(2, -1, p)-cubic) % p
        h = (f1-b-c-cubic) % p
        if cubic:
            roots = gf_csolve([cubic, h, b, c], p)
        elif h:
            roots = [((u-b)*pow(2*h, -1, p)) % p
                     for u in sqrt_mod(b*b-4*h*c, p, all_roots=True)]
        else:
            roots = [(-c*pow(b, -1, p)) % p] if b else []
        for y in roots:
            P = pt(y)
            if any(reading(P, *r) % p == 0 for r in rows if r != row):
                continue
            u, v, w = grad(s, *P)
            if (v-a*u) % p or (w-a*a*u) % p:
                assert residual(s, *P) % p == reading(P, *row) % p == 0
                return P
    return None


def unit_choice(s, p):
    for x in ([4] if s == 4 and p == 53 else range(1, p)):
        for y in range(p):
            for z in range(p):
                P = x, y, z
                if residual(s, *P) % p or not any(t % p for t in grad(s, *P)):
                    continue
                if all(reading(P, *r) % p for r in rows):
                    if s == 4 and p == 53:
                        assert pow(3*x-1, 26, p) == 1
                    return P
    raise AssertionError((s, p))


def fake(s):
    primes = list(primerange(2, stop+1))
    moduli, points = zip(*(short_lift(s, p) for p in primes))
    D = prod(moduli)
    x, y, z = (int(crt(moduli, vals)[0]) for vals in zip(*points))
    rng = Random(5700+s)
    for _ in range(5000):
        t = D*rng.randrange(300, 3000)
        V = (x, y, z+t) if s == 3 else (x+t, y, z+t)
        vals = [reading(V, *r) for r in rows]
        if not residual(s, *V) or max(vals) >= 2**64 or any(v % 53 == 0 for v in vals):
            continue
        support = {}
        for r, val in zip(rows, vals):
            fac = factorint(val)
            assert prod(p**e for p, e in fac.items()) == val
            if any(exposure(int(p)**int(e)) > start for p, e in fac.items()):
                break
            for p, e in fac.items():
                assert isprime(p) and p < 2**64
                if p > stop:
                    support.setdefault(int(p), []).append(r)
            if any(len(L) > 1 for L in support.values()):
                break
        else:
            if any(local_contact(s, p, L[0]) is None for p, L in support.items()):
                continue
            for p, m, Q in zip(primes, moduli, points):
                assert residual(s, *Q) % m == 0
                k = power(lcm(*range(1, stop+1)), p)
                for r, val in zip(rows, vals):
                    u = power(val, p)
                    assert m % (u*k) == 0 and (val-reading(Q, *r)) % (u*k) == 0
            for p in primerange(stop+1, 301):
                if p not in support:
                    unit_choice(s, p)
            print(s, "false tuple", V, "residual", residual(s, *V),
                  "support primes above window", len(support))
            return
    raise AssertionError(("no example", s, D))


def check_recovery():
    # Three unrelated residues may each be small in a different direction.
    # Test the determinant loss and the lcm lower bound independently.
    count = 0
    for I in combinations(range(1, 8), 3):
        D = Matrix([[1, a, a*a] for a in I])
        h = int(D.det())
        M = 100000*h
        U = Matrix([5, -3, 7])
        P = U + (M//h)*D.adjugate()*Matrix([1, -5, 2])
        lifted = (D*P).applyfunc(lambda v: (v+M//2) % M - M//2)
        assert D.inv()*lifted == U and all(v % (M//h) == 0 for v in P-U)
        count += 1
    for c in range(1, 50):
        for shifts in combinations(range(8), 4):
            vals = [c+j for j in shifts]
            assert lcm(*vals)*prod(j-i for i, j in combinations(shifts, 2)) >= prod(vals)
    print(count, "direction triples and", 49*70, "lcm tests")


if __name__ == "__main__":
    check_recovery()
    for s in (3, 4):
        fake(s)
