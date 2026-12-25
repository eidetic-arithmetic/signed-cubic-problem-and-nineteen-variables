"""Check the finite shadow of descent and the primitive-coordinate test."""
from itertools import product
from math import gcd, lcm


def descent():
    # Kummer quotient -> Sel_N -> Sha[N].  On the last group the
    # transition to m is multiplication by N/m, not restriction.
    count = 0
    for a, b in product(range(1, 13), repeat=2):
        exponent = lcm(a, b)
        for m in range(1, 13):
            for d in {1, 2, 3, exponent}:
                n = m*d
                image = {(d*x % a, d*y % b)
                         for x in range(a) for y in range(b)
                         if n*x % a == n*y % b == 0}
                assert len(image) == (gcd(a, n)//gcd(a, d))*(gcd(b, n)//gcd(b, d))
                if d == exponent:
                    assert image == {(0, 0)}
                if (a, b, m, d) == (9, 9, 3, 1):
                    assert (3, 0) in image
                if (a, b, m, d) == (9, 9, 3, 3):
                    assert (3, 0) in image
                count += 1
    return count


def primitive_test():
    count = 0
    for d in range(2, 17):
        prime_powers = [p**max(e for e in range(1, 6) if not d % p**e)
                        for p in (2, 3, 5, 7, 11, 13) if not d % p]
        for v in product(range(d), repeat=3):
            if gcd(d, *v) != 1:
                continue
            direct = {tuple(c*t % d for t in v) for c in range(d)}
            for m in prime_powers:
                i = next(i for i, t in enumerate(v) if gcd(t, m) == 1)
                for u in direct:
                    c = u[i]*pow(v[i], -1, m) % m
                    assert all((s-c*t) % m == 0 for s, t in zip(u, v))
            assert len(direct) == d
            count += 1
    return count


def elliptic_image(p):
    # Smooth elliptic curve y^2 = x^3 - 2 with Q = (3,5).
    assert p >= 5
    pts = [(x, y) for x, y in product(range(p), repeat=2)
           if (y*y-x**3+2) % p == 0]+[None]

    def add(P, Q):
        if P is None or Q is None:
            return Q if P is None else P
        x, y = P
        t, u = Q
        if x == t and (y+u) % p == 0:
            return None
        s = (3*x*x*pow(2*y, -1, p) if x == t
             else (y-u)*pow(x-t, -1, p))
        a = (s*s-x-t) % p
        return a, (s*(x-a)-y) % p

    for P in pts:
        R = None
        for _ in pts:
            R = add(R, P)
        assert R is None
    P, R = (3 % p, 5 % p), None
    orbit = []
    for _ in pts:
        orbit.append(R)
        R = add(R, P)
    return len(pts), orbit


if __name__ == "__main__":
    print("descent tests", descent(), "primitive vectors", primitive_test())
    orders, orbits = zip(*(elliptic_image(p) for p in (5, 7, 11, 13)))
    values = {tuple(A[i % n] for n, A in zip(orders, orbits))
              for i in range(lcm(*orders))}
    assert len(values) == lcm(*(len(set(A)) for A in orbits))
    assert len(values) < len(set(orbits[0]))*len(set(orbits[1]))*len(set(orbits[2]))*len(set(orbits[3]))
    print("orders", orders, "joint reductions of cyclic subgroup", len(values))
