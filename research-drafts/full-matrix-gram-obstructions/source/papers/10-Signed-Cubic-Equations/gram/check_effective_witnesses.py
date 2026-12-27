"""Exact checks for effective-witnesses.md. Run with Python 3 and SymPy."""

from itertools import product

from sympy import Matrix, Poly, symbols


def recover_duplication():
    x, z = symbols("x z")
    p = (x**2+25*z**2)**2
    q = 4*x*z*(x**2-25*z**2)

    def row(f):
        g = Poly(f, x, z)
        return [g.coeff_monomial(x**i*z**(7-i)) for i in range(8)]

    # Homogeneous resultant identities for both pure seventh powers.
    products = [x**i*z**(3-i)*g for g in (p, q) for i in range(4)]
    coeff = Matrix([row(f) for f in products])
    det = coeff.det()
    assert det
    for j in (0, 7):
        a = det*coeff.inv()[j, :]
        assert all(c.is_Integer for c in a)
        assert (sum(c*f for c, f in zip(a, products, strict=True))
                - det*x**j*z**(7-j)).expand() == 0
    print("Two resultant identities, absolute determinant", abs(det))


def base_for(n, s):
    lo, hi = 0, abs(n)+1
    while lo+1 < hi:
        mid = (lo+hi)//2
        if mid**s <= abs(n):
            lo = mid
        else:
            hi = mid
    return max(2, lo+1)


def codes():
    count = 0
    for b in range(2, 6):
        for s in range(1, 6):
            for a in product(range(1-b, b), repeat=s):
                n = sum(t*b**i for i, t in enumerate(a))
                if (b-1)**(2*s) <= 1+n*n <= b**(2*s):
                    assert b <= base_for(n, s)
                    assert all(t*t <= (b-1)**2 for t in a)
                    count += 1
    print(count, "accepted signed digit tuples")


def lift_examples():
    count = 0
    for s in range(1, 19):
        cases = set(range(-100, 101))
        for b, sign, offset in product((2, 5, 10, 10**8), (-1, 1), (-1, 0, 1)):
            cases.add(sign*(b**s+offset))
        for n in cases:
            b = base_for(n, s)
            q = abs(n)
            a = []
            for _ in range(s):
                q, r = divmod(q, b)
                a.append(r if n >= 0 else -r)
            assert q == 0 and n == sum(t*b**i for i, t in enumerate(a))
            assert (b-1)**(2*s) <= 1+n*n <= b**(2*s)
            assert all(abs(t) <= b-1 for t in a)
            count += 1
    print(count, "constructed signed tests")


if __name__ == "__main__":
    recover_duplication()
    codes()
    lift_examples()
