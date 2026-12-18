"""Exact arithmetic checks for Definite pencils and marked cubic twists."""
from fractions import Fraction
from itertools import product


def curve_counts(p):
    affine_c = sum((u**3 - 6*t**3 - t*t - 1) % p == 0
                   for t, u in product(range(p), repeat=2))
    infinity_c = sum((u**3 - 6) % p == 0 for u in range(p))
    affine_e = sum((y*y - x**3 - 16) % p == 0
                   for x, y in product(range(p), repeat=2))
    return affine_c + infinity_c, affine_e + 1


def determinant3(rows):
    a, b, c = rows
    return sum(a[i] * (b[(i+1) % 3]*c[(i+2) % 3] -
                       b[(i+2) % 3]*c[(i+1) % 3]) for i in range(3))


def bench_three():
    for p, expected in [(7, (12, 9)), (19, (13, 27)), (43, (57, 36))]:
        assert curve_counts(p) == expected
    assert [r for r in range(43) if (r**3 + r + 6) % 43 == 0] == [21, 29, 36]
    assert all((6*r**3 + r*r + 1) % 5 for r in range(5))
    for t in range(-40, 41):
        rows = [[1, 0, 6*t], [-t, 1, t], [0, -t, 1]]
        assert determinant3(rows) == 6*t**3 + t*t + 1
    for y, z in product(range(-8, 9), repeat=2):
        n = y*z*(y+z)
        if n == 0:
            continue
        x, h = -4*y*z, 4*y*z*(y-z)
        a, k = 16*n*n, 4*n
        assert h*h == x**3 + a
        assert Fraction(h-k, -8*z**3) == Fraction(y, z)
        xp = Fraction(x**3 + 4*a, x**2)
        hp = Fraction(h*(x**3 - 8*a), x**3)
        assert hp**2 == xp**3 - 27*a
        assert Fraction(h**3-9*h*k*k, x**3) == hp
        assert Fraction(3*k*(h*h-k*k), x**3) == 3*k


def vieta_examples():
    weights = [8*i - 3 for i in range(1, 7)]
    assert all(((8*s-20+36) % 16 == 0) == (s % 2 == 0) for s in range(16))
    assert all(((288-16*a)//16) % 2 == 1 for a in weights)
    assert (36**2 - 20*36 + 112)//16 == 43
    u, v = 1, 1
    for _ in range(50):
        w = [0, u, v, 1, 0, 0]
        s = sum(x*x for x in w)
        t = (1+s)//2
        assert u*u - 7*v*v == -6 and u % 2 == v % 2 == 1
        assert -16*t + 8*s - 20 == -28
        assert sum((8*t+a)*x*x for a, x in zip(weights, w)) == 16*t*t+20*t+7
        u, v = 8*u + 21*v, 3*u + 8*v
    l = 8*920 + 1
    assert l == (227**2-2)//7
    assert l*(1000*227**2+1629**2+40**2+8**2+3**2-l*l) + 227**2-2 == 0


def local_and_coins():
    coeffs = [501, 503, 505, 507]
    for t in range(8):
        target = (t*t+2) % 8
        assert any(sum((1000*t+a)*x for a, x in zip(coeffs, bits)) % 8 == target
                   for bits in product((0, 1), repeat=4) if any(bits))
    for t in range(3):
        current = [1000*t+a for a in coeffs]
        assert any((sum(a*x*x for a, x in zip(current, w))-t*t-2) % 3 == 0
                   and any(a*x % 3 for a, x in zip(current, w))
                   for w in product(range(3), repeat=4))
    assert 19*pow(3, -1, 8) % 8 == 1 and 7*pow(5, -1, 8) % 8 == 3
    assert 9*pow(2, -1, 7) % 7 == 1
    for l in range(1, 22, 2):
        q = 4*l
        for n in range(2*q*q):
            assert (n >= (q+1)*(n % q)) == any(
                (n-(q+1)*v) % q == 0 for v in range(n//(q+1)+1))
        assert l*l < (q+1)*(l*l % q)


def seeds():
    for degree, seed, b, z in [(2, 7, 1, 3), (3, -5, 1, -2)]:
        shift = seed*b-z**degree
        f = lambda n: n**degree + shift
        modulus = 17
        z1 = z + abs(seed)*modulus*2
        b1 = f(z1)//seed
        assert b1 and b1 % modulus == b % modulus
        for j in range(1, 41):
            zk = z1 + abs(b1)*modulus*j
            lk, rest = divmod(f(zk), b1)
            assert rest == 0 and lk % modulus == seed % modulus and lk*seed > 0


if __name__ == "__main__":
    bench_three()
    vieta_examples()
    local_and_coins()
    seeds()
    print("Curve counts at 7, 19, 43; norm and isogeny; both Vieta slices; "
          "50 Pell witnesses; local, coin, and polynomial-seed checks passed.")
