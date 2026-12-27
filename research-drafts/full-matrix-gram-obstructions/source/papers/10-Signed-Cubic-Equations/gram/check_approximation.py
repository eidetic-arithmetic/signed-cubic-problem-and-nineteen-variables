"""Exact finite calculations for the two charts and conductor in approximation.md."""
from fractions import Fraction as F
from random import Random

from check_scale import norm, readings

rng = Random(20261227)


def charts(p, i):
    assert (i*i + 1) % p == 0

    def unit():
        return rng.randrange(1, p)

    def div(x, y):
        return x * pow(y, -1, p) % p

    for _ in range(300):
        y, n, z, w = unit(), unit(), unit(), unit()
        v = [rng.randrange(p) for _ in range(6)]
        u, c, e, d, ui, ci = v
        t = div(norm(v)+(u-n*y)**2+(c-y)**2, y)
        Y = [[rng.randrange(p) for _ in v] for _ in v]
        for a in range(6):
            for b in range(a):
                Y[a][b] = Y[b][a]
        ll = [e, ui-u+Y[0][2], ci-c+Y[1][2], d, ui-2*ci]
        dot = sum(v[a]*Y[a][b]*v[b] for a in range(6) for b in range(6))
        B = (div(1+2*dot, y) - y*y - t*t - sum(map(norm, Y)) - norm(ll)) % p
        wp = rng.randrange(p)
        zp = div(B-w*wp, z)
        assert div(B-z*zp, w) == wp
        r = [div(z+zp, 2), div(z-zp, 2*i), div(w+wp, 2), div(w-wp, 2*i)]
        f, h = readings(v, y, t, Y, r, n)
        assert f % p == 1 and h % p == 0
        # Prime boundary z=0, with w still a unit.
        wp = div(B, w)
        r = [div(zp, 2), div(-zp, 2*i), div(w+wp, 2), div(w-wp, 2*i)]
        f, h = readings(v, y, t, Y, r, n)
        assert f % p == 1 and h % p == 0
        # Prime boundary y=0 with nonzero isotropic v.
        v = [0, 0, 1, i, 0, 0]
        Y[2][2] = (Y[3][3] - 2*i*Y[2][3] - div(1, 2)) % p
        f, h = readings(v, 0, t, Y, r, n)
        assert f % p == 1 and h % p == 0


for prime, root in [(5, 2), (13, 5), (17, 4), (41, 9), (101, 10)]:
    charts(prime, root)
print("1,500 overlap points and 3,000 boundary points in five finite fields")


def mul(x, y):
    a, b = x
    c, d = y
    return a*c + 2*b*d, a*d + b*c


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def scale(a, x):
    return a*x[0], a*x[1]


def power(x, m):
    y = (1, 0)
    for _ in range(m):
        y = mul(y, x)
    return y


# K=Q(sqrt(2)), pi=3+sqrt(2), beta=2/pi, R=Z[beta].
# 2 sqrt(2)=6-7 beta, so 2 O_K is contained in R.
pi, bar = (3, 1), (3, -1)
inv = scale(F(1, 7), bar)
beta = scale(2, inv)
assert mul(pi, inv) == (1, 0)
assert add((6, 0), scale(-7, beta)) == (0, 2)
for m in range(1, 17):
    t = pow(2**m, -1, 7**m)
    u = (1 - t*2**m) // (7**m)
    assert t*2**m + u*7**m == 1
    for _ in range(50):
        a = rng.randint(-300, 300), rng.randint(-300, 300)
        x = mul(a, power(inv, m))
        part1 = mul(scale(2*t, a), power(beta, m))
        part2 = scale(2*u, mul(a, power(bar, m)))
        assert add(part1, part2) == scale(2, x)
print("800 conductor decompositions in the one-place localization of Q(sqrt(2))")
