"""Exact arithmetic checks for path-frequencies.md. Standard library only."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations, product


def local_factors():
    count = 0
    for p in (7, 13, 19, 31, 37, 43, 61):
        for j in range(-24, 25):
            z = F(j, 24)
            a = (z-1)/(p-z)
            assert a == (1 - F(1, p)) * z / (p-z) - F(1, p)
            ratio = (1+3*a)/((1+2*a)*(1+a))
            assert ratio == 1 - 2*a*a/((1+2*a)*(1+a))
            assert abs(ratio-1) <= F(8, (p-4)*(p-2))
            if z == 0:
                assert ratio == F(p*(p-3), (p-2)*(p-1))
            count += 1
    return count


def chebyshev(n, x):
    a, b = F(1), x
    for _ in range(n):
        a, b = b, 2*x*b - a
    return a


def packet():
    count = 0
    for n, a in product((4, 9, 12, 19), (F(1, 2), F(1, 5), F(1, 40))):
        r = 16*n/a
        poly = lambda x: chebyshev(n, 1 + 2*(1-x)/(r-1))
        assert poly(0) > 1
        for j in range(81):
            assert abs(poly(1 + (r-1)*j/80)) <= 1
            x = r*(1+F(j, 8))
            assert abs(poly(x)) * (n/(a*x))**(2*n) <= (r/(32*x))**n
            count += 1
    return count


# A pair of rational coordinates. Test multiplicative functions use fourth roots of unity.
Z = (F(0), F(0))
ONE = (F(1), F(0))
ROOTS = (ONE, (F(0), F(1)), (F(-1), F(0)), (F(0), F(-1)))


def add(z, w):
    return z[0]+w[0], z[1]+w[1]


def scale(z, a):
    return z[0]*a, z[1]*a


def conj(z):
    return z[0], -z[1]


def times(z, w):
    return z[0]*w[0] - z[1]*w[1], z[1]*w[0] + z[0]*w[1]


def mean(values):
    n, total = 0, Z
    for value in values:
        total = add(total, value)
        n += 1
    return scale(total, F(1, n))


def phase(n):
    k = 0
    for p in (7, 13, 19, 31):
        while n % p == 0:
            k += 1
            n //= p
    return ROOTS[k % 4]


def integer(i, t):
    return (t - i)//(3-i)


def kernel(rows, i, a_step):
    fibers = defaultdict(dict)
    for t in rows:
        n = integer(i, t)
        labels = [g for g in range(7, 577) if n % g == 0]
        for g in labels:
            fibers[n//g][t] = g, F(1, len(labels))
    gph = {t: defaultdict(lambda: Z) for t in rows}
    v = {t: phase(integer(i, t)) for t in rows}
    if a_step:
        v = {t: conj(v[t]) for t in rows}
    rotated = 0
    for f in fibers.values():
        total = sum(w for g, w in f.values())
        for t, u in product(f, repeat=2):
            g, p = f[t]
            new, q = f[u]
            w = times(phase(g), conj(phase(new)))
            if a_step:
                w = conj(w)
            assert w == times(v[t], conj(v[u]))
            rotated += int(w[1] != 0)
            gph[t][u] = add(gph[t][u], scale(w, p*q/total))
    assert rotated
    assert any(not row for row in gph.values())
    for t in rows:
        if not gph[t]:
            v[t] = Z
        for u, w in gph[t].items():
            assert w == conj(gph[u][t])
    assert apply(gph, v) == v
    return gph, v, rotated


def apply(gph, v):
    out = {}
    for t, row in gph.items():
        z = Z
        for u, w in row.items():
            z = add(z, times(w, v[u]))
        out[t] = z
    return out


def spectral():
    rows = [108*i+3 for i in range(241, 481)]
    rotations = tests = 0
    for a, b, c in permutations(range(3)):
        ka, va, n1 = kernel(rows, a, True)
        kb, vb, n2 = kernel(rows, b, False)
        rotations += n1 + n2
        fc = {t: phase(integer(c, t)) for t in rows}
        m = mean(fc.values())
        for z in (ONE, ROOTS[1]):
            h = {t: scale(add(fc[t], scale(times(z, m), -1)), F(1, 2))
                 for t in rows}
            p = mean(times(conj(va[t]), times(h[t], vb[t])) for t in rows)
            v = va
            for r in range(1, 5):
                v = apply(kb, {t: times(conj(h[t]), v[t]) for t in rows})
                v = {t: times(h[t], v[t]) for t in rows}
                moment = mean(times(conj(va[t]), v[t]) for t in rows)
                assert moment[1] == 0
                assert moment[0] >= (p[0]**2+p[1]**2)**r
                tests += 1
                v = apply(ka, v)
    return rotations, tests


if __name__ == "__main__":
    print(local_factors(), "local corrections")
    print(packet(), "Chebyshev and tail inequalities")
    rot, tests = spectral()
    print(rot, "nonreal rotations and", tests, "spectral inequalities")
