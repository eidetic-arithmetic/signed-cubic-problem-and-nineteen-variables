"""Integral local parameters on a smooth cubic level, truncated by total degree."""
from math import gcd
from itertools import product


def dot(v, w):
    return sum(x*y for x, y in zip(v, w))


def add(v, w, t=1):
    return tuple(x+t*y for x, y in zip(v, w))


def cross(v, w):
    x, y, z = v
    a, b, c = w
    return y*c-z*b, z*a-x*c, x*b-y*a


def nearest(num, den):
    return (2*num+den)//(2*den)


def bezout(a, b):
    x, y, u, v = 1, 0, 0, 1
    while b:
        q, r = divmod(a, b)
        a, b, x, y, u, v = b, r, u, v, x-q*u, y-q*v
    return (a, x, y) if a >= 0 else (-a, -x, -y)


def basis(n):
    """Return a reduced basis of the kernel of primitive n and one section."""
    a, b, c = n
    d, x, y = bezout(a, b)
    if not d:
        return (1, 0, 0), (0, c, 0), (0, 0, c)
    _, u, v = bezout(d, c)
    e = (x*u, y*u, v)
    r, s = (b//d, -a//d, 0), (-x*c, -y*c, d)
    while True:
        if dot(s, s) < dot(r, r):
            r, s = s, r
        j = nearest(dot(r, s), dot(r, r))
        if not j:
            return r, s, e
        s = add(s, r, -j)


def minimum(n):
    """Exact shortest nonzero infinity norm for primitive normal n."""
    r, s, _ = basis(n)
    # If ||v||_inf <= ||r||_inf, then |v| <= sqrt(3)|r|.
    # Row spacing >= sqrt(3)|r|/2, hence |j| <= 2 and |i| <= 3.
    return min(max(map(abs, add(tuple(i*x for x in r), s, j)))
               for i, j in product(range(-3, 4), range(-2, 3)) if i or j)


def correction(n, data, k):
    r, s, e = data
    w = tuple(k*x for x in e)
    det = dot(n, cross(r, s))
    sign = 1 if det > 0 else -1
    i = nearest(sign*dot(n, cross(w, s)), abs(det))
    j = nearest(sign*dot(n, cross(r, w)), abs(det))
    return add(add(w, r, -i), s, -j)


def gradient(surface, p):
    x, y, z = p
    if surface == 3:
        return -18*x*x-2*x, z*(2*y+z), y*(y+2*z)
    if surface == 4:
        return 3*y*y+z*z-3*x*x, 2*(3*x-1)*y, 2*x*z
    raise ValueError("surface must be 3 or 4")


def nonlinear(surface, p, u, v):
    """Ordered quadratic coefficient for the displacement."""
    x, y, z = p
    a, b, c = u
    d, e, f = v
    if surface == 3:
        return (-18*x-1)*a*d+z*b*e+2*(y+z)*b*f+y*c*f
    return -3*x*a*d+6*y*a*e+2*z*a*f+(3*x-1)*b*e+x*c*f


def cubic(surface, u, v, w):
    a, b, c = u
    d, e, f = v
    h, i, j = w
    if surface == 3:
        return b*f*(i+j)-6*a*d*h
    return a*(3*e*i+f*j-d*h)


def chart(surface, p, degree):
    """Coefficients of Phi with F(Phi) = F(p) mod (s,t)^(degree+1)."""
    if degree < 1:
        raise ValueError("positive order required")
    row = gradient(surface, p)
    g = gcd(*row)
    if not g:
        raise ValueError("critical point")
    n = tuple(a//g for a in row)
    data = basis(n)
    out = {(1, 0): tuple(g*a for a in data[0]),
           (0, 1): tuple(g*a for a in data[1])}
    for m in range(2, degree+1):
        for i in range(m+1):
            j = m-i
            total = 0
            for (a, b), u in out.items():
                if a > i or b > j:
                    continue
                v = out.get((i-a, j-b))
                if v is not None:
                    total += nonlinear(surface, p, u, v)
                for (d, e), v in out.items():
                    w = out.get((i-a-d, j-b-e))
                    if w is not None:
                        total += cubic(surface, u, v, w)
            k, rem = divmod(-total, g*g)
            assert rem == 0
            out[i, j] = tuple(g*x for x in correction(n, data, k))
    return {(0, 0): p, **out}


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("surface", type=int, choices=[3, 4])
    ap.add_argument("point", type=int, nargs=3)
    ap.add_argument("order", type=int)
    args = ap.parse_args()
    print(chart(args.surface, tuple(args.point), args.order))
