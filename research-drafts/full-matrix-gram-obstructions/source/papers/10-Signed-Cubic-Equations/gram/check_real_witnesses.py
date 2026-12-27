"""Exact finite examples for real-witnesses.md in Z[sqrt(3)]."""

from dataclasses import dataclass
from fractions import Fraction
from itertools import product
from math import lcm


@dataclass(frozen=True)
class Quad:
    a: int
    b: int = 0

    def __add__(self, other):
        return Quad(self.a + other.a, self.b + other.b)

    def __sub__(self, other):
        return Quad(self.a - other.a, self.b - other.b)

    def __mul__(self, other):
        return Quad(self.a*other.a + 3*self.b*other.b,
                    self.a*other.b + self.b*other.a)

    def conj(self):
        return Quad(self.a, -self.b)

    def norm(self):
        return self.a**2 - 3*self.b**2

    def nonnegative(self):
        return self.a >= 0 and self.norm() >= 0

    def nearest(self, denominator):
        v = self * denominator.conj()
        n = denominator.norm()
        return Quad(round(Fraction(v.a, n)), round(Fraction(v.b, n)))

    def exact(self, denominator):
        q = self.nearest(denominator)
        assert q * denominator == self
        return q


ZERO, ONE, ROOT, UNIT = Quad(0), Quad(1), Quad(0, 1), Quad(2, 1)


def balance(s):
    """Choose u so s u^2 is in the cone spanned by 2 +/- sqrt(3)."""
    assert s.nonnegative() and s != ZERO
    u = ONE
    while s.a < 2*abs(s.b):
        w = UNIT if s.b < 0 else UNIT.conj()
        s, u = s*w*w, u*w
    assert u.norm() == 1
    return u


def cone_examples():
    count = 0
    for a, b in product(range(1, 81), range(-50, 51)):
        s = Quad(a, b)
        if not s.nonnegative():
            continue
        u = balance(s)
        t = s*u*u
        g = UNIT if t.b > 0 else UNIT.conj()
        assert t.a >= 2*abs(t.b)
        assert s == (Quad(t.a - 2*abs(t.b)) + Quad(abs(t.b))*g)*u.conj()*u.conj()
        count += 1
    return count


def compare(s, t):
    """Check the exact norm hypothesis and an explicit unit in (2)."""
    assert 0 < s.norm() <= t.norm()
    u = balance(s*t.conj())
    assert (Quad(4)*t - u*u*s).nonnegative()


def coordinates(a, b):
    """Primitive coordinates and bounded Bezout witnesses in (3)."""
    p, q, r, s, u, v = a, b, ONE, ZERO, ZERO, ONE
    while q != ZERO:
        w = p.nearest(q)
        p, q, r, s, u, v = q, p-w*q, u, v, r-w*u, s-w*v
        assert abs(q.norm()) < abs(p.norm())
    x, y = a.exact(p), b.exact(p)
    w = balance(x*x + y*y)
    x, y, r, s = x*w, y*w, r*w.conj(), s*w.conj()
    h = x*x + y*y
    z = (y*r - x*s).nearest(h)
    r, s = r-y*z, s+x*z
    assert b*x == a*y and x*r + y*s == ONE
    assert (Quad(4)*h - ONE).nonnegative()
    assert (Quad(18)*h - r*r - s*s).nonnegative()
    return h


def elliptic_points(limit):
    a, b = Fraction(25, 4), Fraction(75, 8)
    x, y = a, b
    points = {}
    for j in range(1, limit+1):
        assert y*y == x**3 - 25*x
        w = y*x.denominator**2
        assert w.denominator == 1
        h = coordinates(Quad(x.numerator), Quad(x.denominator))
        points[j] = x, y, h
        slope = (3*x*x-25)/(2*y) if j == 1 else (y-b)/(x-a)
        z = slope*slope - x - a
        x, y = z, slope*(x-z) - y
    return points


def shifted_height(x, y, sign):
    # T2 and T1 are independent since conjugation negates only T2.
    u, v = Fraction(25, 3), Fraction(sign*100, 9)
    assert 3*v*v == u**3 - 25*u
    a = (y*y + 3*v*v)/(x-u)**2 - x - u
    b = -2*y*v/(x-u)**2
    c = lcm(a.denominator, b.denominator)
    return coordinates(Quad(int(a*c), int(b*c)), Quad(c))


def index_examples():
    points = elliptic_points(25)
    a, count = ONE, 0
    for j in range(1, 25):
        a = a*UNIT
        if j < 6:
            continue
        s = ONE + a*a
        x, y, h = points[j]
        compare(h*s, points[j+1][2])
        upper = h
        for _ in range(8):
            upper = upper*s
        for sign in (-1, 1):
            compare(points[j+sign][2], upper)
            compare(shifted_height(x, y, sign), upper)
        d = a*a - ONE
        f, g = ONE, ZERO
        for _ in range(j):
            f, g = a*f + d*g, f + a*g
        assert f*f - d*g*g == ONE
        b = ONE + g*g
        compare(b, h*h*h*h*h*h*h*h)
        compare(h, b*b*b*b*b*b*b*b)
        compare(Quad((1+j*j)**2), s)
        for sign in (-1, 1):
            (Quad(sign*j) - Quad(sign)*g).exact(a - ONE)
            count += 1
        if j >= 12:
            # The norm argument excludes every x passing the relaxed
            # comparison (C0 = 4) at this signed index.
            assert 4**2*s.norm()*(1+j*j)**4 < (a-ONE).norm()**4
    return count


def recombinations():
    values = [Quad(a, b) for a, b in product(range(-3, 4), repeat=2)]
    images = {(x+ROOT*y, x-ROOT*y) for x, y in product(values, repeat=2)}
    assert len(images) == len(values)**2
    return len(images)


if __name__ == "__main__":
    print(f"{cone_examples()} positive elements, {index_examples()} signed indices, "
          f"{recombinations()} conjugate recombinations")
