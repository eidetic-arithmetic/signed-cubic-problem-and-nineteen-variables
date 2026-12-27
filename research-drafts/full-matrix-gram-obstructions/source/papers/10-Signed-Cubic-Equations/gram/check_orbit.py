"""Exact checks for orbit.md. Standard library only."""

from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial
from random import Random

rng = Random(27122026)


def labels(n):
    for i in range(n):
        yield tuple(int(j == i) for j in range(n))
    for i, j in combinations(range(n), 2):
        for sign in (1, -1):
            yield tuple(int(r == i) + sign * int(r == j) for r in range(n))
    for row in combinations(range(n), 3):
        yield tuple(int(r in row) for r in range(n))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


class State:
    # Unbarred indices are positive, barred indices are negative.
    def __init__(self, blocks):
        self.indices = range(-3 * blocks, 3 * blocks + 1)
        self.triples = [(3*j + 1, 3*j + 2, 3*j + 3) for j in range(blocks)]
        self.x = dict.fromkeys(self.indices, 0)
        self.y = dict.fromkeys(self.indices, 0)

    def d(self, i):
        return self.x[i] - self.y[i]

    def s(self, i):
        return self.x[i] + self.y[i]

    def score(self):
        d = self.d
        return (sum(d(i)**2 + self.s(i) for i in self.indices)
                + 2*d(0)*sum(d(i) for i in self.indices if i)
                + 2*sum(d(i)*d(-i) for i in self.indices if i > 0)
                + 2*sum(d(a)*d(b)*d(c) for a, b, c in self.triples))

    def derivative(self, i):
        d = self.d
        if not i:
            return sum(d(j) for j in self.indices if j)
        r = d(0) + d(-i)
        if i > 0:
            j, k = (v for v in self.triples[(i-1)//3] if v != i)
            r += d(j)*d(k)
        return r

    def first(self, i):
        self.x[i] = -self.x[i] + 2*self.y[i] - 1 - 2*self.derivative(i)

    def second(self, i):
        self.y[i] = -self.y[i] + 2*self.x[i] - 1 + 2*self.derivative(i)

    def shift(self, i, h):
        target = self.d(i) + h
        if h % 2:
            self.first(i)
        half = (target - self.d(i)) // 2
        for _ in range(abs(half)):
            if half > 0:
                self.first(i)
                self.second(i)
            else:
                self.second(i)
                self.first(i)
        assert self.d(i) == target

    def loop(self, i):
        for j, h in [(0, 1), (i, 1), (0, -1), (i, -1)]:
            self.shift(j, h)


def check_loops():
    p = State(2)
    count = 0
    for _ in range(24):
        for i in p.indices:
            p.x[i], p.y[i] = rng.randint(-3, 3), rng.randint(-3, 3)
        score = p.score()
        for i in p.indices:
            if i:
                before = {j: (p.d(j), p.s(j)) for j in p.indices}
                p.loop(i)
                assert p.score() == score
                for j, (d, s) in before.items():
                    assert p.d(j) == d
                    assert p.s(j) == s + 2*int(j == 0) - 2*int(j == i)
                count += 1
    return count


def check_words(n):
    forms = list(labels(n))
    assert len(forms) == len(set(forms)) == comb(n+2, 3)
    count = 0
    for _ in range(8):
        p = State(len(forms))
        t = [rng.randint(-4, 4) for _ in range(n)]
        order = list(range(n))
        rng.shuffle(order)
        for i in order:
            for triple, row in zip(p.triples, forms, strict=True):
                steps = row[i]*t[i]
                for _ in range(abs(steps)):
                    for j in (triple if steps > 0 else triple[::-1]):
                        p.shift(j, 2 if steps > 0 else -2)
        assert p.score() == 0
        for (a, b, c), row in zip(p.triples, forms, strict=True):
            k = dot(row, t)
            assert p.d(a) == p.d(b) == p.d(c) == 2*k
            assert p.s(a)-p.s(c) == 16*k*k
            assert p.s(a)+p.s(b)+p.s(c) == -12*k*k-16*k**3
            count += 1
    return count


def check_span(n):
    # A full rank minor over F_101 certifies full rank over Q.
    dimensions = []
    for degree in (1, 2, 3):
        monomials = list(combinations_with_replacement(range(n), degree))
        pivots = {}
        for form in labels(n):
            row = []
            for mon in monomials:
                a = factorial(degree)
                for i in set(mon):
                    a //= factorial(mon.count(i))
                for i in mon:
                    a *= form[i]
                row.append(a % 101)
            for i in range(len(row)):
                if not row[i]:
                    continue
                if i not in pivots:
                    scale = pow(row[i], -1, 101)
                    pivots[i] = [scale*a % 101 for a in row]
                    break
                row = [(a-row[i]*b) % 101 for a, b in zip(row, pivots[i], strict=True)]
        assert len(pivots) == len(monomials)
        dimensions.append(len(pivots))
    return dimensions


def check_graphs(n):
    pairs = list(combinations_with_replacement(range(n+1), 2))
    for _ in range(64):
        p = State(comb(n+2, 3))
        t = [1] + [rng.randint(-4, 4) for _ in range(n)]
        f = 0
        for (i, j), triple in zip(pairs, p.triples):
            val = dot(t, [rng.randint(-5, 5) for _ in t])
            f += t[i]*t[j]*val
            for k, d in zip(triple, [t[i], t[j], val], strict=True):
                p.x[k], p.x[-k] = d, -d
        assert p.score() == 2*f
    return 64


def check_guard():
    count = 0
    # The sample list is q(v)=u-b^2 with v=(u,b).
    targets = {2**(n+1) for n in range(10)}
    for u, b, y11, y12, y22, z in product(range(-2, 3), repeat=6):
        s = u*u + b*b
        g = (y11*y11 + 2*y12*y12 + y22*y22
             - 2*(u*u*y11 + 2*u*b*y12 + b*b*y22) + z*z + (u-y22)**2)
        assert g == ((y11-u*u)**2+2*(y12-u*b)**2+(y22-b*b)**2
                     + z*z - s*s + (u-y22)**2)
        for m in (4, 12, 384):
            h = 2*u*(1-m*(s-z))
            assert (g == 0 and h in targets) == (
                2*u in targets and u == b*b and z == s
                and (y11, y12, y22) == (u*u, u*b, b*b))
            count += 1
    return count


if __name__ == "__main__":
    print("Rectangle transfers:", check_loops())
    print("Synchronized triples:", check_words(8))
    print("Ranks by degree:", check_span(8))
    print("Eight-space restrictions:", check_graphs(8))
    print("Two-cubic tests:", check_guard())
