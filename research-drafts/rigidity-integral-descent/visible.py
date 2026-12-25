"""The conductor-budget search of Section 48. Python 3 and SymPy."""
from fractions import Fraction
from math import isqrt, lcm
from sympy import divisors, factorint, integer_nthroot, sqrt_mod
from sympy.polys.galoistools import gf_csolve


def residual(surface, x, y, z):
    if surface == 3:
        return y*z*(y+z) - (6*x**3 + x*x + 1)
    return (3*x-1)*y*y + x*z*z - x**3 + 2


def exposure(t):
    """First conductor for the prime power t, including its own place."""
    n = 2
    while (t-1) % n == 0:
        n += 1
    return n


def profile(row):
    events = {}
    if 0 in row:
        raise ValueError("unit comparisons require nonzero entries")
    for a in row:
        for p, e in factorint(abs(a)).items():
            t = int(p)**int(e)
            k = exposure(t)
            events[k] = events.get(k, 1)*t
    return events


def admissible(row, C, start=1):
    cost = A = 1
    events = profile(row)
    for n in range(1, max([start, *events])+1):
        cost *= events.get(n, 1)
        if n >= start and cost**2 > C**2*A**3:
            return False
        A = lcm(A, n)
    return True


def jump_values(A, H):
    """Positive candidates including all multiples of 1+kA in range."""
    for k in range(1, (H-1)//A + 1):
        t = 1 + k*A
        yield from range(t, H+1, t)


def signed(a):
    yield a
    if a:
        yield -a


def roots(n):
    if n >= 0 and isqrt(n)**2 == n:
        yield from signed(isqrt(n))


def last_rows(surface, index, a, H):
    """Rows with the given signed entry. H bounds the other entries."""
    if surface == 3:
        if index == 0:
            x = a
            P = 6*x**3 + x*x + 1
            for d in divisors(abs(P)):
                for y in signed(int(d)):
                    for t in roots(y*y + 4*(P//y)):
                        if (t-y) % 2 == 0:
                            yield x, y, (t-y)//2
        else:
            m = abs(a)
            if m <= 64:
                residues = [i for i in range(m) if (6*i**3+i*i+1) % m == 0]
            else:
                residues = gf_csolve([6, 1, 0, 1], m)
            for r in residues:
                for x in range(-H+(int(r)+H) % m, H+1, m):
                    P = 6*x**3 + x*x + 1
                    for t in roots(a*a + 4*(P//a)):
                        if (t-a) % 2 == 0:
                            b = (t-a)//2
                            yield (x, a, b) if index == 1 else (x, b, a)
    elif index == 0:
        x = a
        m = abs(x)
        for r in sqrt_mod(2, m, all_roots=True):
            for y in range(-2*m + int(r), 2*m+1, m):
                yield from ((x, y, z) for z in roots(x*x - 3*y*y + (y*y-2)//x))
    elif index == 1:
        y = a
        for d in divisors(abs(y*y-2)):
            for x in signed(int(d)):
                yield from ((x, y, z) for z in roots(x*x - 3*y*y + (y*y-2)//x))
    else:
        z = a
        for d in divisors(53 + 9*z*z):
            for h in signed(int(d)):
                if (h+1) % 3 == 0:
                    x = (h+1)//3
                    P = x**3 - 2 - x*z*z
                    if P % h == 0:
                        yield from ((x, y, z) for y in roots(P//h))


def windows(surface, C, start):
    A = 1
    for n in range(1, start):
        A = lcm(A, n)
    n = start
    while True:
        W = isqrt(int(C**2 * A**3))
        H = int(integer_nthroot(16*W**3, 5)[0]) if surface == 3 else isqrt(4*W)
        if n > start and A >= (256*C**6 if surface == 3 else 16*C**2):
            return
        if n == start or lcm(n, A) > A:
            # Include last jumps before start by allowing every value.
            yield n, A, W, H
        A = lcm(A, n)
        n += 1


def solve(surface, budget, start=1):
    C = Fraction(budget)
    if surface not in (3, 4) or C < 1 or not isinstance(start, int) or start < 1:
        raise ValueError("use surface 3 or 4, C >= 1, positive integer start")
    answers = set()
    for n, A, W, H in windows(surface, C, start):
        for i in range(3):
            limit = int(integer_nthroot(W**2, 5)[0]) if (surface, i) == (3, 0) else H
            values = range(1, limit+1) if n == start else jump_values(A, limit)
            for v in set(values):
                for a in signed(v):
                    for row in last_rows(surface, i, a, H):
                        if 0 in row or max(map(abs, row)) > H:
                            continue
                        x, y, z = row
                        assert residual(surface, x, y, z) == 0
                        if abs(x*y*z) <= W and admissible(row, C, start):
                            answers.add(row)
    return sorted(answers)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("surface", type=int, choices=(3, 4))
    parser.add_argument("budget", help="positive rational C at least one")
    parser.add_argument("--start", type=int, default=1)
    args = parser.parse_args()
    print(solve(args.surface, args.budget, args.start))
