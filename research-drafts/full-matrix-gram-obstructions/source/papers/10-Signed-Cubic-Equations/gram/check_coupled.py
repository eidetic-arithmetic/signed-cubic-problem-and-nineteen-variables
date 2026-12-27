"""Exact arithmetic checks of the shared-variable construction in coupled.md."""

from itertools import product
from math import isqrt
from random import Random

from check_shadows import evaluate, four_squares
from check_independent import feasible

rng = Random(2712)


def gram(v):
    return [[a*b for a in v] for b in v]


def realize(v, table, z, target):
    g, _ = evaluate(v, table, z, [0]*4)
    if g > target:
        return False
    r = four_squares(target-g)
    assert evaluate(v, table, z, r)[0] == target
    return True


def fixed_group(h, positions):
    # Each position specifies (desired value, output slope, vector shift, height shift).
    level = 1
    for _, slope, a, b in positions:
        if not any(a):
            assert slope > b
            level = max(level, isqrt(b*b//(2*(slope-b)))+1)
    t = 1
    while True:
        v = [h, level*t, 0, 0]
        s = h*h+level*level*t*t
        _, actual_h = evaluate(v, gram(v), s, [0]*4)
        assert actual_h == h
        k = 2*level*level*t**4
        k += (3-k) % 7
        for y, slope, a, b in positions:
            v1 = [x+t*t*r for x, r in zip(v, a, strict=True)]
            z1 = s+t*t*b
            if any(a):
                # epsilon=1/8 works for the sample residuals of check_shadows.
                table = [[(x*t**4+4)//8 for x in row] for row in gram(a)]
            else:
                table = gram(v)
            if not realize(v1, table, z1, y+k*slope):
                break
        else:
            return t
        t *= 2
        assert t <= 256


def test_fixed():
    count = 0
    for h in range(-4, 5):
        for _ in range(10):
            positions = []
            for j in range(6):
                b = rng.randint(-6, 6)
                a = [rng.randint(-2, 2) if j % 2 else 0 for _ in range(4)]
                slope = rng.randint(-3, 3) if any(a) else b+rng.randint(1, 4)
                positions.append((rng.randint(-10, 10), slope, a, b))
            fixed_group(h, positions)
            count += len(positions)
    return count


def test_free():
    count = 0
    for h, slope, target, target_slope in product(range(-2, 3), repeat=4):
        if not slope:
            continue
        k = 1000 + ((-h*pow(slope, -1, 7)-1000) % 7)
        u = -(h+k*slope)//7
        v = [u, 1, 0, 0]
        z = u*u - 1
        y = gram(v)
        assert evaluate(v, y, z, [0]*4)[1] == h+k*slope
        assert realize(v, y, z, target+k*target_slope)
        count += 1
    return count


def test_strict_alternative():
    # Two pure height positions, one free coefficient for each of xi and d.
    count = 0
    for p, q, a, b in product(range(-3, 4), repeat=4):
        positive = feasible([[p, -a], [q, -b]])
        certificate = any(i*p+j*q == 0 and i*a+j*b == 0
                          for i, j in product(range(4), repeat=2) if i+j)
        assert positive != certificate
        count += 1
    return count


if __name__ == "__main__":
    print("Fixed-group scores:", test_fixed())
    print("Moving-group scores:", test_free())
    print("Strict alternatives:", test_strict_alternative())
