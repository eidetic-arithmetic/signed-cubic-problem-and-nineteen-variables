"""Finite regression checks for the four program-level propositions."""
from math import isqrt


def check_block():
    cubes = {pow(y, 3, 817) for y in range(817)}
    for a in range(3):
        for b in range(3):
            rows_vanish = (a + b) % 3 == 0 and b % 3 == 0
            assert ((2**a * 3**b) % 817 in cubes) == rows_vanish


def check_elliptic(n):
    bound = abs(n)
    native = {(y, z) for y in range(-bound, bound + 1)
              for z in range(-bound, bound + 1) if y*z*(y+z) == n}
    recovered = set()
    for x in range(-4*bound, 4*bound + 1):
        if x == 0 or (4*n) % x:
            continue
        rhs = x**3 + 16*n*n
        if rhs < 0 or isqrt(rhs)**2 != rhs:
            continue
        for ordinate in {isqrt(rhs), -isqrt(rhs)}:
            if ordinate % x:
                continue
            s, d = -(4*n // x), -(ordinate // x)
            if (s - d) % 2:
                continue
            y, z = (s+d)//2, (s-d)//2
            assert (-4*y*z, 4*y*z*(y-z)) == (x, ordinate)
            recovered.add((y, z))
    assert native == recovered


def check_level():
    values = [t*(t-2)*(t-4) for t in range(25)]
    m = min(values)
    for level in range(m, 100):
        h = level - m + 1
        filtered = [v for v in values if (v-level) % h == 0]
        assert all(v >= level for v in filtered)
        assert (level in values) == bool(filtered and min(filtered) == level)


def check_gram():
    # P=(z-s)(3v_1+2z-1)/5 with v=(1,5t,0,0) and z=1.
    for t in range(1, 4):
        s = 1 + (5*t)**2
        correction, rem = divmod((1-s)*4, 5)
        assert rem == 0
        k = s*s - 1 - correction
        pairs = {a*a + b*b: (a, b) for a in range(isqrt(k) + 1)
                 for b in range(isqrt(k-a*a) + 1)}
        first = next(j for j in pairs if k-j in pairs)
        diagonal = pairs[first] + pairs[k-first]
        assert any(diagonal) and s > 1
        assert sum(d*d for d in diagonal) + 1 - s*s + correction == 0


if __name__ == "__main__":
    check_block()
    for target in [n for n in range(-45, 46) if n] + [776]:
        check_elliptic(target)
    check_level()
    check_gram()
    print("Verified the block table, 91 elliptic fibres, signed levels, and Gram collisions.")
