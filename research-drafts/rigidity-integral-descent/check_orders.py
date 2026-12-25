"""Finite numerical checks of the local weights and curve constructions."""
from itertools import product
from math import prod
from sympy import factorint


def weights():
    for r, a, b in product((1, 2), range(10), range(10)):
        # Six times the numerator for a labels 2 and b labels 3.
        gain = 6*(r-2)+3*a+4*b
        assert (gain <= 0) == (a+b == 0 or (r == 1 and (a+b == 1 or (a, b) == (2, 0))))
    rules = [
        lambda x, y: x % 2 == 0 and y % 3 == 0,
        lambda x, y: x == 0 or y >= 2*x,
        lambda x, y: x != 1 and y not in (1, 2),
    ]
    for accepts, x, y in product(rules, range(6), range(6)):
        e = 1 if accepts(x, y) else 2 if accepts(2*x, 2*y) else 3
        for j in range(1, 21):
            assert e-j <= e*int(not accepts(j*x, j*y))
            if e <= 2 and j % e == 0:
                assert accepts(j*x, j*y)


def orbits():
    # T^2 - 1 = 2h^2, T == 3 mod 10. The two roots meet different
    # entries with different orders. Every odd-prime contact is even.
    t, h = 3, 2
    seen = 0
    for _ in range(30):
        assert t*t - 1 == 2*h*h
        if t % 10 == 3:
            seen += 1
            f, g = (t-1)*(t+1)**2, (t-1)**3*(t+1)
            for m in (f, g):
                assert prod(p for p, j in factorint(m).items() if j % 2) in (1, 2)
        t, h = 3*t+4*h, 2*t+3*h
    assert seen >= 3


if __name__ == "__main__":
    weights()
    orbits()
    print("Order weights, shared zeros and congruence subsequences passed.")
