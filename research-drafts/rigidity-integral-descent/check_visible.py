"""Independent finite checks for Section 48. Run with Python 3 and SymPy."""
from itertools import product
from math import lcm, prod
from visible import (admissible, exposure, factorint, gf_csolve, jump_values,
                     profile, residual, solve, windows)


def check_compatibility(row):
    events = profile(row)
    N = max([1, *events])
    exposed = [1 if a > 0 else -1 for a in row]
    for n in range(1, N+1):
        for i, a in enumerate(row):
            parts = [int(p)**int(e) for p, e in factorint(abs(a)).items()]
            for t in parts:
                if exposure(t) == n:
                    exposed[i] *= t
            assert (exposed[i]-a) % n == 0
        assert abs(prod(exposed)) == prod(t for k, t in events.items() if k <= n)
    assert tuple(exposed) == row
    for start, C in [(1, 2), (3, 10), (7, 1000)]:
        ok = True
        for n in range(start, max(N, start)+1):
            A = lcm(*range(1, n))
            shown = 1
            for a in row:
                for p, e in factorint(abs(a)).items():
                    t = p**e
                    if p <= n or any((t-1) % k for k in range(2, n+1)):
                        shown *= t
            if shown*shown > C*C*A**3:
                ok = False
        assert admissible(row, C, start) == ok


if __name__ == "__main__":
    for n in range(2, 13):
        A = lcm(*range(1, n))
        values = set(jump_values(A, 3000))
        for a in range(1, 3001):
            if any(exposure(p**e) == n for p, e in factorint(a).items()):
                assert a in values
    for m in range(65, 1601):
        assert set(gf_csolve([6, 1, 0, 1], m)) == {
            x for x in range(m) if (6*x**3 + x*x + 1) % m == 0}
    for k in range(1, 201):
        check_compatibility((k, -k**2-1, k**3+2))
    check_compatibility((65537, -257, 2**10))
    for surface in [3, 4]:
        for C, start in [(1, 1), (1, 3)]:
            H = max(w[-1] for w in windows(surface, C, start))
            print("checking box", surface, C, start, H)
            assert H <= 100
            rows = [r for r in product(range(-H, H+1), repeat=3)
                    if 0 not in r and residual(surface, *r) == 0
                    and admissible(r, C, start)]
            assert solve(surface, C, start) == rows
    print("Exposure, lifts, budgets, and small boxes passed.")
