"""Finite algebra in cubic-selections.md and selection-heights.md, 26 December."""
from itertools import combinations
from fractions import Fraction as Q
import sympy as S


def check_conic():
    x, a = S.symbols("x a")
    entries = (1, x, x - 1, x - a)
    cols = [S.Poly((f*g)**3, x) for f, g in combinations(entries, 2)]
    det = S.Matrix([[f.nth(j) for f in cols] for j in range(1, 7)]).det()
    assert S.expand(det - 162*a**2*(a - 1)**2) == 0


def check_sections():
    x, r, s, p, q = S.symbols("x r s p q")
    i, j = (r*p, s*q), (s*p, r*q)
    def total(a, b):
        return a**3 + 2*b**3
    def difference(a, b):
        return a**3 - 2*b**3
    assert S.expand(total(*i)-total(*j)-(r**3-s**3)*(p**3-2*q**3)) == 0
    for k in (-1, 1):
        assert S.expand(difference(*i)+k*difference(*j) -
                        (r**3+k*s**3)*(p**3-k*2*q**3)) == 0
    f = x**3 - 6*r*s*x + 2*total(r, s)
    assert S.expand(S.discriminant(f, x) + 108*difference(r, s)**2) == 0


def check_bounds():
    # For degrees up to 30 include all triples of local orders and total
    # node weight satisfying the numerical bounds used for (5).
    counts = [0, 0]
    for d in range(3, 31):
        for nu in range(0, 3*d//2+1, 3):
            if nu > 3*(d-3) or (d, nu) in ((5, 6), (6, 9), (8, 12)):
                continue
            C = 2*d - nu
            assert C >= 5
            for w in range(1, d):
                for delta in range(min(nu//3, w, (d-1)//3)+1):
                    for a in (1, 2):
                        if a == 1 and delta:
                            continue
                        orbit = 3 if delta else a
                        if 3*d - 2*nu < orbit*(w-delta):
                            continue
                        counts[a-1] += 1
                        for b in (0, a):
                            D = 3*(C-2) - 2*(w-1)*b
                            assert D > 3*(2-b)
                            assert 3*C-2*w*b >= 3*(2-b)+6-2*b
    return counts


def check_contact():
    # Check break points of the real gain and the two-root valuation test.
    for m in range(1, 81):
        for delta in range(m//2 + 1):
            w = m - delta
            for r in map(Q, (0, 1, delta, w, m, m+1)):
                gain = min(w-1, max(0, r-1))
                assert max(w-r, 0)+3*gain >= w-1
                if r < w:
                    assert r + min(r, delta) < m


if __name__ == "__main__":
    check_conic()
    check_sections()
    check_contact()
    print("conic, sections, contacts and real bounds pass", check_bounds())
