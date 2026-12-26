"""Finite checks of products.md and of slot interpolation in tensors.md.

Only standard Python. The all-length and arbitrary-rank arguments are on paper.
"""
from fractions import Fraction
from math import prod

from check_fixed import P


def check_product(m):
    ps = P[:m-1]
    d = [ps[0], *(p*q for p, q in zip(ps, ps[1:])), 2*ps[-1]]
    D = prod(ps)
    full = (1 << m) - 1
    # On the chain put u_i=x*y_i. Expand Z^2=prod(u_i-d_i)
    # by subsets and compare to the independent-output cubic.
    expansion = {}
    for mask in range(1 << m):
        c = prod(-a for i, a in enumerate(d) if not mask >> i & 1)
        expansion[mask] = c
    assert expansion.pop(0) == 2*D*D
    for i in range(m):
        first = min(i, m//2)
        assert 2*first <= m and 1+2*(i-first) <= m-1
        for u in range(1 << first):
            for v in range(1 << (i-first)):
                mask = u | (v << first)
                c = prod(-a for j, a in enumerate(d[:i]) if not mask >> j & 1)
                c *= prod(-a for a in d[i+1:])
                assert expansion.pop(mask | (1 << i)) == c
    assert not expansion
    # Independent square classes and the action of multiplying by sqrt(2).
    classes = set()
    for mask in range(1 << m):
        bits = tuple((mask >> i ^ mask >> (i+1)) & 1 for i in range(m-1))
        bits += (mask >> (m-1),)
        assert bits not in classes
        classes.add(bits)
        c = prod(-a for i, a in enumerate(d) if mask >> i & 1)
        r = prod(-a for i, a in enumerate(d) if (full ^ mask) >> i & 1)
        assert c*r == 2*D*D
        assert mask.bit_count()+(mask ^ full).bit_count() == m
    return len(classes)

def derivative(n, d, x, z):
    # Derivative of z^(n mod 2) ((z^2+d)/x)^floor(n/2).
    b, e = divmod(n, 2)
    y = Fraction(z*z+d, x)
    return e*y**b + (Fraction(2*b*z, x)*z**e*y**(b-1) if b else 0)


def check_slots(D):
    # Interpolate the derivative first in c, then in distinct slot types.
    rows = 0
    for x in (-3, 1, 7):
        for z, d in enumerate(P[:6], 1):
            slots = 2*D
            matrix = []
            for c in range(1, slots+1):
                row = [derivative(n, d, x, c*z) for n in range(1, slots+1)]
                matrix.append(row)
            # Determinant agrees with triangular slot change times Vandermonde.
            det = Fraction(1)
            for i in range(slots):
                row = matrix[i]
                pivot = row[i]
                assert pivot
                det *= pivot
                for j in range(i+1, slots):
                    r = matrix[j]
                    a = r[i]/pivot
                    for k in range(i, slots):
                        r[k] -= row[k]*a
            lead = prod(Fraction(n*z**(n-1), x**(n//2)) for n in range(1, slots+1))
            vandermonde = prod(j-i for i in range(slots) for j in range(i+1, slots))
            assert det == lead*vandermonde
            rows += 1
    return rows


if __name__ == "__main__":
    print("Sign supports and telescoping terms", sum(check_product(m) for m in range(2, 15, 2)))
    print("Exact derivative interpolation matrices", sum(check_slots(d) for d in range(1, 9)))
