"""Check the shared-root identities and both possible degrees, not the height cutoff."""
from fractions import Fraction
from math import gcd, isqrt
from sympy import Poly, QQ, symbols

U, r, j = symbols("U r j")
A = (1-r)*U**2 + (3-r)*U + 56
B = r*U**2 + 9*j*U - 53
assert (A - ((U+1)*(U+2-r*U) + 54)).expand() == 0
assert Poly(A, U).discriminant().expand() == r**2 + 218*r - 215
assert Poly(B, U).discriminant().expand() == 81*j*j + 212*r
assert Poly(r**2 + 218*r - 215, r, domain=QQ).is_irreducible
root = -54
ratio = Fraction(root**2 + 3*root + 56, root*(root+1))
shift = (53 - ratio*root**2)/(9*root)
assert 0 < ratio < 1
for value, degree in [(shift, 3), (0, 4)]:
    a, b = (Poly(f.subs({r: ratio, j: value}), U, domain=QQ) for f in (A, B))
    p = a.lcm(b)
    assert p.degree() == degree and p.is_sqf
    if degree == 3:
        assert a.eval(root) == b.eval(root) == 0

counts = [0, 0]
for x in range(-500, 501):
    if abs(x) < 3:
        continue
    for y in range(abs(x)+1):
        M, rem = divmod(y*y-2, x)
        if rem:
            continue
        u, q = 3*x-1, 3*x+1-9*M
        H = x*x - 3*y*y + M
        if H <= 0:
            continue
        assert 9*H == u*q-53 and 0 < Fraction(q, u) < 1
        for z in range(isqrt(H)-2, isqrt(H)+4):
            error = z*z-H
            if not error:
                continue
            a, b = Fraction(error, u), Fraction(error, q)
            assert a/b == Fraction(q, u)
            for modulus, v in [(u, a), (q, b)]:
                assert v.denominator == abs(modulus)//gcd(modulus, 9*z*z+53)
            loss = a.denominator*b.denominator
            assert abs(a.numerator*b.numerator)*u*q == error**2*loss
            counts[x > 0] += 1
assert min(counts) > 0
print("Both degrees verified. Nonzero errors checked by sign of x:", counts)
