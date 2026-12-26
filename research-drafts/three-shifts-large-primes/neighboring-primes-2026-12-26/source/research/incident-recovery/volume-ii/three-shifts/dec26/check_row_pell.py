"""Exact checks of the determinant, zero entries and Pell reduction in row-pell.md."""

from collections import Counter
from itertools import combinations, product
from math import gcd, isqrt


def divisors(n):
    return [a for a in range(1, n+1) if n % a == 0]


def matrices(n):
    return [(d, e, (n+1)//e, (n-1)//d)
            for d, e in product(divisors(n-1), divisors(n+1))]


totals = Counter()
for b, f in combinations((5, 7, 9, 11), 2):
    for m in range(1, 36):
        X, N = 2*b*m, 2*f*m
        if N+1 > 2*X:
            continue
        for left, right in product(matrices(X), matrices(N)):
            d, e, c, a = left
            u, v, w, z = right
            h, k, j, l = e*w-d*z, d*v-e*u, a*w-c*z, c*v-a*u
            assert h*l-k*j == 4
            assert (h*u+k*w, h*v+k*z, j*u+l*w, j*v+l*z) == tuple(2*t for t in left)
            Y, Z = u*v, z*w
            assert Y*Z == N*N-1
            A, B, C = f*h*j, f*(h*l+k*j)-4*b, f*k*l
            assert A*Y+B*N+C*Z == 0
            discriminant = B*B-4*A*C
            T = 2*A*Y+B*N
            assert T*T-discriminant*N*N == 4*A*C
            # Check the reciprocal-ratio bound with rational width
            # max(|1-r/r'|,|1-r'/r|) in place of the logarithmic width.
            den = min(d*v, e*u)
            assert abs(j)*den*X <= 3*a*w*(den+abs(k)*X)
            if d*e > 1 and u*v > 1 and gcd(d*e, u*v*w*z) == gcd(u*v, a*c) == 1:
                assert h*k*l != 0
                totals['disjoint'] += 1
            if j == 0:
                assert a == z and c == w and 2*(f-b) % (a*c) == 0
                totals['equal complements'] += 1
            if A*C != 0:
                assert discriminant == 16*((b-f)**2-b*f*k*j) != 0
                assert (T-B*N)//(2*A) == Y
                if discriminant < 0:
                    totals['imaginary'] += 1
                elif isqrt(discriminant)**2 == discriminant:
                    totals['square'] += 1
                else:
                    totals['nonsquare'] += 1
            totals['tuples'] += 1
assert all(totals[key] > 0 for key in ('square', 'nonsquare', 'disjoint', 'equal complements'))
print(dict(totals))
