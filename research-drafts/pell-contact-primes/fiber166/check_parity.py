"""Exact finite checks for PARITY.md. Python 3 with SymPy, assertions on."""
import sympy as s
from math import prod, gcd, isqrt

x0, y0, M0 = 1286914, 222766, 38561
G = s.Matrix([[x0, y0], [y0, M0]])
t, m = s.symbols("t m")
A = s.eye(2) + t*s.Matrix([-1, m])*s.Matrix([[m, 1]])
x, y, _, M = map(s.expand, A.T*G*A)
k = x-3*M
u, q, H = 3*x-1, 3*k+1, s.expand(x**2-3*y**2+M)
R, S, d = x**3-2, 2*x**3+6*x*M+4-M**3, k**2-24
F = [x, M, u, q, y, R, S, k, d]
assert A.det().expand() == 1 and (x*M-y**2).expand() == -2
assert (9*H+53-u*q).expand() == (u*y*y+x*H-R).expand() == 0
assert (R*S-2*(3*y*y+H)**3+y**6).expand() == 0

f0 = [int(f.subs(t, 0)) for f in F]
h = int(H.subs(t, 0))
assert h == 3**4*18608316169 and s.isprime(18608316169)
assert h%19 == 12 and pow(h,9,19) == 18
assert [a%19 for a in f0] == [6,10,17,5,10,5,5,14,1]
assert x0 == 2*643457 and s.isprime(643457)
assert y0 < x0//2 and f0[2]*(x0-y0)**2 > f0[5]
assert f0[8] >= 24*y0*y0 and isqrt(h)**2 < h
union = set()
for a in f0:
    factors = s.factorint(a)
    assert a == prod(factors) and all(p < 2**64 and s.isprime(p) for p in factors)
    union.update(factors)
assert len(union) == 17 and len(union | {2,3,53}) == 19 and gcd(prod(f0), h) == 1
for p in union | {2,3,53}:
    n = h
    while n % (p*p) == 0:
        n //= p*p
    assert n%8 == 1 if p == 2 else pow(n,(p-1)//2,p) == 1
print("Support primes alone", sorted(union))
print("External square class", h//81)

# Use integral pseudo-remainders. Outside the marked primes these are
# scalar unit multiples of the ordinary Euclidean remainders.
marks = [s.LC(H,t), s.discriminant(H,t)]
for f in F:
    a, b = H, s.expand(f)
    while b != 0:
        marks.append(s.LC(b,t))
        a,b = b,s.prem(a,b,t)
    assert s.degree(a,t) == 0
C = s.Poly(1,m)
for c in marks:
    g = s.Poly(c,m)
    assert set(s.factorint(g.content())) <= {2,3,53}
    C = s.lcm(C,g.sqf_part())
assert C.degree() == 137
assert [s.degree(f,t) for f in F] == [2,2,2,2,2,6,6,2,4]
print("Degree of exceptional slope polynomial", C.degree())

# Irreducibility certificates and the biquadratic splitting calculation.
for f,p in zip(F[:8],[701,701,701,701,701,709,757,701]):
    g = s.Poly(f.subs(m,7), t)
    assert g.LC()%p and g.set_modulus(p).is_irreducible
N = x0-2*m*y0+m*m*M0
assert s.expand(s.discriminant(k,t)-4*(3*N*N+2*(m*m-3)**2)) == 0
assert s.expand(s.LC(k,t) - (m*m-3)*N) == 0

# For each small prime at which the origin fails, prescribe a split
# slope and a unit-square evaluation away from all nine contacts.
rows = {}
for p in s.primerange(5, 300):
    if s.legendre_symbol(h,p)==1:
        continue
    rows[p] = next((i,j) for i in range(p) if C.eval(i)%p
                   and s.legendre_symbol(i*i-3,p)==1 for j in range(p)
                   if s.legendre_symbol(H.subs({m:i,t:j}),p)==1
                   and all(f.subs({m:i,t:j})%p for f in F))
rows.update({701:(7,0),709:(7,0),757:(7,11),643457:(1,2)})
for p,(i,j) in rows.items():
    assert s.isprime(p) and C.eval(i)%p and s.legendre_symbol(i*i-3,p)==1
    assert s.legendre_symbol(H.subs({m:i,t:j}),p)==1
    assert all(f.subs({m:i,t:j})%p for f in F)
print("Local choices (slope, parameter)",rows)
assert 300-4-3*18 > 56
print("All finite checks passed. No conjectural prime values are used.")
