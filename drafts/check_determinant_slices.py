"""Exact arithmetic for Determinant-one slices and the norm covers of the fifth cubic."""
from itertools import product, permutations
import sympy as S

x,y,z,u,v,w = S.symbols("x y z u v w")
U = x**3-(3*x-1)*y**2-x*z**2-2
M = S.Matrix([[u,0,v],[0,6*u-1,2*u+z],[2*v,z-2*u,0]])
assert S.expand(2*(M.det()-1)-U.subs({x:2*u,y:2*v})) == 0
A=S.Matrix(3,3,S.symbols("a:9"))
I=S.eye(3)
R1=S.zeros(3); R1[0,2]=1
R2=S.zeros(3); R2[0,1]=R2[1,2]=1
F1=S.Poly((y*I+A+w*R1).det(),w)
F2=S.Poly((y*I+A+w*R2).det(),w)
assert S.expand(F1.nth(1)-(A[1,0]*A[2,1]-(A[1,1]+y)*A[2,0]))==0
assert F2.nth(2)==A[2,0]
assert S.expand(F2.nth(1).subs({A[2,0]:0,A[2,1]:-A[1,0]})-A[1,0]*(A[0,0]-A[2,2]))==0
k=3*y**2+z**2-x**2
d=2*x-3*k-2*z
assert S.rem((3*(x-z)-1)**2+53-3*(3*x-1)*d,U,x)==0
s=S.symbols('s')
assert S.rem(S.expand(-U.subs(z,x-3*s/2)-(3*x-1)*(y*y-s*x-2)),9*s*s-4*s+24,s)==0
assert S.discriminant(27*x*x+27*x+7,x)==-27
# Cosets of half-integral vectors modulo the half-diagonal lattice.
def canonical(bits):
    return min(bits, tuple(1-i for i in bits))
fixed = set()
for bits in product(range(2),repeat=4):
    if all(canonical((bits[0],)+tail)==canonical(bits) for tail in permutations(bits[1:])):
        fixed.add(canonical(bits))
assert fixed=={canonical((0,0,0,0)),canonical((1,0,0,0))}
assert pow(4,3,31)==2 and 11**2%31==(-3)%31
assert (6**2+3)*4%31==1
endpoint=(6-11)*pow(6+11,-1,31)%31
assert endpoint==7 and pow(endpoint,10,31)==25
assert (15**2)%53==13 and (2*8)%53==16
assert 6%9!=0 and 6%3==0 and (-1)%3==2
print("Determinants, both nilpotent coefficients, norm and divisor identities,")
print("Picard quotient, transverse endpoints and the ramified unit test verified.")
