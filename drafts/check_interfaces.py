"""Exact finite checks accompanying Unread product tables (Python 3 + SymPy)."""
from fractions import Fraction as Q
from itertools import product
import sympy as S

k, d = S.symbols("k d")
f = 9*k**3 + (6*d-4)*k**2 + (d*d+24)*k + 8*d
disc = 3*d**5-d**4-396*d**3+204*d**2+9376*d+30528
assert S.expand(S.discriminant(f, k)+16*disc) == 0
assert all(int(disc.subs(d, i)) % 5 for i in range(5))
forms = {(a,b,(b*b+212)//(4*a)) for a in range(1,9)
         for b in range(-a,a+1) if (b*b+212)%(4*a)==0
         and a <= (b*b+212)//(4*a)
         and (b>=0 or (abs(b)!=a and a!=(b*b+212)//(4*a)))}
assert forms == {(1,0,53),(2,2,27),(3,2,18),(3,-2,18),(6,2,9),(6,-2,9)}
x,y,z=Q(23,2),Q(13,2),3
k0=(y*y-2)/x
assert (3*x-1)*y*y+x*z*z==x**3-2
assert (2*x-3*k0-2*z,2*x-3*k0+2*z)==(Q(13,2),Q(37,2))
assert (24**2+7)%53==(15**2-13)%53==(10**2-47)%53==0
D,M=S.symbols("D M")
for weight in range(7):
    terms=[D**i*M**j for i,j in product(range(4), repeat=2)
           if i+j<=3 and i+2*j==weight]
    for t in terms[1:]:
        assert S.rem(t-terms[0], M-D**2,M)==0
print("Discriminant, six reduced forms, local data and weight identities verified.")

# Honest matrix, dishonest height, false existential yes-instance.
u,t,m,d = 29,13,0,5
s = u*u+t*t+m*m+d*d
residuals = (t-u*u, m-(t-13)*(t-17), m*(t-221))
assert residuals == (-828,0,0) and s == 1035
assert 621**2 + sum(r*r for r in residuals) == s*s
assert all(not S.integer_nthroot(n,2)[1] for n in (13,17,221))
print("False circuit certificate verified.")

# Uniform smoothness certificate for every admissible second column.
u,b,d = S.symbols("u b d")
x = u**2-2*b**2
y = (d*x-u)/b
k = (d**2*x-2*d*u+1)/b**2
f = (b*b-3*d*d)*x**2 + 6*d*x*u-3*u*u + d*d*x-2*d*u+1
assert S.cancel(y*y-x*k-2)==0 and S.cancel(f-b*b*(x*x-3*y*y+k))==0
disc = S.Poly(S.discriminant(f,u), b,d)
for B,D in product(range(1,32,2),range(0,32,2)):
    assert sum(int(co)*pow(B,i,32)*pow(D,j,32)
               for (i,j),co in disc.terms()) % 32 == 16
# Check signs and integrality of the two determinant-one local seeds.
for A,B,C,D in [(2,-1,1,0),(4,Q(-3,2),2,Q(-1,2))]:
    assert A*D-B*C==1
    x,y,k=A*A-2*B*B,A*C-2*B*D,C*C-2*D*D
    assert y*y-x*k==2 and x*x-3*y*y+k in [-7,9]
print("Full quartic identity, all 256 discriminant residues, and CRT seeds verified.")

# Exact plane minimum for the smooth-sheet near miss modulo 16*53.
from math import isqrt
N = 848
a,b,c,d,t = 895365362,1303295,527617,768,387315
assert a*d-b*c == 1
u = a+N*t*b
x = u*u-2*b*b
y = (d*x-u)//b
k = (y*y-2)//x
assert a % 16 == 2 and b % 16 == 15 and x*k == y*y-2
rad = x*x-3*y*y+k
z = isqrt(rad)-(isqrt(rad)-3)%N
assert (rad-z*z) % N == 0 and 0 < 100*(rad-z*z) < 2*z
basis = S.Matrix([[1417213741,-1989083691,-1416042360,-2749670500],
                  [3502040306,-621335563,-3501675992,5122868294],
                  [1854150856,8117462159,-1858935247,-3955804863]])
assert abs(basis[:,:3].det()) == 1
assert basis*S.Matrix([x,y,z,-1]) == S.zeros(3,1)
bound = max(map(abs,basis.row(0)))
inverse_gram = (basis*basis.T).inv()
# Every relation of sup norm <= bound has Euclidean norm <= 2*bound.
# Its i-th basis coefficient is bounded by 2*bound times dual vector norm.
coeff_bounds = [isqrt(int(4*bound**2*inverse_gram[i,i])) for i in range(3)]
assert coeff_bounds == [1,0,0] and bound == 2749670500
print("Modulus-848 near miss: exact minimum plane height", bound)
