"""Finite arithmetic for the order, conductor and branch character of Benchmark 3."""
from math import gcd
from sympy import Matrix, Poly, ZZ, eye, invert, jacobi_symbol, kronecker_product, rem, resultant, symbols
from sympy.matrices.normalforms import smith_normal_form

b, t = symbols("b t")
g = b**3-2*b**2-3*b-2
xi = 2+2*b-b**2
pi = 1+b
epsilon = 1+2*b+2*b**2
P = 6*t**3+t*t+1
J = 11*t*t-5*t+3

def reduce(u):
    return rem(u,g,b).expand()

def coordinates(u):
    poly = Poly(reduce(u),b)
    return Matrix([poly.nth(i) for i in range(3)])

def mult(u):
    return Matrix.hstack(*(coordinates(u*b**i) for i in range(3)))

def residue(u):
    p = reduce(u).expand()
    return (int(p.subs(b,-1))%2, int(p.diff(b).subs(b,-1))%2)

def smith_entries(M):
    return [abs(int(x)) for x in smith_normal_form(M,domain=ZZ).diagonal()]

M = mult(xi)
basis_A = Matrix.hstack(coordinates(1),coordinates(xi),coordinates(xi*xi))
assert abs(basis_A.det()) == 2
assert all(basis_A[1,j]%2 == 0 for j in range(3))
assert abs(mult(pi**2).det()) == 4 and mult(pi).det() == 2
assert all(residue(pi*pi*b**j) == (0,0) for j in range(3))
assert all(residue(u) == (1,0) for u in (-1,epsilon))
assert reduce(3*xi*xi-5*xi+11-epsilon) == 0
assert resultant(P,J,t) == 1

# Applying all independent seam relations gives an integral presentation.
for factors in (2,3):
    actions = []
    for index in range(factors):
        blocks = [M if i==index else eye(3) for i in range(factors)]
        actions.append(kronecker_product(*blocks))
    joined = Matrix.hstack(*(action-actions[0] for action in actions[1:]))
    diag = smith_entries(joined)
    assert diag.count(0)==3 and diag.count(2)==2**factors-2
    assert set(diag) <= {0,1,2}

pi_inv = invert(pi,g,b)
for t0,expect in zip((1,3,5,7),((1,0),(1,0),(1,1),(1,0))):
    n = 6*t0**3+t0*t0+1
    val = (n&-n).bit_length()-1
    quotient = reduce((1-t0*xi)*pi_inv**val)
    assert all(c.q==1 for c in Poly(quotient,b).all_coeffs())
    assert residue(quotient) == expect

for u in range(-20000,20001):
    n = abs(6*u**3+u*u+1)
    m = n//(n&-n)
    j = 11*u*u-5*u+3
    assert gcd(j,n)==1
    assert jacobi_symbol(j,m) == (-1 if u%8==5 else 1)
roots31 = [u for u in range(31) if (6*u**3+u*u+1)%31==0]
assert roots31 == [6,7,23]
assert [jacobi_symbol(11*u*u-5*u+3,31) for u in roots31] == [1,-1,-1]
print("Order index and conductor, tensor Smith groups (r=2,3), ray units, branch labels and 40,001 reciprocity checks passed.")

# The S4 normal closure from the three square roots of the units.
from itertools import permutations, product
from sympy import discriminant
x,y,z = symbols("x y z")
assert resultant(g,x-epsilon,b) == x**3-27*x**2-5*x-1
quartic = z**4+2*z**3-12*z**2-14*z+43
h = x**4-2*x**3+3*x**2-1
assert rem(h.subs(x,(z**3+z*z-7*z+1)/4),quartic,z)==0
assert discriminant(h,x)==-976 and Poly(h,x,modulus=3).is_irreducible
w = symbols("w0:3")
even_signs = [S for S in product((-1,1),repeat=3) if S[0]*S[1]*S[2]==1]
signed_quartic = Poly(1,y)
for S in even_signs:
    signed_quartic *= Poly(y-sum(s*v for s,v in zip(S,w)),y)
u1 = sum(a*a for a in w)
u2 = w[0]**2*w[1]**2+w[0]**2*w[2]**2+w[1]**2*w[2]**2
assert (signed_quartic.as_expr()-y**4+2*u1*y*y+8*w[0]*w[1]*w[2]*y-u1*u1+4*u2).expand()==0
assert ((2*z+1)**4-54*(2*z+1)**2-8*(2*z+1)+749-16*quartic).expand()==0
for perm in permutations(range(3)):
    fixed = [i for i in range(3) if perm[i]==i]
    if len(fixed)==1:
        assert sum(S[fixed[0]]==1 for S in even_signs)==2
assert sum(S.count(-1)==2 for S in even_signs)==3
print("S4 quartic, discriminant -976 and Frobenius branch-label counts verified.")
