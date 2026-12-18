"""Finite and symbolic checks for Three linear conditions on a unimodular matrix."""
from itertools import product
from sympy import Matrix, Rational, diag, diff, expand, hessian, symbols


def bracket(a,b,c):
    return Matrix.hstack(a,b,c).det()


def matrices(poly, xs):
    zero = dict.fromkeys(xs, 0)
    A = hessian(poly, xs) / 2
    B = Matrix([poly.diff(x).subs(zero)/2 for x in xs])
    E = A.row_join(B).col_join(B.T.row_join(Matrix([[poly.subs(zero)]])))
    return A, E


y = Matrix(symbols("y0:3"))
# The e3 identity with every entry of T and s independent.
T = Matrix(3,3,symbols("t0:9"))
s = Matrix(symbols("s0:3"))
r = Matrix([0,0,1])
k = symbols("k")
A,E = matrices(bracket(y,T*y+s,r)-k,y)
assert expand(4*A.det()+bracket(r,T*r,T*T*r)) == 0
assert expand(16*E.det()-bracket(r,T*r,s)**2+16*k*A.det()) == 0
# Arbitrary rows including a nonsemisimple graph.
for T in (diag(1,2,3),Matrix([[0,1,0],[0,0,1],[0,0,0]]),Matrix([[0,0,1],[1,0,2],[0,1,-1]])):
    for r in map(Matrix,[(2,3,5),(0,-1,4),(-2,0,1),(3,1,-1)]):
        s = Matrix([2+r[0], 3*r[1]-1, r[2]-4])
        A,E = matrices(bracket(y,T*y+s,r)-1,y)
        assert 4*A.det() == -bracket(r,T*r,T*T*r)
        assert 16*E.det() == bracket(r,T*r,s)**2-16*A.det()

i,j,l,w,a,b = symbols("i j l w a b")
M = Matrix([[l+j-2*w,w+a,j],[j+w,l+j,2*j+w+b],[i,j,l]])
A,E = matrices(M.det()-1,(w,a,b))
assert expand(2*A.det()+i*j*l)==0
five = {i:5,j:1,l:1}
assert A.subs(five).det() == Rational(-5,2)
assert E.subs(five).det() == Rational(481,16)
assert 481 % 5 == 1

# All 2x2 affine hyperplanes over the first two odd prime fields meet
# determinant one smoothly (the two displayed gradients must be independent).
for p in (3,5):
    witnesses = {}
    for a,b,c,d in product(range(p), repeat=4):
        if (a*d-b*c)%p==1:
            witnesses[(a,b,c,d)] = (d,-c,-b,a)
    forms = 0
    for normal in product(range(p), repeat=4):
        if not any(normal) or next(x for x in normal if x) != 1:
            continue
        values = set()
        for point,gradient in witnesses.items():
            if not any((normal[i]*gradient[j]-normal[j]*gradient[i])%p
                       for i in range(4) for j in range(i)):
                continue
            values.add(sum(a*b for a,b in zip(normal,point))%p)
        assert len(values)==p
        forms+=1
    print(f"F_{p}: checked all {p*forms} affine hyperplanes.")

a,b,c,h,u,v,t = symbols("a b c h u v t")
M = Matrix([[a,b+h,u],[b-h,c,v],[u,v,t]])
assert expand((t*a-u*u)*(t*c-v*v)-(t*b-u*v)**2-t*(M.det()-h*h*t))==0
# Schur numerator and isotropic reduction.
A = Matrix([[a,b,u],[b,c,v],[u,v,t]])
D = a*A[1:,1:]-A[1:,0]*A[0,1:]
assert expand(D.det()-a*A.det())==0
assert expand(Matrix([[0,h,0],[h,b,c],[0,c,t]]).det()+h*h*t)==0
print("Both discriminants, the 5-adic counterexample and symmetric reductions passed.")
