"""Exact algebra for DIAGONAL.md. No height inequality is assumed in the checks."""
from sympy import Matrix, symbols, expand, eye, simplify

a,b,c,d,x,y,z,m = symbols("a b c d x y z m")
R = Matrix([[a,b],[c,d]])
row = Matrix([[-z/x,1,-y*z/x**2,y/x]])
T = eye(4)
T[1,:] = x*row
assert T.det() == x
assert simplify((row*Matrix([a,b,c,d]))[0] -
                (Matrix([[1,y/x]])*R*Matrix([-z/x,1]))[0]) == 0
v,w = Matrix(symbols("v:2")), Matrix(symbols("w:2"))
g0,h0 = v*Matrix([[1,y/x]]),w*Matrix([[1,z/x]])
assert simplify(g0*R*h0.adjugate()-v*(row*Matrix([a,b,c,d]))[0]*
                Matrix([[-w[1],w[0]]])) == Matrix.zeros(2)
u,q = 3*x-1,3*x+1-9*m
F = u*y**2+x*z**2-x**3+2
assert expand(x*(u*q-9*z**2-53)+9*F+9*u*(x*m-y**2+2)) == 0
assert expand(x*(3*y*y+z*z-x*x-m)-F-(y*y-x*m-2)) == 0
for k in range(1,4):
    V = Matrix([[i**j for j in range(k)] for i in range(1,5)])
    A = V.T*V
    t = row*V
    assert simplify((A+x**2*t.T*t).det() -
                    A.det()*(1+x**2*(t*A.inv()*t.T)[0])) == 0
print("Gram residuals, comparison transform and all three exterior norms passed")

from sympy import sqrt, minpoly, Poly
alpha,beta = sqrt(2)/4,sqrt(10)/4
assert 3*alpha**2+beta**2 == 1
assert Poly(minpoly(alpha+beta)).degree() == 4
e,f = symbols('e f')
A,B = c/(2*alpha),(alpha**2-3*c)/(2*beta)
rec = {m:x/8+c,y:alpha*x+A+e,z:beta*x+B+f}
assert expand((x*m-y*y+2).subs(rec)+2*alpha*x*e-2+(A+e)**2)==0
assert expand((u*q-9*z*z-53).subs(rec)+18*beta*x*f-9*c+54+9*(B+f)**2)==0
print("biquadratic degree and both simultaneous error formulas passed")

from sympy import legendre_symbol, isprime
F1,G1 = x*x+6*x+16,5*x*x-17*x-42
assert expand(8*(x*m+2).subs(m,(x+6)/8)-F1)==0
assert expand(8*(u*q-53).subs(m,(x+6)/8)-9*G1)==0
assert isprime(1129)
for p,t in zip([5,7,11,13,17,19,23,29,31,1129],[3,1,2,5,0,4,0,2,0,0]):
    assert all(legendre_symbol(8*P.subs(x,t),p)==1 for P in [F1,G1])
assert G1.subs(x,1)%3 == 0 and G1.diff(x).subs(x,1)%3 != 0
assert (8*F1.subs(x,1))%3 == 1
assert F1.subs(x,2)==32 and G1.subs(x,2)==-56
assert simplify(A-4*alpha*c)==0
assert simplify(B-4*beta*(alpha**2-3*c)/5)==0
print("fixed offset, exceptional primes and shifted approximation forms passed")
