"""Additional finite controls for the two December contact-prime notes."""
from sympy import Symbol, diff, expand, factorint

x, y = 1286914, 222766
M, rem = divmod(y*y-2, x)
assert rem == 0
k, q = x-3*M, 3*(x-3*M)+1
H = x*x-3*y*y+M
R, S = x**3-2, 2*x**3+6*x*M+4-M**3
assert M == 38561 and q == 3513694 and H == 1507273609689
r_fac, s_fac = factorint(R), factorint(S)
assert all(e == 1 for fs in (r_fac,s_fac) for e in fs.values())
print("R squarefree:", R, r_fac)
print("S squarefree:", S, s_fac)
x = Symbol("x")
F = 6*x**3+x**2+1
assert expand(F-1-x**2*(6*x+1)) == 0
assert expand(244-243*F-(1+9*x)**2*(1-18*x)) == 0
t = Symbol("t")
P = t**243*(244-243*t)
assert expand(diff(P,t)-243*244*t**242*(1-t)) == 0
assert P.subs(t,1)==1 and diff(P,t).subs(t,1)==0
print("Contact-prime ABC polynomial identities verified")
