"""Check the puncture fields and the two integral evaluation disks on the fifth cubic."""
from sympy import Poly, Rational, expand, rem, resultant, symbols

c, u, delta = symbols("c u delta")
field = c**3-Rational(1,2)
assert resultant(field,c-3,c) == -Rational(53,2)
assert resultant(field,1-c/3,c) == Rational(53,54)
assert Poly(2*(u**2+3)**3-1,u).is_irreducible
h = (u-delta)/(u+delta)
assert (h*h.subs(u,-u)).cancel() == 1

def ff11(expr):
    return Poly(rem(expand(expr),delta**2+3,delta),delta,modulus=11)

x = -686
a, N = 3*x-1, x**3-2
assert x%11 == 7 and (a*N)%11 == 0 and (a*N)%121 != 0
assert pow(x,-1,11)-3 == 5 and 4**2%11 == 5
val = ff11((4-delta)**2*pow(19,-1,11))
assert val == ff11(3-delta)
assert ff11(val.as_expr()**4) == ff11(5+5*delta) != ff11(1)
assert ff11(val.as_expr()**12) == ff11(1)

# Hensel-lift the chosen split branch and check both disks on the integral model.
p, precision = 11, 5
modulus = p**precision
slope = 4
for j in range(1,precision):
    n = p**(j+1)
    lifts = [slope+k*p**j for k in range(p)
             if (x*(slope+k*p**j)**2+3*x-1)%n == 0]
    assert len(lifts) == 1
    slope = lifts[0]
s = x*slope%modulus
for v in (1,11):
    v_conjugate = a*N//v
    y = (v+v_conjugate)*pow(2*a,-1,modulus)%modulus
    z = (v-v_conjugate)*pow(2*s,-1,modulus)%modulus
    assert (a*y*y+x*z*z-N)%modulus == 0
    assert (a*y+s*z-v)%modulus==0
print("Puncture fields, order-three torus character, and both integral evaluation disks at 11 verified.")
from sympy import isprime
p = 14674039
assert isprime(p) and a*N%p == 0 and a*N%(p*p) != 0
u_p, delta_p = 1169039, 3665976
assert (x*(u_p*u_p+3)-1)%p == 0 and (delta_p*delta_p+3)%p == 0
h_p = (u_p-delta_p)*pow(u_p+delta_p,-1,p)%p
assert h_p==9636194 and pow(h_p,(p-1)//3,p)==9170007
assert {(i+j)%3 for i in (1,-1) for j in (1,-1)} == {0,1,2}
assert 0 not in {(2*i+j)%5 for i in (1,-1) for j in (1,-1)}
print("The same two prime evaluations allow every cubic total and exclude zero for the quintic total.")

# The concrete family x = 8 (mod 25), x = 7 (mod 121) has both adjustable places.
x5, u5 = 8, 2
assert (x5**3-2)%5==0 and (x5**3-2)%25!=0
assert (x5*(u5*u5+3)-1)%5==0
h5 = Poly(rem((u5-delta)**2*pow(u5*u5+3,-1,5),delta**2+3,delta),delta,modulus=5)
assert Poly(rem(h5.as_expr()**2,delta**2+3,delta),delta,modulus=5) != Poly(1,delta,modulus=5)
assert (7**3-2)%11==0 and (7**3-2)%121!=0
print("Two-prime congruence family verified.")
