"""Exact certificates for Ternary Blocks on the Singular Locus of a Cubic."""
import sympy as S

t,h = S.symbols("t h")
a,b,c,d = 3+h+(5+2*h)*t,5+2*h,1+2*t,2
assert (a*d-b*c).expand() == 1
x,y,k = a*a-2*b*b,a*c-2*b*d,c*c-2*d*d
assert (y*y-x*k).expand() == 2
F = S.Poly(x*x-3*y*y+k,t)
A,B,C,D,E = F.all_coeffs()
L,M = 8*A*A*D-4*A*B*C+B**3,64*A**3*E-(4*A*C-B*B)**2
assert abs(S.resultant(S.cancel(L/b**3),S.cancel(M/b**3),h)) == 2**112*3**20*8101**2
assert (8*E*E*B-4*E*D*C+D**3).subs(h,S.Rational(-5,2)) == S.Rational(127,4)
def poly(j):
    return S.Poly(F.as_expr().subs(h,j),t)
f = poly(0)
assert f.all_coeffs() == [325,840,-489,-1334,807]
assert f.discriminant() == 2**4*3**3*5**2*128663*1070981
assert all(S.isprime(p) for p in (127,8101,128663,1070981))
assert f.eval(3)%8 == 1 and x.subs({h:0,t:3})%16 == 2
for p,i,z in [(3,0,0),(5,1,2),(7,0,3),(11,0,2),(13,0,1),
              (53,2,10),(53,1,19),(128663,0,1190),(1070981,1,157530)]:
    assert (f.eval(i)-z*z)%p == 0 and (z%p or f.diff().eval(i)%p)
for i,sign in [(2,1),(1,-1)]:
    assert S.legendre_symbol(x.subs({h:0,t:i}),53)==sign
for i, z_value, sign, residue, representatives in [
    (2, 10, 1, 8, (2, 3, 3)), (1, 19, -1, 40, (1, 6, 6))
]:
    divisor = (2*x-3*k-2*z_value).subs({h:0, t:i}) % 53
    assert divisor == residue
    assert all(S.legendre_symbol(sign*m*divisor, 53)==1 for m in representatives)
half = {t: S.Rational(-1, 2)}
assert a.subs(half).expand()==S.Rational(1, 2) and c.subs(half)==0
assert S.expand(F.as_expr().subs(half)-((S.Rational(1,4)-2*b*b)**2-48*b*b-8))==0
r,z = S.Rational(-31,30),S.Rational(5989,180)
assert f.eval(r)==z*z and x.subs({h:0,t:r})==S.Rational(-1631,36)
assert y.subs({h:0,t:r})==S.Rational(-796,45)
for p,order in [(7,9),(11,11)]:
    assert p+1+S.legendre_symbol(325,p)+sum(S.legendre_symbol(f.eval(i),p) for i in range(p))==order
I = 12*A*E-3*B*D+C*C
assert I.subs(h,0)**3/poly(0).discriminant()!=I.subs(h,1)**3/poly(1).discriminant()
for j in range(1,15):
    assert sum(min(i,k,j-i-k)==0 for i in range(j+1) for k in range(j-i+1)) == 3*j
# Verify completion independently for a nonsingular nondiagonal mixed-sign block.
u1,u2,u3,s=S.symbols("u1 u2 u3 s")
A=S.Matrix([[2,1,0],[1,-2,1],[0,1,3]])
w=S.Matrix([u1,u2,u3]);B=S.Matrix([s*s+1,2*s-1,s*s-s]);D=A.det()
q=lambda v:(v.T*A*v)[0]
u=A.adjugate()*B;H=s**3+2*s-4
assert S.expand(q(D*w+u)-(q(u)-D**2*H)-D**2*(q(w)+2*w.dot(B)+H))==0
def permits_inert_denominator(polynomial, delta):
    """Test availability away from finitely many primes for a quadratic field."""
    if polynomial.degree() < 1:
        raise ValueError("a nonconstant univariate polynomial is required")
    delta = S.Rational(delta)
    if not delta or S.sqrt(delta).is_rational:
        raise ValueError("the discriminant must define a quadratic field")
    variable = polynomial.gens[0]
    for factor, _ in polynomial.factor_list()[1]:
        if factor.degree() % 2 == 1:
            return True
        # Base change to K. An irreducible factor stays irreducible precisely
        # when its root field and the quadratic extension are linearly disjoint.
        over_field = S.Poly(factor.as_expr(), variable, extension=S.sqrt(delta))
        if over_field.is_irreducible:
            return True
    return False


assert not permits_inert_denominator(S.Poly(t**4 + 1, t), -1)
assert permits_inert_denominator(S.Poly(t**4 - 2, t), -1)
assert not permits_inert_denominator(S.Poly((t*t+1)**2*(t*t+4), t), -1)
assert permits_inert_denominator(S.Poly((t*t+1)**2*(t*t-2), t), -1)
print("Completion, column identities, all bad-prime certificates, positive rank,")
print("uniform resultant, varying invariant, primitive norm weights, and denominator-field tests verified.")
