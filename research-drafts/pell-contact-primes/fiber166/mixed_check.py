"""Checks for MIXED.md. No height theorem is tested."""
from itertools import product
from sympy import symbols, expand, Poly

a,b,c,d,s,t,A,C,L = symbols('a b c d s t A C L')
p,q=a*s+c*t,b*s+d*t
F = 3*s*s*A-p*p*C
G = (3*s*s-9*t*t)*A-q*q*C
P = (s*s-3*t*t)*p*p-s*s*q*q
assert expand((s*s-3*t*t)*F-s*s*G+C*P)==0
assert expand(p*p*G-q*q*F-3*A*P)==0
# Normalize s=1, L=a+ct and clear c^2
U = expand((c*c-3*(L-a)**2)*L**2-(d*L-(a*d-b*c))**2)
assert expand(c**2*P.subs({s:1,t:(L-a)/c})-U)==0
assert Poly(U,L).LC()==-3 and expand(U.subs(L,0)+(a*d-b*c)**2)==0
assert expand(P.subs(c,0)-s**2*((s*s-3*t*t)*a*a-(b*s+d*t)**2))==0
print('two elimination identities and both slope charts passed')

def check():
    count = 0
    for a,b,c,d in product(range(-3,4),repeat=4):
        D = a*d-b*c
        if not D:
            continue
        coeffs = [a*a-b*b,2*(a*c-b*d),c*c-3*a*a-d*d,-6*a*c,-3*c*c]
        p = Poly.from_list(coeffs[::-1],gens=t,domain='QQ')
        # A rational quadratic pair of double roots would give
        # a nonsplit quadratic square. Test all small matrices.
        sf = p.sqf_part()
        if c:
            assert sf.degree() >= 2
            if sf.degree()==2:
                assert len(sf.ground_roots())==2
        else:
            assert p.degree()==2
        count += 1
    print(count,'nonsingular slope matrices passed')
check()

# Rank-one elimination
x,y,M,u,z,q,i,j = symbols('x y M u z q i j')
N=x*s**2+2*y*s*t+M*t**2
W=q*i**2-6*z*i*j+u*j**2
assert expand((x*s+y*t)**2-x*N-(y*y-x*M)*t*t)==0
assert expand((u*j-3*z*i)**2-u*W-(9*z*z-u*q)*i*i)==0
for n in range(2,8):
    assert all(a+n*b+n*n*c+n**3*d for a,b,c,d in product(range(1-n,n),repeat=4) if (a,b,c,d)!=(0,0,0,0))
print("rank-one Gram identities and digit obstruction through n=7 passed")
