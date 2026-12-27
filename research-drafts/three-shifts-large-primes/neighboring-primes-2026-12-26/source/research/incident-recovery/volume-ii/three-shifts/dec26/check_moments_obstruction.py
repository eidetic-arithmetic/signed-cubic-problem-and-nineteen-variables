"""Check the six-cell coupling without floating-point arithmetic."""
from fractions import Fraction as F
from itertools import combinations_with_replacement as multisets, product
m=[100,56,24,8,6,50]
x=[1,1,1,-1,0,0]
y=[1,1,0,0,-1,0]
v=[-182040, 100800, 29820, 2832, -1812, 50400, -39200, -16800, -5600, -4200, -35000, -7200, 1968, 2358, -10146, -800, 198, 1402, -72, 3528, -10184, -8475, 7995, 7696, 7896, 24088, 4437, -1344, -1008, 6720, 752, -336, -1168, -252, -2100, 7460, 1359, -576, -432, 2412, 48, 90, -186, -108, -900, 2100, 0, -48, 48, 396, -300, 204, 261, -225, -3, 423]
S=range(6)
assert len(v)==56 and v[0]==-182040
T=dict(zip(multisets(S,3),v))
def c(i,j,k):
    return T[tuple(sorted((i,j,k)))]
for i,j,k in product(S,repeat=3):
    assert 182040*m[i]*m[j]*m[k]+100**3*c(i,j,k)>=0
for i,j in product(S,repeat=2):
    assert sum(c(i,j,k) for k in S)==0
z=[a*a for a in x]
for i in S:
    for w in (x,y,z):
        assert sum(c(i,j,k)*x[j]*w[k] for j,k in product(S,repeat=2))==0
for u,v,w in product((y,z),repeat=3):
    assert sum(c(i,j,k)*u[i]*v[j]*w[k] for i,j,k in product(S,repeat=3))==0
a,b=F(550,1000)**3,F(693,1000)**3
assert 7*min(a,b/2,F(793,1000)**3/3)>F(664,1000)*7/4>F(116,100)
r=F(873,1000)
assert r**3<1-b
assert sum(r**(3*j+2)/(3*j+2) for j in range(20))>F(56,100)
u=(b-a)/(b+a)
assert (2*(u+u**3/3)+(b-a)/3)/3>F(24,100)
assert F(1999,1000)*a<b
assert sum((F(99,100)**j-F(1,100)**j)/j**2 for j in range(1,31))-F(5,999)>18*F(8,100)
assert F(49,100)*b<a<F(51,100)*b
assert sum(F(49,100)**j/j**2 for j in range(1,4))>9*F(6,100)
print("56 symmetric coefficients, all marginal and signed-moment identities, and cell masses verified.")
