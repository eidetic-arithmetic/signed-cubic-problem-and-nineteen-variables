"""Arithmetic and finite-group checks for Two Linear Conditions and Joint Covers."""
from itertools import permutations, product
import sympy as S


def determinant(p):
    a, b, c, d = p
    return a*d - b*c


def adjugate(p):
    a, b, c, d = p
    return d, -b, -c, a


def phi(j, h):
    return j[0]*h[1] + j[1]*h[3] - j[2]*h[0] - j[3]*h[2]


def bilinear(r, j, s):
    return r[0]*(j[0]*s[0]+j[1]*s[1]) + r[1]*(j[2]*s[0]+j[3]*s[1])


def test_good_prime(p, h):
    assert determinant(h) % p
    for block in product(range(p), repeat=4):
        j = adjugate(block)
        if determinant(block) % p or not phi(j, h) % p:
            continue
        hits = 0
        for r in product(range(p), repeat=2):
            s = (h[0]*r[0]+h[1]*r[1]+1, h[2]*r[0]+h[3]*r[1]+2)
            if (1+bilinear(r,j,s)) % p:
                continue
            jr = (r[0]*j[0]+r[1]*j[2], r[0]*j[1]+r[1]*j[3])
            grad = (j[0]*s[0]+j[1]*s[1]+jr[0]*h[0]+jr[1]*h[2],
                    j[2]*s[0]+j[3]*s[1]+jr[0]*h[1]+jr[1]*h[3])
            assert any(g % p for g in grad)
            hits += 1
        assert hits == p-1


for p in (2, 3, 5, 7):
    test_good_prime(p, (1,2,1,1))
    for normal in product(range(p), repeat=4):
        if not any(normal):
            continue
        assert any(determinant(b) % p and sum(x*y for x,y in zip(b,normal)) % p == 0
                   for b in product(range(p),repeat=4))

# A field pencil in the power basis and a polynomial right inverse to determinant.
t,v,w,x,y,z,h,j,k = S.symbols("t v w x y z h j k")
eta = S.Matrix([[0,0,1],[1,0,2],[0,1,-1]])
assert eta**3+eta**2-2*eta-S.eye(3)==S.zeros(3)
matrix = t*S.eye(3)+v*eta+w*eta**2+S.Matrix([[0,x,0],[0,0,y],[z,0,0]])
assert matrix.subs({t:-2*h,v:h,w:h,x:-h,y:-h,z:j}) == S.Matrix([[-2*h,0,0],[h,0,0],[h+j,0,0]])
m = matrix.subs({x:1-w,y:(v-w)*(t+2*w)+1-(2*v-w)})
assert m.cofactor(2,0) == 1 or S.expand(m.cofactor(2,0)) == 1
z_value = k - m.subs(z,0).det()
assert S.expand(m.det().subs(z,z_value)-k)==0

# Example with the genuine outside-prime unit obstruction.
r1,r2 = S.symbols("r1 r2")
g = S.Matrix([[r1,r2,1],[y,1,8*t+3],[1,y,0]]).det()
assert S.expand(g - (y*y-1+(8*t+3)*(r2-r1*y)))==0
for p in S.primerange(3,500):
    if any((i*i-2)%p==0 for i in range(p)):
        assert p%8 in (1,7)

# Signed permutations of the three remaining roots. The normal closure of a
# signed-root stabilizer is the whole group, excluding all abelian subfields.
def compose(g,h):
    return tuple((1 if i>0 else -1)*g[abs(i)-1] for i in h)
identity=(1,2,3)
group={tuple(i*s for i,s in zip(perm,signs))
       for perm in permutations(identity) for signs in product((-1,1),repeat=3)
       if signs[0]*signs[1]*signs[2]==1}
assert len(group)==24
stab={g for g in group if g[0]==1}
normal=set(stab)
for g in group:
    inv=next(h for h in group if compose(g,h)==identity)
    normal.update(compose(compose(g,a),inv) for a in stab)
while True:
    enlarged = normal | {compose(a,b) for a in normal for b in normal}
    if enlarged==normal:
        break
    normal=enlarged
assert normal==group
# In F9 = F3[i], i^2=-1, 1+i has order 8 and norm -1.
def mul(a,b):
    return ((a[0]*b[0]-a[1]*b[1])%3,(a[0]*b[1]+a[1]*b[0])%3)
sq=mul((1,1),(1,1))
assert mul(sq,sq)==(2,0) and mul((1,1),(1,2))==(2,0)
assert pow(7,20,31)!=1 and pow(pow(7,-1,31),10,31)!=pow(7,10,31)
print("Good-prime completion and hyperplane avoidance checked at 2, 3, 5, 7.")
print("Field-pencil section, shared-factor example, joint-cover action and local norms verified.")

# Polynomial right inverse to the trace projection, for an arbitrary cubic.
A,B,C,u,v,w = S.symbols("A B C u v w")
companion = S.Matrix([[0,0,A],[1,0,B],[0,1,C]])
section = S.Matrix([[-1,-u,-v],[0,0,1],[0,1,w]])
assert section.det() == 1
moments = [w-1, B+C*w-u+1, A+B*C+(B+C**2)*w+C-v]
for i, moment in enumerate(moments):
    assert S.expand((companion**i*section).trace()-moment) == 0
print("The unimodular trace section verified for the symbolic monic cubic.")
