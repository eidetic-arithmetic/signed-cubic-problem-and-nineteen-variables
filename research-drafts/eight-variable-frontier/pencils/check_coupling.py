"""Check the shared-coordinate example over the integers. Python 3.9+, SymPy."""
from itertools import combinations, product
from math import gcd
from sympy import symbols, hessian, groebner

x,y,z,X,Y,Z,u,v = coords = symbols("x y z X Y Z u v")
def T(x,y,z):
    return x**3+y**3+z**3+x**2*y+y**2*z+z**2*x+x*y*z

C = T(x,y,z) + 2*T(X,Y,Z) + 4*(u**3+u**2*v+v**3) + 40*v*(
    x**2+2*y**2+3*z**2+X**2+3*Y**2+4*Z**2+v*(x+Y))
for a in (x,y,z):
    assert list(groebner([T(x,y,z).diff(b) for b in (x,y,z)]+[a-1],
                          x,y,z,modulus=5)) == [1]
assert all(T(*t)%2 for t in product(range(2),repeat=3) if any(t))
def J(a,b):
    return a**3+a*a*b+b**3
assert all(J(*t)%2 for t in product(range(2),repeat=2) if any(t))
for p in (5,7,31):
    R = {J(a,b)%p for a,b in product(range(p),repeat=2)} - {0}
    assert len({(a+2*b)%p for a,b in product(R,repeat=2)}) == p

def verify(F,rank):
    hessians = [hessian(F,coords).diff(c) for c in coords]
    constant = hessian(F,coords).subs({c:0 for c in coords})
    if not constant.is_zero_matrix:
        hessians.append(constant)
    # D[i][k] is the linear form at row i and skew pair k of the Hessian test.
    pairs = list(combinations(range(8),2))
    D = [[{} for _ in pairs] for _ in range(len(hessians))]
    for i,H in enumerate(hessians):
        for k,(a,b) in enumerate(pairs):
            for r in range(8):
                for j,w in [(8*r+a,H[r,b]),(8*r+b,-H[r,a])]:
                    if j!=63 and w:
                        D[i][k][j] = int(w)

    def column(i,j):
        return 64*min(i,j)+max(i,j)

    def multiply(A,B,sign,S):
        for i,a in A.items():
            for j,b in B.items():
                ij = column(i,j)
                S[ij] = S.get(ij,0)+sign*a*b

    # Rows are sparse dictionaries. Eliminate over Q by integer row operations.
    pivots = {}
    def insert(S):
        while S:
            j = max(S)
            if S[j]==0:
                del S[j]
                continue
            if j not in pivots:
                g = gcd(*S.values())
                pivots[j] = {k:v//g for k,v in S.items() if v}
                return True
            A = pivots[j]
            if A[j]!=1:
                g = gcd(*S.values())
                S = {k:v//g for k,v in S.items() if v}
            a,b = A[j],S[j]
            if a!=1:
                S = {k:v*a for k,v in S.items()}
            for k,v in A.items():
                S[k] = S.get(k,0)-b*v
        return False

    rows = []
    for i,j in combinations(range(len(D)),2):
        for k,l in combinations(range(28),2):
            S = {}
            multiply(D[i][k],D[j][l],1,S)
            multiply(D[i][l],D[j][k],-1,S)
            S = {a:b for a,b in S.items() if b}
            if S:
                rows.append(S)
    for S in sorted(rows,key=len):
        insert(S)
    assert len(pivots)==rank
    # Substitute backward. A vanishing dictionary means the monomial lies in the span.
    from fractions import Fraction
    normal = {}
    for i in range(63):
        for j in range(i,63):
            a = column(i,j)
            if a not in pivots:
                normal[a] = {a:1}
                continue
            V = pivots[a]
            S = {}
            for b,t in V.items():
                if b==a:
                    continue
                for p,q in normal[b].items():
                    S[p] = S.get(p,0)-Fraction(t,V[a])*q
            normal[a] = {k:v for k,v in S.items() if v}

    groups = [{8*r+c for r in A for c in list(A)+[7]}
              for A in ([0,1,2],[3,4,5],[6])]
    zero = set(range(63))-set.union(*groups)
    assert all(not normal[column(i,i)] for i in zero)
    for i in sorted(zero):
        for j in range(63):
            insert({column(i,j):1})
    assert len(pivots)==rank+1
    for A,B in combinations(groups,2):
        for i,j in product(A,B):
            assert not insert({column(i,j):1})
    print("Commutator ranks",rank,rank+1,"verified.")

verify(C,2006)
verify(C-40*v*(x**2+2*y**2+3*z**2+v*x)+40*v*x,1996)
