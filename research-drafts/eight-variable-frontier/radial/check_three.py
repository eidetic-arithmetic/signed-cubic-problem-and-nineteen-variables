"""Check the three parameter directions example (elimination adapted from ../pencils/check_coupling.py) over the integers. Python 3.9+, SymPy."""
from itertools import combinations, product
from math import gcd
from sympy import symbols, hessian, groebner, Matrix

x,y,z,X,Y,Z,u,v = coords = symbols("x y z X Y Z u v")
T=x**3+2*y**3+4*z**3-6*x*y*z+7*(x*x*y+y*y*z+x*z*z)
C=T+7*(X**3+2*Y**3)+49*(Z**3+2*u**3)+2058*v**3+1715*(
   u*u*v+u*(x*x+2*y*y+3*z*z)+v*v*(X+3*Y)+Z*(u+v)**2)
for a in (x,y,z):
    assert list(groebner([T.diff(b) for b in (x,y,z)]+[a-1],
                          x,y,z,modulus=5)) == [1]

def verify(F):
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

    active=[i for i in range(63) if normal[column(i,i)]]
    assert len(pivots)==1997
    for i in active:
        if i%9:
            rows={j//8 for j in active if normal[column(i,j)]}
            assert any(rows<=block for block in ({0,1,2},{3,4},{5}))
    for size in (1,4):
        for block in combinations(range(8),size):
            cols=[k for k,(a,b) in enumerate(pairs) if (a in block)!=(b in block)]
            r=Matrix([[H[pairs[k]] for k in cols] for H in hessians]).rank()
            assert (r<2) == (block in ((3,),(4,),(5,)))
def check_example(C):
    verify(C)
    H=hessian(C,coords)
    A=H.extract([0,1,2,6],[0,1,2,6]).subs({v:0,u:0,Z:0})
    minors=[A.extract(i,j).det() for i in combinations(range(4),3) for j in combinations(range(4),3)]
    for l in (x,y,z):
        assert list(groebner(minors+[l-1],x,y,z,modulus=101)) == [1]
    for w in (X,Y,Z,3*X-Y):
        K=Matrix.hstack(*(H.diff(w) if w in coords else 3*H.diff(X)-H.diff(Y)).nullspace())
        def row(H):
            return Matrix([H[i,j]-H[j,i] for i,j in combinations(range(6),2)])
        def col(i,j):
            P=Matrix.zeros(6); P[i,j]=1
            return Matrix.vstack(*(row(K.T*H.diff(w)*K*P) for w in coords))
        M=Matrix.hstack(*(col(i,j) for i,j in product(range(6),repeat=2)))
        assert K.cols==6
        assert M.rank()==(34 if w in (X,Y) else 35)
        if w in (X,Y):
            assert M[:,6*3+3].is_zero_matrix

check_example(C)
check_example(C-1715*u*u*v+u*v)
print("Smoothness, commutator, Hessian and kernel checks passed.")
