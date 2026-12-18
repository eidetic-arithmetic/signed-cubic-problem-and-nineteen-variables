"""Exact algebra in Nineteen variables for the signed cubic problem."""
from sympy import Matrix, Rational as R, diag, expand, simplify, symbols

def rank_check():
    # Order the coordinates as (t,v,w); use a bordered form with arbitrary cross term.
    a,b,c,d,L = symbols("a b c d L")
    P=diag(1,2)
    S=Matrix([[a,b],[b,c]])
    matrix=Matrix([[3,1,2,d],[1,0,0,0],[2,0,a-L,b],[d,0,b,c-2*L]])
    assert expand(matrix.det()+(S-L*P).det())==0
    assert matrix.subs({a:1,b:0,c:2,d:4,L:1}).rank()==2

def shear_check():
    k=symbols("k")
    def h(z): return 3*z*z+2*z+8
    def shear(pt,s):
        l,b,z=pt
        return l, expand(b+6*z*s+3*l*s*s+2*s), expand(z+l*s)
    def dual(pt): return pt[1],pt[0],pt[2]
    seed=(1,8,0)
    d=R(1,2)
    l,b,z=shear(dual(shear(dual(shear(seed,-d)),k)),d)
    assert simplify(l*b-h(z))==0
    assert [v.subs(k,0) for v in (l,b,z)]==list(seed)
    assert simplify((z/l).limit(k, float('inf')))==d
    target=l*l-z*z-b
    assert simplify((target/l**2).limit(k,float('inf')))==1-d*d
    for step in (16*53*8,16*53*16):
        assert all((v.subs(k,step)-v0)%(16*53)==0 for v,v0 in zip((l,b,z),seed))

if __name__=="__main__":
    rank_check()
    shear_check()
    print("Pencil rank, affine shear, congruences and positive leading target verified.")
