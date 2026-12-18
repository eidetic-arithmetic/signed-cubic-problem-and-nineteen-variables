"""Exact pivot and lattice identities used in the Jordan-norm section."""
from itertools import combinations
from sympy import Matrix, diff, expand, hessian, symbols


def pfaffian(entries):
    size = entries.rows
    if size == 0:
        return 1
    result = 0
    for j in range(1, size):
        keep = [i for i in range(1, size) if i != j]
        result += (-1)**(j+1)*entries[0, j]*pfaffian(entries.extract(keep, keep))
    return expand(result)


def jordan_pivots():
    edges = list(combinations(range(6), 2))
    entries = symbols("a0:15")
    A = Matrix.zeros(6)
    for (i,j), value in zip(edges, entries):
        A[i,j], A[j,i] = value, -value
    P = pfaffian(A)
    block = A[2:,2:]
    Q = pfaffian(block)
    block_vars = [A[i,j] for i,j in edges if i >= 2]
    assert expand(diff(P, A[0,1])-Q) == 0
    assert P.subs(dict.fromkeys(block_vars,0)) == 0
    assert hessian(Q,block_vars).rank() == 6
    B = Q.subs(A[2,3],A[4,5])
    assert hessian(B,[v for v in block_vars if v != A[2,3]]).rank() == 5
    # Four arbitrary affine equations solved in the other four star entries.
    star_conditions = {A[0,j]:A[1,j]+A[2,3]+j for j in range(2,6)}
    cut = expand(P.subs(star_conditions))
    assert expand(diff(cut,A[0,1])-Q) == 0
    assert cut.subs(dict.fromkeys(block_vars,0)) == 0
    # A transverse 5-plane through a rank-one direction in M_3.
    h,b,c,d,e = symbols("h b c d e")
    M = Matrix([[h,b+c,d-e],[b+2*d,b,c],[c-e,d,e]])
    cubic = expand(M.det())
    assert diff(cubic,h) == b*e-c*d
    assert cubic.subs({b:0,c:0,d:0,e:0}) == 0
    assert hessian(diff(cubic,h),(b,c,d,e)).rank() == 4
    # Split Albert diagonal pivot, using four hyperbolic pairs for its norm.
    x = symbols("x0:8")
    norm = sum(x[i]*x[i+4] for i in range(4))
    pivot = b*c-norm
    assert hessian(pivot,(b,c,*x)).rank() == 10
    # A nondegenerate ternary section of the norm leaves rank five.
    y1,y2,y3 = symbols("y1 y2 y3")
    section = dict(zip(x,(y1,y2,y3,0,y1,y2,y3,0)))
    assert hessian(pivot.subs(section),(b,c,y1,y2,y3)).rank() == 5
    # Three independent rank-three pivots with a nonzero constant offset.
    d0, u, v = symbols("d0 u v")
    reduced_pf = Q.subs(dict(zip(block_vars, (u, d0, 1, 1, -d0, v))))
    assert expand(reduced_pf - (u*v + d0**2 + 1)) == 0
    reduced_det = Matrix([[d0+1,u],[v,d0-1]]).det()
    assert expand(reduced_det - (d0**2 - u*v - 1)) == 0
    xsection = dict(zip(x,(d0,1,0,0,d0,1,0,0)))
    reduced_albert = pivot.subs(xsection).subs({b:u,c:v})
    assert expand(reduced_albert - (u*v - d0**2 - 1)) == 0
    for denominator in (reduced_pf, reduced_det, reduced_albert):
        assert hessian(denominator, (u,v,d0)).rank() == 3
        assert denominator.subs({u:0,v:0,d0:0}) in {-1,1}
    print("Pfaffian, determinant and Albert pivots verified, including three shifted ternary sections.")



if __name__ == "__main__":
    jordan_pivots()
