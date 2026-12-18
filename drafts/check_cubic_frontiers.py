"""Exact controls for the quartic-graph, split-fibre and five-cut arguments."""
from itertools import combinations, product

from sympy import Matrix, diff, expand, hessian, symbols
from jordan_check import pfaffian


def check_graphs():
    for weights, count in (((1,2,4),12), ((1,2,3,4),13)):
        terms = [v for v in product(range(4),repeat=len(weights)) if sum(v)<=3]
        image = {sum(a*b for a,b in zip(v,weights)) for v in terms}
        assert len(image) == count
        assert len(terms) - count == (8 if len(weights)==3 else 22)
    for u,w,z in ((2,4,16),(198,204,16)):
        assert (w-u*u)*z + (z-w*w)*(1-z) == 0
    assert 198**4 != 16


def check_split_fibre():
    A,B,C,t,a,y,k = symbols('A B C t a y k')
    Y = 2*A*t+B
    D = B**2-4*A*C
    assert expand(((Y+2*k*y)*(Y-2*k*y)-D).expand().subs(k**2,-a*A)
                  -4*A*(A*t*t+B*t+C+a*y*y)) == 0
    # A=-1, B=w1^2, C=w2+1. The sample has (U,V)=(1,5).
    assert (-1)*(-1)**2+1*(-1)+1+(-1)**2 == 0


def check_fifth_cut():
    edges = list(combinations(range(6),2))
    variables = symbols('v0:15')
    X = Matrix.zeros(6)
    for (i,j),v in zip(edges,variables):
        X[i,j],X[j,i] = v,-v
    # Normals e34+e56, e12, e13, e14, e15 (1-based).
    # The dual point has kernel <e1,e2>, and the remaining pivot is e16.
    normals = [X[2,3]+X[4,5], *(X[0,j] for j in range(1,5))]
    W = Matrix(normals).jacobian(variables).nullspace()
    block = [edges.index(pair) for pair in combinations((1,2,3,4),2)]
    assert Matrix.hstack(*W)[block,:].rank() == 6
    q = diff(pfaffian(X),X[0,5])
    assert hessian(q,[variables[j] for j in block]).rank() == 6
    # Split octonion Zorn matrices: y0=diag(1,0) projects onto the top row.
    # Its right annihilator consists precisely of lower rows, all null.
    z = symbols('z0:8')
    multiplication = Matrix([*z[:4],0,0,0,0]).jacobian(z)
    norm = z[0]*z[7]-sum(z[1+i]*z[4+i] for i in range(3))
    assert len(multiplication.nullspace()) == 4
    assert norm.subs(dict.fromkeys(z[:4],0)) == 0


if __name__ == '__main__':
    check_graphs()
    check_split_fibre()
    check_fifth_cut()
    print('Moment sections, Pell orbit seed and false point, split norm, both five-cut pivots verified.')
