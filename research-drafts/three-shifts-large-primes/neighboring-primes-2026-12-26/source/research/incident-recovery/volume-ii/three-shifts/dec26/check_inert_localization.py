"""Exact finite checks for inert-localization.md. No limiting prime means tested."""
from fractions import Fraction as F
from itertools import product
from math import isqrt, prod


def check_density():
    cases = 0
    for e in (F(0), F(2, 7)):
        c = 3 / (8-4*e)
        for states in product(((1, 1), (1, -e), (-2, -e)), repeat=3):
            u, y = zip(*states)
            D = 1+(3*c-1)*prod(u)-c*sum(y[i]*u[(i+1)%3]*u[(i+2)%3] for i in range(3))
            assert 0 <= D <= F(9, 4)
            if u == y == (1, 1, 1):
                assert D == 0
            cases += 1
    return cases


def check_extremizer():
    # Empty, heavy singleton 1, heavy singleton 2, two visible types.
    # Two distinct types in H and L allow arbitrary resolved pair readings.
    cases = 0
    for m in (F(3, 5), F(1), F(11, 8)):
        for ell in (F(1), F(2), F(5)):
            assert 3*m*m >= 1 and 3*m*ell >= 1
            p = 1/(1+m+ell)
            H = [0, F(1, 4), F(3, 4), 0, 0]
            L = [0, 0, 0, F(1, 7), F(6, 7)]
            I = range(5)
            base = [p*(int(i == 0)+m*H[i]+ell*L[i]) for i in I]
            delta = {}
            for a in product(I, repeat=3):
                delta[a] = p**3/3*sum(prod((L if i == k else H)[j]-int(j == 0)
                                            for i, j in enumerate(a)) for k in range(3))
                assert delta[a]+prod(base[j] for j in a) >= 0
            assert delta[0,0,0] == -p**3
            assert sum(map(abs, delta.values())) == 8*p**3
            for i,j in product(I, repeat=2):
                assert sum(delta[i,j,k] for k in I) == 0
            # One complete entry against every short-table atom at both others.
            state = lambda j: j if j > 2 else 0
            for i,r,s in product(I, (0,3,4), (0,3,4)):
                assert sum(delta[i,j,k] for j,k in product(I,repeat=2)
                           if (state(j),state(k)) == (r,s)) == 0
            cases += 1
    return cases


def cheb(k,x):
    a,b = F(1),x
    for _ in range(1,k):
        a,b = b,2*x*b-a
    return b


def check_observable():
    cases = 0
    for M in (5, 11, 23, 49, 88, 163, 311, 641):
        k = isqrt(4*M-1)+1
        norm = cheb(k,F(M+1,M-1))
        assert norm > 2
        for n in range(M+1):
            q = cheb(k,F(M+1-2*n,M-1))/norm
            assert q == 1 if n == 0 else abs(q) <= F(1,2)
            cases += 1
    return cases


def check_thresholds():
    # arctanh series for log 4, rational upper bounds on two cube roots.
    log4_lower = 4*sum(F(1,3)**(2*i+1)/(2*i+1) for i in range(5))
    b = F(1,4)
    m_lower = (log4_lower+(1-b)/3+(1-b*b)/9)/3
    assert 3*m_lower**2 > 1
    b = F(49,100)
    u,v = F(4,5),F(28,100)
    assert u**3 > 1-b and v**3 > 1-2*b
    assert u**2/2+u**5/(5*b)+v**5/(20*b*b) < F(1,2)


if __name__ == '__main__':
    check_thresholds()
    print("Both budget thresholds certified by rational bounds.")
    print("Endpoint density cases", check_density())
    print("Positive extremizers with exact pair and short-table laws", check_extremizer())
    print("Chebyshev values", check_observable())
