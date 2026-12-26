"""Rational checks for tail-marginals.md, reusing the Split-Prefix enclosures."""

from contextlib import redirect_stdout
from fractions import Fraction as F
from io import StringIO
from math import factorial

with redirect_stdout(StringIO()):
    from check_split_prefix import D, J, L, U, bounds, cube, h, n


def cell(y):
    assert (n*y).denominator == 1
    return int(n*y)


def second(beta):
    # J(beta,beta) <= 9*(1-2*beta)^(5/3)/(10*beta^2).
    radicand = (1-2*beta)**5 * D**3
    c = cube(radicand)+1
    assert c**3 > radicand
    return F(9,10)*F(c,D)/beta**2


def verify(y, beta, low, high, supply, target, error, gap, ordinary):
    top = y if ordinary else beta
    bottom = 1-2*beta
    def root(x):
        c = cube(int(D**3*x*x))
        assert c**3 <= D**3*x*x < (c+1)**3
        return F(c,D)
    init = sum((root(top)*top**j - (root(bottom)+F(1,D))*bottom**j)
               /(2*j+F(4,3)) for j in range(3))
    assert init > supply
    k = (h*F(4999,10000))//y
    assert 1-F(L[k],D) > low and 1+F(U[k],D) < high
    assert 1/sum((24*beta)**j/factorial(j) for j in range(50)) < F(1,100000)
    Y = cell(y)
    mass = bounds((1,(1,1)),(F(1,3),J(Y)),(F(1,18),J(Y,Y)))[1]
    if ordinary:
        good = bounds((1,(1,1)),(-F(1,6),J(Y)),(F(1,72),J(Y,Y)))[0] - second(beta)/8
    else:
        good = bounds((1,(1,1)),(-F(1,6),J(cell(beta))))[0] - second(beta)/9
    assert good/mass > target
    excess = high * second(beta)/(4*low*supply) + F(1,100000)
    assert excess < error
    assert target - error - F(1,2) > gap
    print('y, beta, mesh index:',y,beta,k,
          'supply >', float(init), 'reference >',float(good/mass), 'error <',float(excess))



verify(F('.406'), F('.4999'), F('.006'), F('1.7'), F('.49'), F('.5009'), F('.0004'), F('.0004'), True)
verify(F('.39'), F('.495'), F('.131'), F('1.63'), F('.55'), F('.518'), F('.0097'), F('.008'), False)
verify(F('.38'), F('.493'), F('.203'), F('1.6'), F('.54'), F('.513'), F('.0115'), F('.001'), False)
