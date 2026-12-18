"""Check the identities, exceptions and curvature of the signed quartic encoder."""
from itertools import product
import sympy as sp


def main():
    u, z, w, a, b, c, d = sp.symbols("u z w a b c d")
    coords = (u, z, w)
    family = (w-u**2)*(a*z+b) + (z-w**2)*(c*z+d)
    encoder = family.subs({a: 1, b: 1, c: 2, d: 1})
    assert sp.expand(encoder.subs({z: u**4, w: u**2})) == 0
    assert encoder.subs(z, -1) == w**2 + 1
    for i, j, v in product(range(-12, 13), range(-8, 90), range(-15, 16)):
        f = (v-i*i)*(j+1) + (j-v*v)*(2*j+1)
        strict = (v-i*i)*(j+2) + (j-v*v)*(2*j+3)
        graph = v == i*i and j == i**4
        assert (f == 0) == (graph or (i,j,v) == (0,0,1))
        assert (strict == 0) == graph
    t, p, q = sp.symbols("t p q")
    f = q*(t+1) + (t-p)*(2*t+1)
    assert sp.cancel((t+1)*(t*((p+1)/(t+1)-2) - (q-p)) + f) == 0
    h = sp.hessian(family, coords)
    cs = [h.diff(x) for x in coords]
    def entry(i, j):
        return sp.factor((cs[i]*h.adjugate()*cs[j] - cs[j]*h.adjugate()*cs[i])[i,j])
    assert sp.simplify(entry(0,2) - 16*a*c*(a*z+b)*(c*z+d)) == 0
    assert sp.simplify(entry(0,1).subs(c,0) - 4*a**4) == 0
    assert sp.simplify(entry(1,2).subs(a,0) - 16*b*c**3) == 0
    flat = u**2*z + u*w**2
    hh = sp.hessian(flat, coords)
    assert hh.det() == -8*u**3
    for i,j in [(0,1),(0,2),(1,2)]:
        cij = hh.diff(coords[i])*hh.adjugate()*hh.diff(coords[j])
        assert (cij-cij.T).applyfunc(sp.expand) == sp.zeros(3)
    i,j,v,r = 0,2,1,-1
    assert (j+1)*(v-i*i) + (2*j+1)*(r-v*v) + (3*j+1)*(j-r*r) == 0 and j != i**8
    print("75,950 input/output/witness triples checked for each encoder; symbolic checks passed.")


if __name__ == "__main__":
    main()
