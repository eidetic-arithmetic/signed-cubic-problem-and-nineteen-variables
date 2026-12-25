"""Exact controls for Section 61. Python 3, with SymPy for the identity."""
from itertools import product
from math import isqrt
from sympy import symbols, sqrt, expand

C, K = 10**6, 10**9
D = (2, 3, 6)


def twice_G(t, z, y):
    u, v, w = z
    return (2*sum(r**3-3*d*t*t*r for r,d in zip(z,D))
            +12*y*(u*v-t*w)+y*y*(9*u+4*v+w)+2*K*y**3)


def identity():
    t, y, p, q, r = symbols("t y p q r")
    alpha = tuple(map(sqrt, D))
    k = tuple(i/sqrt(6) for i in (3, 2, -1))
    h = p, q, r
    z = [t*a+v for a,v in zip(alpha, h)]
    excess = twice_G(t,z,y)+4*t**3*sum(a**3 for a in alpha)
    rhs = (3*t*sum(a*(v+l*y)**2 for a,v,l in zip(alpha,h,k))
           +K*y**3+sum(v**3 for v in h)+6*y*p*q
           +3*y**2*sum(l**2*v for l,v in zip(k,h)))
    assert expand(excess-2*rhs) == 0


def terminal(t, y):
    # Integer minimum of C*s^3+(y^2-t)*s through its real turning point.
    s = max(1, isqrt(max(0,t-y*y)//(3*C)))
    return min((C*j**3+(y*y-t)*j, j) for j in (s,s+1) if j<=t)


def certify(t, x, q):
    # One block, M=8. The test is y-q=0 with common shift 4q.
    # Candidate bound < min(t, 9*10^8*4^3) above the continuous
    # baseline 8*((C-A)t^3 + terminal(t,0)). Inequality (1) and
    # the large h bound exclude y>=4 and ||h||_infty >= 10:
    # for y<=3 the latter gives ||h+k*y||_infty >= 6 or large h.
    assert t > 1000 and q>=0
    floors = [isqrt(d*t*t) for d in D]
    zs = list(product(*(range(v-10,v+12) for v in floors)))
    by_y = []
    for y in range(4):
        best, z = min((twice_G(t,w,y),w) for w in zs)
        cost, s = terminal(t,y)
        by_y.append((8*(C*t**3+cost)+4*best, y, z, s))
    scale = 10**60
    a_upper = sum(2*d*(isqrt(d*scale**2)+1) for d in D)
    lower = 8*((C*scale-a_upper)*t**3+scale*terminal(t,0)[0])
    reports = []
    for parity in (0,1):
        pairs = [(v+4*q+(4*b*(y-q)+(2+parity)*abs(b)), (y,z,s,b))
                 for v,y,z,s in by_y for b in (0,1,-1)]
        val = min(v for v,_ in pairs)
        assert 0 <= val*scale-lower < 8*scale*min(t,9*10**8*4**3)
        opts = {w for v,w in pairs if v==val}
        assert {w[0] for w in opts} == {x}, opts
        reports.append((val,opts))
    assert reports[0][1] == reports[1][1]
    assert reports[1][0]-reports[0][0] == int(x != q)
    print("scale",t,"output",x,"input",q,"difference",int(x != q))


if __name__ == "__main__":
    identity()
    for x,t in enumerate([10000003115,10000004004,30000000580,50000001265]):
        certify(t,x,x)
        certify(t,x,x+1)
