"""Exact finite certificates and regression checks for the cubic-wall audit."""
from itertools import combinations_with_replacement, product
from math import comb, isqrt


def pell_point(m, k):
    a, b = 1, 0
    for _ in range(k):
        a, b = -b, a + 2*m*b
    assert a*a + 2*m*a*b + b*b == 1
    return a, b


def pell_rank(shared):
    """Integer evaluation rows reduced in F_101. Each pivot proves rational rank."""
    prime = 101
    n = 5 if shared else 6
    monomials = [word for degree in range(4)
                 for word in combinations_with_replacement(range(n), degree)]
    pivots = {}
    bound = comb(n+3, 3) - 2
    for m, j, k, l in product(range(2, 9), range(2, 9), range(1, 9), range(1, 9)):
        if shared and m != j:
            continue
        point = (m, *pell_point(m, k), *pell_point(j, l))
        if not shared:
            point += (j,)
        row = []
        for word in monomials:
            value = 1
            for i in word:
                value = value * point[i] % prime
            row.append(value)
        for i in range(len(row)):
            if row[i] == 0:
                continue
            if i not in pivots:
                inv = pow(row[i], -1, prime)
                pivots[i] = [x*inv % prime for x in row]
                break
            scale = row[i]
            row = [(x-scale*y) % prime for x, y in zip(row, pivots[i])]
        if len(pivots) == bound:
            return bound
    raise AssertionError(len(pivots))


def norm(t, v, w):
    # Multiplication columns in 1, eta, eta^2. eta^3=1+2eta-eta^2.
    a,b,c = t,w,v-w
    d,e,f = v,t+2*w,2*v-w
    g,h,i = w,v-w,t-v+3*w
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)


def tower(u, x, y, z):
    r = u*u-x, x*x-y, y*y-z
    coeff = (2*z+3*y+5*x+7*u+11, 3*z+5*y+7*x+11*u+13,
             5*z+7*y+11*x+13*u+17)
    return sum(i*j for i,j in zip(r,coeff))


def check_discriminant():
    # The identity has degree at most four in each variable.
    for u,x,y in product(range(6), repeat=3):
        r, s = u*u-x, x*x-y
        b = 2*r+3*s+5*y*y-(7*y+11*x+13*u+17)
        c = tower(u,x,y,0)
        delta = b*b+20*c
        q = 81*x*x+279*x+54*u*u+639*u+135*y*y+180*y+541
        slope = 180*(-27*u*u+1179*u+54*y*y+315*y+778)
        const = 20*(243*u**3+243*u*u*y+11637*u*u+3888*u*y*y+10044*u*y
                    +18459*u+972*y**3+2727*y*y+6822*y+4100)
        assert q*q-729*delta == slope*x+const


def check_trace():
    # P=T^3-z^3 protects honest trace; add a blind term honest at z=s.
    for t in range(1,5):
        v = (1,2*t,0,0)
        s = sum(i*i for i in v)
        p = (1-s)*(2*t+1)
        diagonal = (1-s)//2
        half = (s*s-1-p-2*diagonal**2)//2
        pairs = {a*a+b*b:(a,b) for a in range(isqrt(half)+1)
                 for b in range(isqrt(half-a*a)+1)}
        part = next(i for i in pairs if half-i in pairs)
        off = pairs[part]+pairs[half-part]
        assert 2*diagonal+s == 1
        assert 2*diagonal**2+2*sum(i*i for i in off)+1-s*s+p == 0


def check():
    check_discriminant()
    check_trace()
    for shared in [True, False]:
        print("Pell evaluation rank (shared=%s): %d" % (shared,pell_rank(shared)))
    assert {norm(*v) % 7 for v in product(range(7),repeat=3)} == {0,1,6}
    for p in (2,3,5,11,17,19):
        assert all(norm(*v)%p for v in product(range(p),repeat=3) if any(v))
    for c in range(-51,52,2):
        for k in (1,3,5):
            x=(c*k**3-1)//2
            assert (-3*c*k*k)**3-c == -4*c*(27*x*(x+1)+7)
    assert 54**3-6 == 138*7*163
    assert 380**3-2*19**3 == 67146*817
    assert (4+2+16+14)%4 == 0
    assert all((4*u**4+2*u*u+16*u+14)%5 for u in range(5))
    hits = []
    for x in range(2001):
        delta=9*x**4+62*x**3+227*x*x+222*x+289
        q=81*x*x+279*x+541
        assert q*q-729*delta == 40*(3501*x+2050)
        if isqrt(delta)**2 == delta:
            hits.append((x,isqrt(delta)))
    assert hits == [(0,17),(5,143)]
    for x,y,z in [(1,5,22),(15,18,444),(18,12,327),(40,4,964)]:
        assert tower(0,x,y,z)==0
    for u in range(1,25):
        for x,y,z in product(range(1,20),range(1,20),range(1,30)):
            if (u*u,x*x,y*y)!=(x,y,z) and tower(u,x,y,z)==0:
                print("Strictly positive false report:",(u,x,y,z))
                return
    raise AssertionError("missing positive witness")


if __name__ == "__main__":
    check()
