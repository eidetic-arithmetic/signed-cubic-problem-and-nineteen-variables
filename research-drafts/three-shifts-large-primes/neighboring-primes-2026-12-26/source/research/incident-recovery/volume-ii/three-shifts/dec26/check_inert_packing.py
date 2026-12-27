"""Verify both bounds in inert-packing.md with integer arithmetic.

The certificates are plain text. Neither optimization nor floating
point arithmetic is used to check them.
"""
from itertools import combinations_with_replacement, permutations
from pathlib import Path

UNIT = 10**18
GRID = 80000


def ceil_div(n, d):
    return (n+d-1)//d


def cube_root(n):
    """Integer part of the cube root, by monotone Newton iteration."""
    x = 1 << ceil_div(n.bit_length(), 3)
    while True:
        y = (2*x+n//(x*x))//3
        if y >= x:
            assert x**3 <= n < (x+1)**3
            return x
        x = y


def mass_bounds():
    """Brackets for UNIT times Z(x)=1/p_x on the grid x=i/GRID."""
    G, U = GRID, UNIT
    lo, hi = [0]*(G+1), [0]*(G+1)
    lo[G] = hi[G] = U
    for i in range(G-1, G//2-1, -1):
        a = G-i
        r = cube_root(U**3*a*a//G**2)
        # Horner on 0 <= a/G <= 1/2. Tail starting at 64 is <= 2^-63.
        l, u = 0, 2*U
        for j in reversed(range(64)):
            l = U//(3*j+2) + a*l//G
            u = ceil_div(U,3*j+2) + ceil_div(a*u,G)
        lo[i] = U+r*l//U
        hi[i] = U+ceil_div((r+1)*u,U)
    for i in range(G//2-1, 0, -1):
        # Use endpoints only on x >= 0.01, so both lookups have been computed.
        if i < G//100:
            break
        i0 = i*G//(G-i)
        i1 = ceil_div((i+1)*G,G-i-1)
        assert i < i0 <= i1 <= G
        # UNIT times (1-x)^(-1/3), rounded down.
        l = cube_root(U**3*G//(G-i-1))
        u = cube_root(U**3*G//(G-i)) + 1
        lo[i] = lo[i+1]+lo[i1]*l//(3*(i+1)*U)
        hi[i] = hi[i+1]+ceil_div(hi[i0]*u,3*i*U)
    return lo,hi


def bins(lo,hi,upper):
    if upper:
        # Upper endpoints i*1.19/80 for i=1,...,40, with last bin unbounded.
        step = GRID*119//8000
        assert step*8000 == GRID*119
        return [None]+[hi[i*step]-lo[(i+1)*step] for i in range(1,39)]+[hi[39*step]-UNIT]
    # Lower endpoints i*1.15/100 for i=1,...,50.
    step = GRID*115//10000
    assert step*10000 == GRID*115
    return [lo[i*step]-hi[(i+1)*step] for i in range(1,50)]+[lo[50*step]-UNIT]


def eligible(n, upper):
    for i,j,k in combinations_with_replacement(range(1,n+1),3):
        if i+j >= n+int(upper) and i+j+k >= 2*n+int(upper):
            yield (i,j,k)


def certificate(name):
    lines = Path(__file__).with_name(name).read_text().splitlines()
    out = {}
    for row in lines:
        if not row or row.startswith('#'):
            continue
        *key,value = map(int,row.split())
        assert tuple(key) not in out and value > 0
        out[tuple(key)] = value
    return out


def lower(weights):
    R = certificate('inert-packing-lower.txt')
    triples = set(eligible(50,False))
    assert R.keys() <= triples
    total = sum(R.values())
    # R[t] is the mass of one unordered triple, prior to normalization.
    # Test each ordered pair after symmetrization, clearing the factor six.
    usage = {}
    for t,v in R.items():
        for i,j,k in permutations(t):
            usage[i,j] = usage.get((i,j),0)+v
    assert min(weights) > 0
    for (i,j),x in usage.items():
        assert x*UNIT**2 <= 6*total*weights[i-1]*weights[j-1]
    print('Positive packing:',len(R),'triples, total',total,
          'with',len(usage),'ordered pairs checked.')


def upper(weights):
    y = certificate('inert-packing-upper.txt')
    assert all(2 <= i <= j <= 40 for i,j in y)
    count = 0
    for i,j,k in eligible(40,True):
        assert y.get((i,j),0)+y.get((i,k),0)+y.get((j,k),0) >= 10**9
        count += 1
    cost = 3*sum((1+(i!=j))*weights[i-1]*weights[j-1]*v
                 for (i,j),v in y.items())
    den = 10**9*UNIT**2
    assert cost*10**6 <= 987535*den
    print('Cover:',len(y),'pairs,',count,'triples, cost at most',
          ceil_div(cost*10**6,den),'/ 1000000.')


if __name__ == '__main__':
    lo,hi = mass_bounds()
    lower(bins(lo,hi,False))
    upper(bins(lo,hi,True))
