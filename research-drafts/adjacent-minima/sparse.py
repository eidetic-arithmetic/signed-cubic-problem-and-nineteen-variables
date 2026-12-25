"""Sparse visits. Run next to construct.py. Integer arithmetic only."""
from math import isqrt
from construct import C, head, mul, sign_pair


def unit(S):
    """Binary search with squared powers for the same units as construct.py."""
    f = g = (1,0,0,0)
    for i,d,a,b,k in ((1,2,1,1,5),(2,3,2,1,5),(3,6,5,2,1)):
        def times(u,v):
            x,y = u
            r,s = v
            return x*r+d*y*s,x*s+y*r

        def fits(v):
            t = times(v,v)
            t = times(t,v)
            t = times(t,t)
            x,y = times(t,t)
            return sign_pair(x-target,y,d) <= 0

        target = S**k
        powers = []
        v = (a,b)
        while fits(v):
            powers.append(v)
            v = times(v,v)
        v = (1,0)
        for w in reversed(powers):
            z = times(v,w)
            if fits(z):
                v = z
        assert fits(v) and not fits(times(v,(a,b)))
        x,y = v
        m = x*x-d*y*y
        f = mul(f, tuple(x if j==0 else y if j==i else 0 for j in range(4)))
        g = mul(g, tuple(m*x if j==0 else -m*y if j==i else 0 for j in range(4)))
    assert mul(f,g)==(1,0,0,0)
    return f,g


def primes():
    p = 2
    while True:
        if all(p % j for j in range(2, isqrt(p)+1)):
            yield p
        p += 1


def shifted(S, x, terminal, powers):
    """Return None if any sufficient guard fails. D_j = 1/powers[j]."""
    assert S >= 10**96 and 0 <= x and x**12 <= S
    d, f, g, j = powers
    L = 10**30*S**5
    a,b,c = (isqrt(i*L**2) for i in (2,3,6))
    slope = C*L if terminal else C*L-2*(2*a+3*b+6*c)
    base = 3*slope*S*S + S*L//2
    T = base + S*L//(8*d)
    normal_den = (8*j) << (((S*S-1).bit_length()+2)//3)
    # Coefficients in the integral basis of the order, in units 1/(36 L).
    target = (36*T,
              18*a*T//L-9*c*x+18*L//(100000*f),
              12*b*T//L-4*c*x+12*L//(100000*g),
              6*c*T//L+c*x+6*b//(100000*f)+6*a//(100000*g)-6*L//normal_den)
    U, inv = unit(S)
    t,r,s,w = mul(U,tuple((v+18*L)//(36*L) for v in mul(target,inv)))
    z = 2*r,3*s,6*w
    if not (S <= t <= 4*C*S**2 and all(0 <= v <= 4*t for v in z)):
        return None

    def within(value, err, num, den):
        return 2*den*(value-err) >= num and den*(value+err) <= 2*num

    if not within(t*L-base,100*S**2,S*L,8*d):
        return None
    E = tuple(6*(L*v-root*t)+k*c*x
              for v,root,k in zip(z,(a,b,c),(3,2,-1)))
    err = 6*t+3*x
    if not all(within(v,err,6*L,100000*den) for v,den in zip(E,(f,g))):
        return None
    normal = b*E[0]+a*E[1]-L*E[2]
    bound = abs(E[0])+abs(E[1])+5*L*err
    if not within(normal,bound,6*L**2,normal_den):
        return None
    assert (max(map(abs,E))+err)*1000 <= 6*L
    assert (abs(normal)+bound)**3*S**2 <= (6*L**2)**3
    return t,z


def visit(outputs):
    R = S = max(10**96, *(x**12 for x in outputs))
    log = R.bit_length()-1
    ps = primes()
    blocks = []
    for x in reversed(outputs):
        # lambda = sqrt(p)/(32*ceil(sqrt(p))), assigned from the inside out.
        powers = [1 << (isqrt(p*log**2)//(32*(isqrt(p-1)+1)))
                  for p in (next(ps) for _ in range(4))]
        ans = shifted(S,x,not blocks,powers)
        t,z = ans if ans else head(S,x,not blocks)
        blocks.append((t,z,x,S,ans is not None))
        S = t
    return blocks[::-1]


if __name__ == '__main__':
    for X in (2**32,2**64):
        ys = [X,2,3,5,2*X,15]
        states = visit(ys)
        assert states[-1][3] == (2*X)**12
        assert all(a[3] == b[0] for a,b in zip(states,states[1:]))
        assert all(a[4] for a in states)
        print('outputs',ys,'shifted blocks',len(states),'outer bits',states[0][0].bit_length())
