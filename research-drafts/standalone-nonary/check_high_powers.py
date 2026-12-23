"""Exact low-dimensional tests of the two complete-sum identities in §4."""
from itertools import product
from math import gcd


def vanishes(hist, p):
    # Divisibility by Phi_(p^e) = sum_j X^(j p^(e-1)).
    step = len(hist)//p
    return hist[:-step] == hist[step:]


def taylor(p, e, coeff, v, twist):
    a = (e+1)//3
    A, T, q = p**a, p**(e-2*a), p**e
    assert gcd(twist, q) == 1
    b, c, l, r = coeff

    def f(x):
        return ((b*x+c)*x+l)*x+r

    # Direct complete sum, evaluating the unit scalar sum by Ramanujan.
    diff = [0]*q
    for x in range(q):
        diff[twist*v*x % q] += q*(f(x)%q == 0)-(q//p)*(f(x)%(q//p) == 0)
    excluded = 0
    for y in range(A):
        if f(y)%A:
            continue
        g, H = 3*b*y*y+2*c*y+l, 6*b*y+2*c
        for beta in range(A*T):
            if beta%p == 0 or (beta*g+twist*v)%A:
                continue
            d = (beta*g+twist*v)//A
            inner = [0]*T
            for z in range(T):
                phase = d*z+beta*(H//2*z*z+A*b*z**3)
                inner[phase%T] += 1
                diff[(beta*f(y)+twist*v*y+A*A*phase)%q] -= A*A
            if p>2 and T>=p*p and H%p == g%p == 0 and d%p:
                assert vanishes(inner, p)
                excluded += 1
            if p>2 and T == p*A:
                for w in range(p):
                    if (d+beta*H*w)%gcd(p*H, A):
                        hist = [0]*A
                        for x in range(A):
                            hist[((d+beta*H*w)*x+beta*p*(H//2)*x*x)%A] += 1
                        assert vanishes(hist, p)
    assert vanishes(diff, p), (p,e,coeff,v,twist)
    return excluded


def mixed(c, b, scalar, W):
    # f is the directional derivative of a translated and scaled binary cubic.
    m = c//b
    assert c == b*m and gcd(scalar,c) == 1

    def f(x,y):
        X, Y = 1+W*x, 2+W*y
        return scalar*W*(X*X+3*X*Y*2+3*Y*Y)

    count = 0
    for i,j in product(range(m), repeat=2):
        hist = [0]*c
        for x,y in product(range(c), repeat=2):
            hist[(f(x+b*i,y+b*j)-f(x,y))%c] += 1
        step = gcd(c,b*W**3*(2*i+6*j),b*W**3*(6*i+6*j))
        offset = f(b*i,b*j)-f(0,0)
        # Each element of the affine image occurs equally often.
        assert all(n == (c*step if (k-offset)%step == 0 else 0)
                   for k,n in enumerate(hist))
        count += 1
    return count


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    tests = rejected = 0
    for p,e,pol in product((2,3,5),range(3,7),
                           ((1,0,0,0),(1,1,0,0),(1,0,-1,0),(1,3,3,1))):
        for v,unit in product((0,1,p,-p,p**((e+1)//3)),(1,-1,p+1)):
            rejected += taylor(p,e,pol,v,unit)
            tests += 1
    assert rejected
    shifts = sum(mixed(c,b,s,W) for c,b in ((4,2),(9,3),(12,2),(36,6))
                 for s,W in product((1,-1,5),(1,2,3)))
    print(tests,"Taylor cases,",rejected,"excluded inner sums,",shifts,"quadratic shifts passed.")
