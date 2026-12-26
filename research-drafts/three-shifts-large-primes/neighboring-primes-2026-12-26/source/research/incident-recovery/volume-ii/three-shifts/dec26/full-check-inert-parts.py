"""Outward rational estimates for the integrated beta law in full-inert-parts.md."""
from fractions import Fraction as F

a, b, g, r = map(F, ('.25', '.498', '.33', '.751'))
n = 512
k = 36
scale = 10**12
assert b < 2*g and 2*a+b == F('.998')
assert F('.2495') * 2 < F('.5')


def root(z):
    # z in [0,1]. Both endpoints returned outward.
    assert 0 <= z <= 1
    lo, hi = 0, scale+1
    while hi-lo > 1:
        v = (lo+hi)//2
        if v**3*z.denominator <= scale**3*z.numerator:
            lo = v
        else:
            hi = v
    return F(lo, scale), F(hi, scale)


def integrated(x, size, upper):
    # Integral of F(u/size) du for 0<=u<=x, omitting sqrt(3)/(2 pi).
    z = x/size
    assert 0 <= z < 1
    s, coef = 0, F(1)
    for j in range(k):
        s += coef*z**j*9/((3*j+1)*(3*j+4))
        coef *= F(3*j+1,3*j+3)
    if upper:
        s += z**k/(1-z)
    return x*root(z)[upper]*s


def check():
    width = (b-g)/n
    loss = 0
    for j in range(n):
        t = g+j*width
        loss += integrated(b-t, r-t, True)*width/(3*t)
    whole = integrated(b,r,False)-integrated(a,r,True)
    assert F('1.73205')**2 < 3
    lower = F('1.73205')/(2*F('3.141593'))*(whole-loss)/(b-a)
    print(float(lower), float(3*lower-2))
    assert 3*lower-2 > F('.0018')


if __name__ == '__main__':
    check()
