"""Rational outward checks for full-pascadi.md."""
from fractions import Fraction as F
from check_giant import D, N, h, cube, up, constants


def lower_at_cut():
    # Same bound and six alternating passes as check_giant.sieve(1).
    power = [cube(D**3 * i//h) for i in range(N+1)]
    upper = [D]*(N+1)
    lower = [D]*(N+1)
    c = constants(1)
    assert c > D*F(".9238")
    for i in range(1,N+1):
        upper[i] = up(D*D, c*cube(D**3*min(i,2*h)//(2*h))//D)-D
        if i >= 8*h:
            j = 3*i//(2*h)
            upper[i] = min(upper[i], up(300*D*100**j, 271**j-300*100**j))

    def apply(dst, src, first):
        z = 10**5*D*D*100**24//271**24+1
        for i in range(N-1,first-1,-1):
            z += (power[i+1]+1-power[i])*src[i-h]
            dst[i] = min(dst[i],up(z,power[i]))
    for _ in range(6):
        apply(lower,upper,h+1)
        apply(upper,lower,h)
        for i in range(1,h):
            upper[i] = min(upper[i],up((D+upper[h])*D,power[i])-D)
    return 1-F(lower[53*h//47],D)


def root6(x):
    lo, hi = 0, 2*D
    assert 0 <= x < 64
    while hi > lo + 1:
        mid = (lo+hi)//2
        if mid**6*x.denominator <= x.numerator*D**6:
            lo = mid
        else:
            hi = mid
    return F(lo,D)


def upper6(x):
    return root6(x)+F(1,D)


def margins():
    assert F("1.733")**2 > 3
    # C(-1/3)*C(1/3) = 3 sqrt(3)/(2 pi), C(-5/6)*C(5/6) = 3/(5 pi).
    assert 3*F("1.733")/(2*F("3.1415")*F(".9238")) < F(".896")
    w = F(".47")
    x = 1-w
    first = upper6(x**4)*(sum(x**j/(3*j+2) for j in range(40)) + x**40/(1-x))
    second = upper6((1-2*w)**10)/(20*w*w)
    failure = F(".896")*upper6(w*w)*(first+second)
    good = 3/(5*F("3.1416"))*root6(F(".265")**5*F(".49"))*sum(
        6*F(".49")**r/(6*r+1) for r in range(40))
    lower = lower_at_cut()
    print(float(lower),float(good),float(failure),float(lower*good-failure))
    assert lower > F(".833") and good > F(".369") and failure < F(".305")
    assert F(".833")*F(".369")-F(".305") > F(".0023")


def exponents():
    theta = F(7,64)
    assert (1-2*theta)/(12-28*theta) == F(25,286)
    assert (2-7*theta)/(6-14*theta) == F(79,286)
    assert (2-7*theta)/(14-28*theta) == F(79,700)
    for s,t in [(F(1,12),F(1,3)),(F(25,286),F(79,286)),(F(3,28),F(79,700))]:
        assert 2-s-2*t > 0
        assert F(".53")*(2-s)-F(".06")*t < F(".998")
    assert F(".998")+F(".0001")+15*F(".000001") < F(".999")
    assert 2*F(".4999")+4*F(".000001") < 1


if __name__ == "__main__":
    exponents()
    margins()
