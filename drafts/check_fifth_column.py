"""Exact group law on the (5,2) benchmark column, with the positive point as origin."""
from fractions import Fraction as R
from math import comb

coeff = [807,-1334,-489,840,325]
t0, e = R(-31,30), R(5989,180)
f = [sum(c*comb(j,4-i)*t0**(j-4+i) for j,c in enumerate(coeff) if j>=4-i) for i in range(5)]
assert f[4] == e**2
p = f[3]/(2*e)
q = (f[2]-p**2)/(2*e)
A, B = f[1]-2*p*q, f[0]-q**2
a2 = 4*p**2-16*e*q
a4 = 8*e*(4*p*A-8*e*B)
a6 = (8*e*A)**2
G = (R(0),-8*e*A)

def add(P,Q):
    if P is None: return Q
    if Q is None: return P
    x,y=P; X,Y=Q
    if x==X and y==-Y: return None
    slope = (3*x*x+2*a2*x+a4)/(2*y) if P==Q else (Y-y)/(X-x)
    xx = slope**2-a2-x-X
    return xx, slope*(x-xx)-y

def quartic(P):
    if P is None: return t0,e
    if P==G: return t0,-e
    x,y=P; X=x/(8*e); V=y/(8*e)
    if X: u=(V-2*p*X-A)/(4*e*X)
    else: u=-B/A
    t=t0+1/u
    z=(X-(e*u*u+p*u+q))/u**2
    assert z**2==sum(c*t**j for j,c in enumerate(coeff))
    return t,z

def vp(r,prime):
    def order(i):
        n=0
        while i%prime==0: n+=1; i//=prime
        return n
    return order(r.numerator)-order(r.denominator)

if __name__=='__main__':
    P=None
    for n in range(17):
        t,z=quartic(P)
        print(n,len(str(t.denominator)),*(vp(t,ell) for ell in (2,3,5)))
        P=add(P,G)

def local_certificate():
    twice = add(G,G)
    four = add(twice,twice)
    assert [vp(s,2) for s in (e,p,q,A,B,a2,a4,a6)] == [-2,0,0,4,2,3,4,10]
    assert [vp(s,5) for s in (e,p,q,A,B,a2,a4,a6)] == [-1,1,2,1,2,1,0,0]
    assert [vp(s,2) for s in twice] == [-4,-6]
    assert [vp(s,5) for s in four] == [-2,-3]
    mod5=lambda s:s.numerator*pow(s.denominator,-1,5)%5
    assert [mod5(s) for s in (a2,a4,a6,*twice)] == [0,3,4,4,0]
    assert mod5(5*quartic(twice)[0]) != 0
    triple = add(twice, G)
    assert all(vp(x,3)>=0 for x in (a2,a4,a6))
    assert [vp(x,3) for x in triple] == [-2,-3] and vp(quartic(twice)[0],3)==1
    print("Local disk certificates passed at 2, 3 and 5.")

if __name__=='__main__': local_certificate()
