"""Exact arithmetic checks for the band estimate. No input files required."""

from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import gcd, lcm
from random import Random

def crt(r,s,a,b):
    assert gcd(a,b)==1
    return (r+a*((s-r)*pow(a,-1,b)%b))%(a*b)

def exponent_checks():
    assert F('.669')>F('1.002')*2/3
    assert 2*F('.669')+F('.00001')<F('1.34')
    assert 2*(F('.49')-F('.06'))-F('.0021')>F('.84')
    assert F('.82')/3+F('.002')<F('.276')
    assert F('.276')+F('.05')<F('.33')
    assert F('.043')+F('.002')<F('.05')
    assert (F('.522')+F('.043'))/2-F('.33')<-F('.043')
    assert (F('.043')-F('.52'))/2<-F('.043')
    assert F('.043')/16>F('.0026')>F('.002')+100*F('.000001')
    assert F('.26')*6>F('1.34')
    assert F('.26')+F(1,40)<F('.33')
    assert F(1,10*2**12)>F(1,10**5)
    assert F('1.002')*7/20+F('.501')/4+F('.0001')<F('.477')
    assert F('1.002')*3/8+F('.501')/8+F('.0001')<F('.477')
    assert F('.477')+F('.00002')+F('.01')<F('.499')

def phases():
    rng=Random(12345)
    primes=[17,23,29,41,47,53,59,71,83,89]
    for _ in range(5000):
        i,j,l=rng.sample(range(3),3)
        d0=108*rng.choice([1,7,13,91])
        w=crt(3,rng.randrange(d0//108),108,d0//108)
        h=rng.choice([-109,-2,-1,1,2,7,17,31,41])
        a=rng.choice(primes[:2])
        def draw():
            b=1
            r=w-i
            ps=rng.sample(primes[2:],rng.randrange(1,5))
            for q in ps:
                r=crt(r,rng.choice([j,l])-i,d0*b,q)
                b*=q
            t=(i+a*(r*pow(a,-1,b*d0)%(b*d0)))%(a*b*d0)
            assert (t-i)%a==0 and (t-w)%d0==0
            assert all(t%q in (j,l) for q in ps)
            assert (F(t,a*b*d0)-F(i,a*b*d0)-F(r*pow(a,-1,b*d0),b*d0))%1==0
            if len(ps)==1:
                s=r%b if r%b<=2 else r%b-b
                u=(r-s)//b
                assert (F(h*r*pow(a,-1,b*d0),b*d0)-F(h*s*pow(a,-1,b*d0),b*d0)-F(h*u*pow(a,-1,d0),d0))%1==0
            return b,r,set(ps)
        b,r,ps=draw()
        bp,rp,psp=draw()
        Q=d0*lcm(b,bp)
        c=h*(r*(Q//(d0*b))-rp*(Q//(d0*bp)))
        assert all(c%q for q in ps^psp if h%q)
        assert (F(h*r*pow(a,-1,b*d0),b*d0)-F(h*rp*pow(a,-1,bp*d0),bp*d0)-F(c*pow(a,-1,Q),Q))%1==0
    return 5000

def shifts():
    count=0
    for p in (5,7,11):
        steps=(13,17,19)
        totals={pair:0 for pair in combinations(range(8),2)}
        for h in product(range(p),repeat=3):
            u=[sum(a*b*c for a,b,c in zip(mask,steps,h))%p for mask in product(range(2),repeat=3)]
            for pair in totals:
                i,j=pair
                totals[pair]+=u[i]==u[j]
            count+=1
        assert all(z==p*p for z in totals.values())
    return count

if __name__=='__main__':
    exponent_checks()
    print('All exponent margins verified.',phases(),'CRT and phase cases,',shifts(),'shift triples.')
