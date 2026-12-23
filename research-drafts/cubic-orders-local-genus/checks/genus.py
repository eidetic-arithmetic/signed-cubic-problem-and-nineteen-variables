"""The index-43 orders and the finite part of the global unit argument."""
from itertools import product
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Assertions required")


def norm(t):
    a,b,c = t
    return a**3+2*b**3+4*c**3-6*a*b*c


lo,hi = Q(12599,10000),Q(126,100)
assert lo**3<2<hi**3
assert 1+hi+hi**2<4
in_interval = []
for t in product(range(-1,2),repeat=3):
    if norm(t)!=1:
        continue
    a,b,c = t
    lower = a+min(b*lo,b*hi)+min(c*lo**2,c*hi**2)
    upper = a+max(b*lo,b*hi)+max(c*lo**2,c*hi**2)
    if t==(1,1,1) or upper<1 or lower>=1+hi+hi**2:
        continue
    assert t==(1,0,0)
    in_interval.append(t)
assert in_interval==[(1,0,0)]
roots = [r for r in range(43) if (r**3-2)%43==0]
assert roots==[20,32,34]
for r in roots:
    i,j = [x for x in roots if x!=r]
    assert (i+j+r)%43==0
    assert all(((x-r*y)%43==0)==((x*i+y*i*i-x*j-y*j*j)%43==0)
               for x,y in product(range(43),repeat=2))
assert norm((3,2,0))==43 and (3+2*20)%43==0
g = (-9,1,5)
assert norm(g)==43
assert [r for r in roots if (-9+r+5*r*r)%43==0]==[34]
s = []
a,b,c = g
for j in range(30):
    s.append(c%31)
    a,b,c = (2*c-a)%31,(a-b)%31,(b-c)%31
assert (a,b,c)==tuple(v%31 for v in g)
assert 0 not in s
print("orders r=20 and r=34, discriminant", -108*43**2)
print("third coordinate modulo 31, one period",s)
# Local input to the distribution argument. Direct enumeration, with
# the prime-square lifts counted in the defining congruence order.

from math import prod
for q in [31,43]:
    roots=[i for i in range(q) if (i**3-2)%q==0]
    assert len(roots)==3
    primitive=[(x,y) for x,y in product(range(q),repeat=2) if x or y]
    vanishing=[(x,y) for x,y in primitive if (x**3-2*y**3)%q==0]
    assert len(vanishing)==3*(q-1)
    lift=sum(((x+i*q)**3-2*(y+j*q)**3)%(q*q)==0
             for x,y in vanishing for i,j in product(range(q), repeat=2))
    assert lift==3*(q-1)*q
# In a cyclic field three conjugate positions act by common translation.
# For every subset switch along the same automorphism, retaining the
# others. The least multiplier gives at most two subsets per value.
primes=[2,3,5,7,11,13,17,19]
for k in range(1,len(primes)+1):
    minima={}
    for word in product(range(2),repeat=k):
        least=min(prod(q for q,x in zip(primes,word) if x!=a) for a in range(3))
        minima.setdefault(least,[]).append(word)
    assert max(map(len,minima.values()))<=2
    assert len(minima)>=2**(k-1)
print("primitive lines and lifts at 31,43 and cyclic switch minima through 8 positions pass")
