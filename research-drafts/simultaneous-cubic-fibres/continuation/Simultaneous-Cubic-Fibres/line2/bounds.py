from fractions import Fraction as Q
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'advance'))
from certificate import upper, lower, D, mass, constant
m=mass(1,5)[1]
assert m*10**6 < 397656*D
for s,r,eps in [(10,1588,24),(12,1793,7),(14,1987,3),(16,2172,2)]:
    assert Q(r,1000)**3 > Q(s,5)**2
    u=upper(2,s)
    l=lower(2,s//2)
    v=3*Q(m,D)*Q(r,1000)*Q(u-l,D)
    assert v<Q(eps,1000)
    assert v<Q({10:23168,12:6918,14:2296,16:1105}[s],1000000)
    print(s,u,l, float(v))
c=constant(-1,False)
assert Q(c,D)**3/5>Q(14,100)
# r(3/4) and r(1/5) bounds from t=1-u
def bound(b,a,n):
    assert a**3<b**2
    return a*sum(b**j/(3*j+2) for j in range(n))
tail=bound(Q(1,4),Q(3968,10000),10)
wide=bound(Q(4,5),Q(8617,10000),40)
print(float(tail),float(wide))
assert tail>Q(22,100) and wide>Q(75,100)
assert Q(48,1000)<Q(22,100)**2
assert 3*Q(48,1000)*Q(14,100)*(1+Q(75,100))>Q(35,1000)
