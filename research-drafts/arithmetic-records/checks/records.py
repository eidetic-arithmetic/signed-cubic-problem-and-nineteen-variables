"""Directed checks for What the last record reveals. Python 3.10+."""
from decimal import Decimal as R, getcontext
getcontext().prec = 50
D, J = 10**15, 20000
def root(n):
    if n == 0: return 0
    x = 1 << ((n.bit_length()+2)//3)
    while True:
        y = (2*x+n//(x*x))//3
        if y >= x:
            assert x**3 <= n < (x+1)**3
            return x
        x = y

def constant(a):
    # Bound log C(a/3) by the truncated Euler product and its tail.
    N = 100000
    v = sum((1+R(a)/(3*j)).ln()-R(a)/(3*j) for j in range(1,N+1))
    return (v-R(a*a)/(9*N)-R('1e-25')).exp()-R('1e-25'), (
        v+R('1e-25')).exp()+R('1e-25')

def ceil(n,d): return -(-n//d)
lo, hi = constant(-1)
b = root(4*D**3)
base = ceil(D*(int(D*hi)+1), b)
assert int(D*lo)*1000 > 560*(b+1)
assert base*1000 < 564*D
assert constant(1)[0] > R('.92384')
r = [root(D**3*i**2//J**2) for i in range(4*J+1)]
a = [D]*(4*J+1)
for j, limit in enumerate([382712,52427,949],1):
    H = [0]*(4*J+1)
    for i in range(j*J+1,4*J+1):
        t = i-J
        H[i] = H[i-1]+ceil(a[t]*(r[t]+1-r[t-1]),2*r[i-1])
    a = H
    assert base*a[-1]*10**6 < limit*D**2
    print(j,ceil(base*a[-1],D))

N = 100000
v = sum(R(1)/j for j in range(1,N+1))-R(N).ln()
g = 2*(v-R(1)/(2*N)).exp()
G = 2*(v-R(1)/(2*N+2)).exp()
assert g*R(3).ln()/4 > R('.97801')
low, high = R(0), R(0)
for j in range(2*J,4*J):
    x, y = R(j)/J, R(j+1)/J
    high += (y-1).ln()/x
    if j < 3*J:
        low += (x-1).ln()/y*(4/(1+y)).ln()
assert g*(R(4).ln()+low/J)/5 > R('.99701')
assert G*(1+high/J)/5 < R('1.00999')
assert g*R('2.868').ln()/R('3.868') > R('.97021')
from fractions import Fraction as F
a = F(33,1000)
y = [2*a,4*a]
mom = [F(1),F(1,3),F(5,18),F(17,54)]
poly = [1]
loss = 0
for c in [F(1,3),F(1,9),F(5,9)]:
    poly = [y[0]*u+y[1]*v for u,v in zip(poly+[0],[0]+poly)]
    loss += c*sum(u*v for u,v in zip(poly,mom))
assert F('.92384')*(1-loss) > F('.8871')
assert F('.9865')-2*F('.43609')/F('.8871') > F('.003')
# Parameter five. The same upper recurrence, with four possible factors.
b = root(5*D**3)
base = ceil(D*(int(D*hi)+1),b)
r = [root(D**3*i**2//J**2) for i in range(5*J+1)]
a = [D]*(5*J+1)
cost = 0
for j in range(1,5):
    H = [0]*(5*J+1)
    for i in range(j*J+1,5*J+1):
        t = i-J
        H[i] = H[i-1]+ceil(a[t]*(r[t]+1-r[t-1]),2*r[i-1])
    a = H
    cost += min(j,2)*base*a[-1]
assert cost*100000 < 55537*D**2
assert constant(2)[0] > R('.7538')
assert F('1.1603')**3 < F(5,4)**2
assert F('.0993')**3 > F(1,4)**5
assert F('.7538')*(F('1.1603')-F(2,5)*F('.0993')) > F('.844')
assert 2*F('.997')-3*F('.55537')/F('.844') > F('.019')
print('All comparisons passed.')
