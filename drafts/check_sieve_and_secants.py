"""Exact finite checks for the trace progression and the instruction-boundary summaries."""
from collections import Counter
from functools import lru_cache
from itertools import product
from sympy import Matrix, Poly, diff, factorint, symbols

@lru_cache(None)
def good(q):
    assert q % 3 == 1
    return pow(2, (q-1)//3, q) == 1

def trace_window(limit):
    counts = Counter()
    for t in range(1, limit + 1):
        x = 98*t
        value = 27*x*(x+1) + 7
        assert value % 49 == 7
        h = value // 7
        factors = factorint(h)
        assert all(q not in (2,3,7) for q in factors)
        bad = [q for q in factors if not good(q)]
        if all(v == 1 for v in factors.values()) and len(factors) <= 2:
            assert len(bad) in (0,2)
            counts['P2 good' if not bad else 'P2 bad-bad'] += 1
            if len(factors) == 1: counts['prime'] += 1
        if not bad: counts['success at all primes'] += 1
        for bound in (100,1000,10000):
            if all(q > bound for q in bad): counts[f'small-prime survivors through {bound}'] += 1
    return counts

def run_word(word, start):
    a,b = start
    for step in word:
        if step=='a': a+=1
        if step=='b': b+=1
        if step=='A': a-=1
        if step=='B': b-=1
        if a<0 or b<0 or step=='0' and a or step=='1' and b: return None
    return a,b

def signature(word):
    shift=[0,0]; lower=[0,0]; fixed=[None,None]
    for step in word:
        i=0 if step in 'aA0' else 1
        if step in '01':
            required=-shift[i]
            if fixed[i] is not None and fixed[i]!=required: return None
            fixed[i]=required
        else:
            shift[i] += 1 if step.islower() else -1
            lower[i]=max(lower[i],-shift[i])
    if any(v is not None and v<l for v,l in zip(fixed,lower)): return None
    return shift,lower,fixed

def checked_words():
    for n in range(5):
        for word in product('aAbB01',repeat=n):
            data=signature(word)
            for start in product(range(5),repeat=2):
                result=None
                if data is not None:
                    shift,lower,fixed=data
                    if all(s>=l and (v is None or s==v) for s,l,v in zip(start,lower,fixed)):
                        result=tuple(s+v for s,v in zip(start,shift))
                assert result==run_word(word,start)
    print('All macro words through length four agree on starts in [0,4]^2.')

def checked_gram():
    n = 3
    v = symbols('v:3')
    y = symbols('y:6')
    z = symbols('z')
    coords = (*v, *y, z)
    Y = Matrix([[y[0],y[1],y[2]],[y[1],y[3],y[4]],[y[2],y[4],y[5]]])
    base = -2*(Matrix(v).T*Y*Matrix(v))[0]
    # One input and two report factors, plus arbitrary pure report cubics.
    top = base + v[1]*z*y[3] + v[0]*y[1]**2 + y[5]**3 + z**3
    polys = [Poly(diff(top, c), *coords) for c in coords]
    monomials = sorted(set().union(*(p.monoms() for p in polys)))
    rank = Matrix([[p.coeff_monomial(m) for m in monomials] for p in polys]).rank()
    assert rank >= n+len(y)
    print('The full-observation cubic in three inputs passes the mixed-rank bound.')

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--limit',type=int,default=30000)
    args=parser.parse_args()
    checked_words()
    checked_gram()
    for key,value in sorted(trace_window(args.limit).items()): print(f'{key}: {value}')
