"""Exhaust a two-sided base interval using GNU factor and exact divisor tests."""
import argparse
from itertools import product, groupby
from math import isqrt, prod
from subprocess import run


def nvalue(t):
    return 6*t**3+t*t+1


def admissible(modulus):
    values = {y*z*(y+z) % modulus for y,z in product(range(modulus), repeat=2)}
    return {t for t in range(modulus) if nvalue(t) % modulus in values}


def census(bound, lower=-1):
    allowed = admissible(126)
    assert allowed == {5, 7, 25, 43, 61, 77, 95, 113}
    bases = [t for t in range(-bound, bound+1) if abs(t)>lower and t % 126 in allowed]
    counts = [0, 0]; hits = []
    for start in range(0, len(bases), 2048):
        batch = bases[start:start+2048]
        inputs = [abs(nvalue(t)) for t in batch]
        result = run(['factor'], input=''.join(f'{n}\n' for n in inputs),
                     text=True, capture_output=True, check=True)
        for t,n,line in zip(batch, inputs, result.stdout.splitlines(), strict=True):
            first, tail = line.split(':')
            factors = list(map(int,tail.split()))
            assert int(first) == n == prod(factors)
            divisors = [1]
            for p, group in groupby(factors):
                exps = [p**j for j in range(len(list(group))+1)]
                divisors = [a*e for a in divisors for e in exps if 2*(a*e)**3 <= n]
            counts[abs(t)>250000] += len(divisors)
            for a in divisors:
                delta = a*a + 4*(n//a)
                s = isqrt(delta)
                if s*s == delta and (s-a)%2 == 0:
                    b = (s-a)//2
                    assert a <= b and a*b*(a+b) == n
                    hits.append((t,a,b))
    print('lower exclusive',lower,'bound',bound,'admissible bases',len(bases),'pairs through 250000 and beyond',counts,'hits',hits)


if __name__ == '__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('bound',type=int,nargs='?',default=10000000)
    parser.add_argument('--lower-exclusive',type=int,default=-1)
    args=parser.parse_args()
    if not -1 <= args.lower_exclusive < args.bound:
        parser.error('the lower bound must be at least -1 and below the upper bound')
    census(args.bound,args.lower_exclusive)
