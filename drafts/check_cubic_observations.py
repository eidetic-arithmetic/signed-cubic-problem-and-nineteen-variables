"""Compute the exact translation-state count for second differences of a signed cubic.

Pass a JSON file whose rows are [integer coefficient, x1 exponent, ..., xn exponent]
and a positive modulus. With no arguments this checks the two benchmark cubics.
"""
import argparse
import json
from collections import Counter
from itertools import combinations_with_replacement, product
from math import gcd, prod
from pathlib import Path

from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form


def observation_counts(terms, modulus):
    if not terms or not isinstance(terms[0], list) or len(terms[0]) < 2 or modulus < 1:
        raise ValueError("supply coefficient/exponent rows, at least one variable and a positive modulus")
    n = len(terms[0]) - 1
    for row in terms:
        if (not isinstance(row, list) or len(row) != n+1 or any(type(z) is not int for z in row)
                or min(row[1:]) < 0 or sum(row[1:]) > 3):
            raise ValueError("input must describe an integer polynomial of total degree at most three")
    matrix = []
    for j,k in combinations_with_replacement(range(n), 2):
        line = []
        for i in range(n):
            counts = Counter((i,j,k))
            value = 0
            for coefficient, *degrees in terms:
                if sum(degrees) == 3 and all(degrees[h] >= s for h,s in counts.items()):
                    value += coefficient*prod(degrees[h]-d for h,s in counts.items() for d in range(s))
            line.append(value)
        matrix.append(line)
    normal = smith_normal_form(Matrix(matrix), domain=ZZ)
    factors = [int(abs(normal[i,i])) for i in range(n) if normal[i,i]]
    return factors, prod(modulus//gcd(modulus,s) for s in factors)


def verify():
    b3 = [[1,0,2,1],[1,0,1,2],[-6,3,0,0],[-1,2,0,0],[-1,0,0,0]]
    b5 = [[3,1,2,0],[-1,0,2,0],[1,1,0,2],[-1,3,0,0],[2,0,0,0]]
    for terms, wanted, size in ((b3,[2,2,36],81),(b5,[2,2,6],243)):
        assert observation_counts(terms,9) == (wanted,size)
        for m in (2,3,4,9):
            def f(x):
                return sum(row[0]*prod(a**b for a,b in zip(x,row[1:])) for row in terms)
            states = set()
            for x in product(range(m), repeat=3):
                at = f(x)
                first = [f(tuple(a+(h==i) for h,a in enumerate(x))) for i in range(3)]
                signature = []
                for j,k in combinations_with_replacement(range(3),2):
                    xx = tuple(a+(h==j)+(h==k) for h,a in enumerate(x))
                    signature.append((f(xx)-first[j]-first[k]+at)%m)
                states.add(tuple(signature))
            assert len(states) == observation_counts(terms,m)[1]
        print('Smith factors',wanted,'states mod 9:',size)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('file', type=Path, nargs='?')
    parser.add_argument('modulus', type=int, nargs='?')
    args = parser.parse_args()
    if args.file is None and args.modulus is None:
        verify()
    elif args.file is not None and args.modulus is not None:
        print(observation_counts(json.loads(args.file.read_text()),args.modulus))
    else:
        parser.error('supply both a coefficient file and a modulus')
