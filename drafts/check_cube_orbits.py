"""Projective integral cubes in the positive ideal orientation sector, -B <= D < 0."""
import argparse
import csv
from itertools import product
from math import gcd, isqrt
from pathlib import Path
from functools import lru_cache

from sympy import Matrix, Rational
from sympy.matrices.normalforms import hermite_normal_form


def reduced_forms(D,primitive=True):
    for a in range(1, isqrt((-D) // 3) + 1):
        for b in range(-a, a + 1):
            c, rem = divmod(b*b - D, 4*a)
            if rem or c < a or (primitive and gcd(a, b, c) != 1):
                continue
            if b < 0 and (abs(b) == a or a == c):
                continue
            yield a, b, c


def fundamental(D):
    # Remove exactly the square of the conductor.
    for f in range(isqrt(abs(D)), 0, -1):
        if D % (f*f) == 0 and D // (f*f) % 4 in (0, 1):
            return f, D // (f*f)
    raise ArithmeticError(D)


def cube(D, first, second):
    tr = D % 2
    norm = (tr*tr - D) // 4

    def mul(x, y):
        a, b = x
        c, d = y
        return (a*c - norm*b*d, a*d + b*c + tr*b*d)

    def basis(form):
        a, b, _ = form
        return [(a, 0), ((-b-tr)//2, 1)]

    I, J = basis(first), basis(second)
    prod_basis = hermite_normal_form(Matrix([mul(x,y) for x,y in product(I,J)]).T)
    index = prod_basis.det()
    assert index == first[0] * second[0]
    # Conjugate the product and restore positive orientation.
    K = []
    for j in (0, 1):
        a, b = prod_basis[:,j]
        sign = (-1)**j
        K.append((sign*(a+tr*b)/index, -sign*b/index))
    entries = [mul(mul(x,y),z)[1] for x,y,z in product(I,J,K)]
    assert all(Rational(e).q == 1 for e in entries)
    entries = list(map(int, entries))
    for axis in range(3):
        slices = [[], []]
        for bits, e in zip(product(range(2), repeat=3), entries):
            slices[bits[axis]].append(e)
        a,b,c,d = slices[0]
        e,f,g,h = slices[1]
        A, B, C = a*d-b*c, a*h+d*e-b*g-c*f, e*h-f*g
        assert B*B-4*A*C == D and gcd(A,B,C) == 1
    return entries


def census(bound, filename=None):
    rows = []
    for D in range(-bound, 0):
        if D % 4 not in (0, 1):
            continue
        f, D0 = fundamental(D)
        omega1 = gcd(2,D)
        maximal1 = gcd(2,D0)
        h1 = [f*gcd(f,j) for j in (maximal1, abs(D0)//maximal1)]
        for I,J in product(reduced_forms(D), repeat=2):
            entries = cube(D,I,J)
            rows.append((D,f,I,J,entries,omega1,abs(D)//omega1,abs(D),*h1))
    if filename:
        with Path(filename).open('w', newline='') as out:
            writer = csv.writer(out)
            writer.writerow(('D','conductor','I','J','cube','omega_s1','omega_s2',
                             'trace_dual_index','relative_h1_s1','relative_h1_s2'))
            writer.writerows(rows)
    assert bound < 23 or sum(r[0] == -23 for r in rows) == 9
    print(len({r[0] for r in rows}), 'orders;', len(rows), 'ordered projective orbits;',
          sum(r[1] > 1 for r in rows), 'over nonmaximal orders')
    return rows



def face_forms(entries):
    """Three forms -det(X*A + Y*B), in tensor-axis order."""
    forms = []
    for axis in range(3):
        s0, s1 = ([], [])
        for bits, e in zip(product(range(2), repeat=3), entries):
            (s0,s1)[bits[axis]].append(e)
        a,b,c,d = s0
        e,f,g,h = s1
        forms.append((b*c-a*d, b*g+c*f-a*h-d*e, f*g-e*h))
    return tuple(forms)


@lru_cache(None)
def automorphisms(form):
    A,B,C = form
    def vectors(length):
        limit_x, limit_y = isqrt(2*length//A), isqrt(2*length//C)
        return [(x,y) for x in range(-limit_x,limit_x+1)
                for y in range(-limit_y,limit_y+1) if A*x*x+B*x*y+C*y*y == length]
    return [((x,y),(z,t)) for (x,y),(z,t) in product(vectors(A),vectors(C))
            if x*t-y*z==1 and 2*A*x*z+B*(x*t+y*z)+2*C*y*t==B]


def canonical(entries, forms):
    """Quotient the simultaneous Gauss-reduced representatives by their stabilizers."""
    values = {entries}
    for axis, form in enumerate(forms):
        step = 1 << (2-axis)
        expanded = set()
        for v,cols in product(values,automorphisms(form)):
            out = list(v)
            for j in range(8):
                if j & step:
                    continue
                x,y = v[j],v[j+step]
                out[j],out[j+step] = (s*x+t*y for s,t in cols)
            expanded.add(tuple(out))
        values = expanded
    return min(values)


def recover(a,e,triple):
    (A,B,C),(E,F,G),(H,J,K)=triple
    cn,bn=2*e*A-a*(B-F),2*e*A-a*(B-J)
    if cn%(2*E) or bn%(2*H):
        return None
    c,b=cn//(2*E),bn//(2*H)
    if a:
        nums=(b*c-A,b*e-E,c*e-H)
        if any(v%a for v in nums):
            return None
        d,f,g=(v//a for v in nums)
        hn=b*g+c*f-e*d-B
        if hn%a:
            return None
        h=hn//a
    else:
        if (b*c,b*e,c*e)!=(A,E,H):
            return None
        if (F+J)%(2*e) or (B+J)%(2*c) or (B+F)%(2*b):
            return None
        d,f,g=(F+J)//(2*e),(B+J)//(2*c),(B+F)//(2*b)
        if (f*g-C)%e:
            return None
        h=(f*g-C)//e
    cube=(a,b,c,d,e,f,g,h)
    return cube if face_forms(cube)==triple else None


def reduced_cubes(D, forms):
    (A,B,C),(E,F,G),(H,J,K) = forms
    max_a = isqrt(4*A*E*H//abs(D))
    max_e = isqrt(4*C*E*H//abs(D))
    found = set()
    for a in range(0, max_a+1):  # Negating the cube is a proper equivalence.
        for e in range(-max_e,max_e+1):
            entries=recover(a,e,forms)
            if entries:
                found.add(canonical(entries,forms))
    return found


def full_census(bound,filename=None, all_signs=False):
    total = projective = 0
    output = Path(filename).open('w', newline='') if filename else None
    try:
        writer = csv.writer(output) if output else None
        if writer:
            writer.writerow(('D','Q1','Q2','Q3','cube','projective','conductor',
                             'gluing_s1','gluing_s2','omega_s1','omega_s2','trace_dual_index',
                             'relative_h1_s1','relative_h1_s2'))
        for D in range(-bound,0):
            if D%4 not in (0,1):
                continue
            forms = list(reduced_forms(D,primitive=False))
            proper = 0
            f,D0 = fundamental(D)
            omega1, delta1 = gcd(2,D),gcd(2,D0)
            for triple in product(forms,repeat=3):
                cubes=reduced_cubes(D,triple)
                is_projective=all(gcd(*q)==1 for q in triple)
                total+=len(cubes)
                if is_projective:
                    proper+=len(cubes)
                if writer:
                    for v in sorted(cubes):
                        sectors=[v]
                        if all_signs:
                            for axis in range(3):
                                mask=1<<(2-axis)
                                sectors.append(tuple(x if j&mask else -x for j,x in enumerate(v)))
                        for rep in sectors:
                            writer.writerow((D,*face_forms(rep),rep,is_projective,f,1,f,omega1,
                                             abs(D)//omega1,abs(D),f*gcd(f,delta1),
                                             f*gcd(f,abs(D0)//delta1)))
            assert proper==len(list(reduced_forms(D)))**2,(D,proper)
            projective+=proper
    finally:
        if output:
            output.close()
    print('Positive sector:',total,'proper orbits;',projective,'projective;',
          total-projective,'nonprojective. All sign sectors:',4*total)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--bound', type=int, default=200)
    ap.add_argument('--csv')
    ap.add_argument('--all-orbits',action='store_true')
    ap.add_argument('--all-signs',action='store_true',help='write all four definite sign sectors')
    args = ap.parse_args()
    if args.all_orbits or args.all_signs:
        full_census(args.bound,args.csv,args.all_signs)
    else:
        census(args.bound,args.csv)
