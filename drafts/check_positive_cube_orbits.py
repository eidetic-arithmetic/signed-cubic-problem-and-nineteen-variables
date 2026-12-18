"""Proper integral cube orbits at positive discriminant, including split and imprimitive cubes."""
import argparse
from functools import lru_cache
from itertools import product
from math import gcd, isqrt
from sympy import gcdex, divisors
from sympy.solvers.diophantine.diophantine import diop_DN
from check_cube_orbits import recover, fundamental


@lru_cache(None)
def unit(D):
    if isqrt(D)**2==D:
        return None
    r,s=diop_DN(D,1)[0]
    return int(r),int(s)


@lru_cache(None)
def vectors(form,target):
    """Representatives for Q(x,y)=target up to a known subgroup of proper automorphisms."""
    A,B,C=form
    D=B*B-4*A*C
    c=4*A*target
    solutions=set()
    if unit(D) is None:
        d=isqrt(D)
        for v in divisors(c):
            w=c//v
            if (w+v)%2==0 and (w-v)%(2*d)==0:
                solutions.add(((w+v)//2,(w-v)//(2*d)))
    else:
        r,s=unit(D)
        # For alpha=U+y sqrt(D)>0, choose its unit translate nearest sqrt(c)
        # on the log scale. Then |y| <= sqrt(c*(2*r+1)/D).
        limit=isqrt(c*(2*r+1)//D)
        if limit<=3000:
            for y in range(-limit,limit+1):
                v=c+D*y*y
                U=isqrt(v)
                if U*U==v:
                    solutions.add((U,y))
        else:
            # LMM gives representatives modulo the Pell unit. Its action on
            # (U,y) preserves U == B*y modulo 2*A; include both conjugates.
            for U,y in diop_DN(D,c):
                for sign in (1,-1):
                    solutions.add((abs(int(U)),sign*int(y)))
    return tuple(((U-B*y)//(2*A),y) for U,y in sorted(solutions) if (U-B*y)%(2*A)==0)


def equivalences(form,target):
    A,B,C=form
    E,F,G=target
    for x,y in vectors(form,E):
        if gcd(x,y)!=1:
            continue
        h,j,_=gcdex(x,y)
        z,t=-int(j),int(h)
        mid=2*A*x*z+B*(x*t+y*z)+2*C*y*t
        k,rem=divmod(F-mid,2*E)
        if rem==0:
            yield ((x,y),(z+k*x,t+k*y))


@lru_cache(None)
def proper_forms(D):
    classes=[]
    for A in range(1,isqrt(D)+3):
        for B in range(-A+1,A+1):
            C,rem=divmod(B*B-D,4*A)
            if rem:
                continue
            f=(A,B,C)
            if all(next(equivalences(q,f),None) is None for q in classes):
                classes.append(f)
    return tuple(classes)


def action(cube,axis,cols):
    out=list(cube)
    stride=1<<(2-axis)
    for j in range(8):
        if not j&stride:
            x,y=cube[j],cube[j+stride]
            out[j],out[j+stride]=(a*x+b*y for a,b in cols)
    return tuple(out)


@lru_cache(None)
def unit_matrix(form):
    A,B,C=form
    eps=unit(B*B-4*A*C)
    if eps is None:
        return None
    r,s=eps
    return ((r-B*s,2*A*s),(-2*C*s,r+B*s))


def normalize(cube,form):
    A,B,_=form
    def coord(v):
        return 2*A*v[4]-B*v[0],-v[0]
    if coord(cube)[0]<0:
        cube=tuple(-x for x in cube)
    mat=unit_matrix(form)
    if mat:
        (a,b),(c,d)=mat
        inv=((d,-b),(-c,a))
        while True:
            nxt=min((cube,action(cube,0,mat),action(cube,0,inv)),key=coord)
            if nxt==cube:
                break
            cube=nxt
    return cube


@lru_cache(None)
def generators(form):
    matrices=list(equivalences(form,form))
    if unit_matrix(form):
        matrices.append(unit_matrix(form))
    # Overall minus on any axis is already identified by normalize.
    return tuple(set(matrices)-{((1,0),(0,1))})


def orbits(triple):
    form=triple[0]
    points=set()
    for e,minus_a in vectors(form,triple[1][0]*triple[2][0]):
        v=recover(-minus_a,e,triple)
        if v:
            points.add(normalize(v,form))
    remaining=points.copy()
    while remaining:
        seed=min(remaining)
        remaining.remove(seed)
        queue=[seed]
        while queue:
            current=queue.pop()
            for axis,F in enumerate(triple):
                for mat in generators(F):
                    nxt=normalize(action(current,axis,mat),form)
                    assert nxt in points
                    if nxt in remaining:
                        remaining.remove(nxt)
                        queue.append(nxt)
        yield seed


def main(bound,writer=None):
    total=projective=0
    for D in range(1,bound+1):
        if D%4 not in (0,1):
            continue
        classes=proper_forms(D)
        count=proper=0
        for triple in product(classes,repeat=3):
            cubes=list(orbits(triple))
            n=len(cubes)
            if writer:
                for v in cubes:
                    f,D0=fundamental(D)
                    delta1=gcd(2,D0)
                    writer.writerow((D,*triple,v,all(gcd(*q)==1 for q in triple),f,
                                     1,f,gcd(2,D),D//gcd(2,D),D,f*gcd(f,delta1),
                                     f*gcd(f,D0//delta1)))
            count+=n
            if all(gcd(*q)==1 for q in triple):
                proper+=n
        assert proper==sum(gcd(*q)==1 for q in classes)**2,(D,proper,classes)
        total+=count
        projective+=proper
        print(D,count,proper)
    print('Positive discriminants through',bound,':',total,'proper orbits;',
          projective,'projective;',total-projective,'nonprojective')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bound',type=int,default=50)
    parser.add_argument('--csv')
    args=parser.parse_args()
    if args.csv:
        import csv
        with open(args.csv,'w',newline='') as out:
            writer=csv.writer(out)
            writer.writerow(('D','Q1','Q2','Q3','cube','projective','conductor',
                             'gluing_s1','gluing_s2','omega_s1','omega_s2','trace_dual_index',
                             'relative_h1_s1','relative_h1_s2'))
            main(args.bound,writer)
    else:
        main(args.bound)
