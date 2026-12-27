"""Exact checks of finite identities in two-power-tails.md, not graph estimates."""
from fractions import Fraction as F
from itertools import product
from random import Random
from check_smooth_atom import transition, subsets


def coefficients(exponents, test):
    for j in product(*(range(n+1) for n in exponents)):
        c = 0
        for u in product(*(range(min(n,1)+1) for n in j)):
            c += (-1)**sum(u)*test[tuple(x-y for x,y in zip(j,u))]
        yield j,c


def mixed_inversion():
    rng = Random(311)
    cases = changed = powers = empty = 0
    for _ in range(2400):
        a, eta = F(1,25), F(1,6)
        gaps = sorted(rng.sample(range(1,1000), rng.randint(0,7)))
        sizes = [F(x-y,1000) for x,y in zip(gaps+[1000],[0]+gaps)]
        small = [x for x in sizes if x <= eta]
        forbidden, allowed = [], []
        for x in small:
            (forbidden if rng.randrange(3) else allowed).append(x)
        # Include powers by splitting some of the large log masses.
        large = [x for x in sizes if x > eta]
        exponents = tuple(rng.randint(1, min(3,(x*6-F(1,10000))//1))
                          for x in large)
        prime_logs = [x/j for x,j in zip(large,exponents)]
        assert all(x > eta for x in prime_logs)
        table = {j:rng.randint(-8,8) for j in product(*(range(n+1) for n in exponents))}
        predicted = 0 if forbidden else table[exponents]
        full = smooth = error = 0
        for j,c in coefficients(exponents,table):
            z = sum(x*k for x,k in zip(prime_logs,j))
            for s,sign in subsets(forbidden):
                f = transition(z+s,a)
                full += sign*c
                smooth += sign*c*f
                error += sign*c*(f-1)
                if f != 1:
                    assert z+s > 1-2*a
                    assert all(v <= 3*a for v in allowed)
                    assert j == exponents
        assert full == predicted and error == smooth-predicted
        changed += bool(error)
        powers += max(exponents,default=0) > 1
        empty += not forbidden
        cases += 1
    assert changed and powers and empty
    return cases,changed,powers,empty


def local_factors():
    # Conditional third root after the two original roots have been excluded.
    checks = 0
    for p in (7,13,19,37,61,67):
        for j in range(3):
            live = set(range(p))-set(range(j))
            assert F(len(live),p)*(1-F(1,p-j)) == F(p-j-1,p)
            assert F(len(live-{2}),p) == F(p-j-1,p)
            checks += 1
    return checks


def interval_ratios():
    # Normalization by the empty atom commutes with further avoidance.
    weights = [F(1),F(2,5),F(1,3),F(3,7),F(5,17),F(1,9)]
    cases = 0
    for start in range(1,len(weights)):
        surviving = weights[:1]+weights[start:]
        p = 1/sum(surviving)
        for i,j in product(range(len(surviving)), repeat=2):
            assert (surviving[i]*p)*(surviving[j]*p)/p**2 == surviving[i]*surviving[j]
            cases += 1
    return cases


if __name__ == '__main__':
    print("Mixed inversion (total, nonzero errors, powers, no small inert primes):",mixed_inversion())
    print("Third-root identities:",local_factors())
    print("Pair normalizations:",interval_ratios())
