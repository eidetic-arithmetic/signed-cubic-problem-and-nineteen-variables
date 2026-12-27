"""Exact checks for path-characters.md. Standard library only."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod


def condition_twice(counts):
    total = sum(counts)
    law = {}
    for h in range(2):
        row = counts[2*h:2*h+2]
        if sum(row):
            for x, y in product(range(2), repeat=2):
                law[h, x, y] = F(row[x]*row[y], total*sum(row))
    return law


def verify_variation():
    cases = {}
    for counts in product(range(3), repeat=4):
        if sum(counts):
            cases[counts] = condition_twice(counts)
    for u, v in product(cases, repeat=2):
        d = sum(abs(F(a, sum(u))-F(b, sum(v))) for a, b in zip(u,v))
        p, q = cases[u], cases[v]
        after = sum(abs(p.get(k, 0) - q.get(k, 0)) for k in set(p)|set(q))
        assert after <= 3*d
    return len(cases)**2


def verify_walsh():
    tests = 0
    for k in range(1, 6):
        signs = list(product((-1,1), repeat=k))
        subsets = list(product((0,1), repeat=k))
        def monomial(x, u):
            return prod(v for v,b in zip(x,u) if b)
        weights = {x: sum((i+1)*v for i,v in enumerate(x))**2-7 for x in signs}
        coeffs = {u: sum(weights[x]*monomial(x,u) for x in signs) for u in subsets}
        for x in signs:
            centered = len(signs)*weights[x] - sum(weights.values())
            assert centered == sum(coeffs[u]*monomial(x,u) for u in subsets if any(u))
            tests += 1
    return tests


def verify_projection():
    # Disjoint lists at actual readings. Two copied readings are drawn
    # conditionally and independently, with a possible collision.
    labels = [(), (0,), (1,), (2,), (3,), (4,)]
    cases = good = 0
    for left, right, m, n in product(labels, repeat=4):
        if set(left) & set(right):
            continue
        signs_total = atom_total = 0
        for x in product((-1,1), repeat=5):
            def read(a):
                return prod(x[j] for j in a)
            signed = (read(left)-read(m))*(read(right)-read(n))
            coins = sum((-1)**(i+j)*read((left,m)[i])*read((right,n)[j])
                        for i,j in product(range(2), repeat=2))
            assert signed == coins
            signs_total += signed
            atom_total += ((not left)-(not m))*((not right)-(not n))
        if not ((set(left) & set(n)) or (set(right) & set(m)) or (set(m) & set(n))):
            assert signs_total == atom_total
            good += 1
        cases += 1
    return cases, good


def verify_last_block():
    labels = ((7, 13), (31,37), (43,61))
    trials = 0
    for moduli in product((3,5,11), repeat=3):
        values = {}
        for modulus, block in zip(moduli, labels):
            for p in block:
                r = pow(p, (modulus-1)//2, modulus)
                values[p] = 1 if r == 1 else -1
        for bits in product(range(2), repeat=6):
            selected = [[p for j,p in enumerate(block) if bits[2*i+j]]
                        for i,block in enumerate(labels)]
            if not any(selected):
                continue
            j = max(i for i, group in enumerate(selected) if group)
            earlier = prod(values[p] for group in selected[:j] for p in group)
            d = prod(selected[j])
            q = moduli[j]
            new = 1 if pow(d, (q-1)//2, q) == 1 else -1
            assert earlier*new == prod(values[p] for group in selected for p in group)
            trials += 1
    return trials


if __name__ == "__main__":
    print(verify_variation(), "conditional variation pairs")
    print(verify_walsh(), "Walsh reconstructions")
    total, clean = verify_projection()
    print(total, "coin expansions,", clean, "disjoint projections")
    print(verify_last_block(), "last-block factorizations")
