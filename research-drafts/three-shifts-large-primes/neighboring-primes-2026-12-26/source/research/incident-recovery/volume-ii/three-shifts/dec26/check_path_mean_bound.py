"""Finite checks for path-mean-bound.md. Standard library only."""
from fractions import Fraction as F
from itertools import permutations, product
from math import prod


def record_charges():
    n = 4
    columns = [set(j for j in range(n) if flag[j])
               for flag in product((0, 1), repeat=n) if sum(flag) != 1]
    tests = 0
    for incidence in product(columns, repeat=3):
        marked = sorted(set().union(*incidence))
        choices = [[p for p, col in enumerate(incidence) if i in col]
                   for i in marked]
        for hits in product(*choices):
            targets = [[i] if i > min(incidence[p])
                       else sorted(incidence[p] - {i}) for i, p in zip(marked, hits)]
            for ends in product(*targets):
                records = set(zip(ends, hits))
                assert all(row > min(incidence[p]) and row in incidence[p]
                           for row, p in records)
                assert len(marked) <= 2*len(records) <= 2*len(marked)
                tests += 1
    return tests


def small_hits():
    tests = 0
    for p in (7, 13, 19, 31, 37, 43, 61, 79):
        w = F(3, p)
        for n in range(2, 12, 2):
            prob = sum(w**sum(v) * (1-w)**(n-sum(v))
                       for v in product((0, 1), repeat=n) if sum(v) != 1)
            assert prob == 1-n*w*(1-w)**(n-1)
            assert prob <= 1-n*w+n*(n-1)*w*w
            tests += 1
    # Exact enumeration of two small primes and all smaller hit sets.
    perms = 0
    for n in (2, 4, 6):
        probs = (F(3, 7), F(3, 13))
        w = {v: prod(p if b else 1-p for b, p in zip(v, probs))
             for v in product((0, 1), repeat=2)}
        total = F(0)
        for sets in product(w, repeat=n):
            if all(sum(col) != 1 for col in zip(*sets)):
                total += prod(w[v] for v in sets)
            perms += 1
        assert total == prod(1-n*p*(1-p)**(n-1) for p in probs)
    return tests, perms


def integer(i, t):
    return (t-i)//(3-i)


def rough(n, p):
    for q in range(2, p+1):
        while n % q == 0:
            n //= q
        if n == 1:
            break
    return n


def part(n):
    d = 1
    for q in (7, 13, 19, 31):
        while n % q == 0:
            d *= q
            n //= q
    return d


def fibers():
    # Use smaller height cutoffs so the exact interval and whole-part identity
    # can be checked in a short nontrivial instance on the same progression.
    p = 791
    x = 108*2150
    rows = list(range(x+3, 2*x, 108))
    count = 0
    for i in range(3):
        q = 108//(3-i)
        for h in sorted({rough(integer(i, t), p) for t in rows}):
            if not 120 <= F(x, (3-i)*h) <= 370:
                continue
            candidates = [i+(3-i)*h*g for g in range(1, p+1)
                          if (h*g-1) % q == 0 and x < i+(3-i)*h*g <= 2*x]
            assert candidates
            assert all(rough(integer(i, t), p) == h for t in candidates)
            assert all(x < t <= 2*x and (t-3) % 108 == 0 for t in candidates)
            count += len(candidates)
    assert count > 0
    return count


def telescoping():
    # The phase comparison uses only the equality of the pivot cofactors.
    tests = 0
    for a, b, c in permutations(range(3)):
        for r in range(1, 7):
            for k in range(20):
                t = [108*(k+401)+3]
                ratios = []
                for j in range(1, 2*r):
                    i = b if j % 2 else a
                    n = integer(i, t[-1])
                    h = next((q for q in (13, 7, 5) if n % q == 0), 1)
                    g = n // h
                    new = g + (108//(3-i))*(j+1)
                    t.append(i+(3-i)*h*new)
                    ratios.append(F(part(g), part(new))**(1 if i == b else -1))
                lhs = F(part(integer(a, t[0])), part(integer(a, t[-1]))) * prod(ratios)
                rhs = prod(F(part(integer(i, row)))**((-1)**j)
                           for j, row in enumerate(t) for i in (a, b))
                assert lhs == rhs
                tests += 1
    return tests


if __name__ == "__main__":
    print(record_charges(), "choices of charged rows and primes")
    print(*small_hits(), "local identities and small-prime hit patterns")
    print(fibers(), "unrestricted fiber labels")
    print(telescoping(), "alternating products")
