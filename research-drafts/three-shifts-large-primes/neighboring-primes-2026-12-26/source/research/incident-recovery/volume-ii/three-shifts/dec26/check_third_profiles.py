"""Checks for third-profiles.md. The graph and asymptotic estimates are analytic."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod


def charged(current, previous, visited, active, primes):
    for offset in current:
        if offset in previous or any(offset == pos for pos, _ in visited):
            return True
        for p in primes - active:
            targets = {x for x in previous if (offset - x) % p == 0}
            if len(targets) >= 2:
                return True
            if any(p in choices and (offset - pos) % p == 0 for pos, choices in visited):
                return True
    return False


# Walk through all compatible paths of length three with M=2. An active
# label requires the same residue at every visit where it occurs.
primes = {5, 7, 11, 13, 17, 19}
states = [set(s) for s in combinations(sorted(primes)[:5], 2)]
paths = retained = 0
for lists in product(states, repeat=4):
    for steps in product(*(lists[i] & lists[i+1] for i in range(3))):
        pos = [0]
        for i, d in enumerate(steps):
            pos.append(pos[-1] + (-1)**i * d)
        visits = list(zip(pos, lists))
        labels = set.union(*lists)
        required = {p: {x % p for x, s in visits if p in s} for p in labels}
        if any(len(v) > 1 for v in required.values()):
            continue
        paths += 1
        centers = [[pos[i+i%2] + c*d for c in (-1, 2)] for i, d in enumerate(steps)]
        keep = []
        for i in range(3):
            before = sum(centers[:i], [])
            after = sum(centers[i+1:], [])
            if charged(centers[i], before, visits[:i+1], lists[i], primes):
                continue
            if charged(centers[i], after, visits[i+1:], lists[i+1], primes):
                continue
            retained += 1
            keep.extend(centers[i])
            for x in centers[i]:
                assert x not in pos + before + after
                for p in labels:
                    # Either the hit is erased, or the root residue
                    # required by the active labels precludes it.
                    assert steps[i] % p == 0 or x % p not in required[p]
        for p in primes - labels:
            assert max(Counter(x % p for x in keep).values(), default=0) <= 2
assert retained > 0

# Test centering with an arbitrary endpoint-dependent function of two centers.
tests = 0
for p in (5, 7, 11):
    for mask in range(256):
        def value(a, b, c):
            return (mask >> (4*a + 2*b + c)) & 1
        for a in (0, 1):
            # The independent expectation depends on the endpoint a.
            law = [(b, c, Q(prod(1 if q else p - 1 for q in (b, c)), p*p))
                   for b, c in product((0, 1), repeat=2)]
            mean = sum(w * value(a, b, c) for b, c, w in law)
            assert sum(w * (value(a, b, c) - mean) for b, c, w in law) == 0
            tests += 1
print(paths, "compatible walks,", retained, "retained edges,", tests, "centerings")
