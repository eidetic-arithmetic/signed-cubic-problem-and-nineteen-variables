"""Finite identities for third-centers.md. The asymptotic graph bounds are analytic."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, prod


def subsets(items):
    items = tuple(items)
    for size in range(len(items) + 1):
        yield from combinations(items, size)


# Use all residues at p, including collisions among indices outside U.
# Multiply each signed coefficient by p**(1 + len(S)).
laws = 0
for p in (3, 5, 7):
    for offsets in product(range(p), repeat=4):
        for length in (1, 2, 3, 4):
            if max(Counter(offsets[:length]).values()) > 2:
                continue
            entries = defaultdict(int)
            for r in range(p):
                hits = tuple(int((r + a) % p == 0) for a in offsets)
                for S in subsets(range(length)):
                    entries[S, hits[length:]] += prod(p * hits[i] - 1 for i in S)
            for S in subsets(range(length)):
                size = len(S)
                scaled = 2**size * sum(abs(x) for (T, _), x in entries.items() if T == S)
                if size == 0:
                    assert scaled == p
                elif size == 1:
                    outside = offsets[length:].count(offsets[S[0]])
                    assert scaled <= 4 * (4 + p * outside)
                else:
                    pairs = sum(offsets[i] == offsets[j] for i, j in combinations(S, 2))
                    assert scaled <= 2**size * ((size + 1) * p + pairs * p**2)
            # Reconstruct every atom after multiplication by p**(1+length).
            atoms = defaultdict(int)
            for (S, outside), coefficient in entries.items():
                for inside in product((0, 1), repeat=length):
                    factors = (2 * b - 1 if i in S else (1 if b else p - 1)
                               for i, b in enumerate(inside))
                    atoms[inside + outside] += coefficient * prod(factors)
            law = Counter(tuple(int((r + a) % p == 0) for a in offsets) for r in range(p))
            assert all(atoms[b] == p**length * law[b] for b in product((0, 1), repeat=4))
            laws += 1

# Given the full product and one center residue, at most two omissions
# can give the target in a good state, in either orientation.
groups = ((5, 7, 11), (13, 17, 19), (23, 29, 31))
omissions = list(product(*groups))
for three in combinations(omissions, 3):
    assert any(n == 1 for n in Counter(q for opt in three for q in opt).values())
full = prod(prod(g) for g in groups)
targets = 0
for p in (37, 41, 43, 59, 61, 73, 97, 103, 109, 131, 137, 149, 157, 227, 347, 503):
    if max(Counter(prod(opt) % p for opt in omissions).values()) > 2:
        continue
    for i, j, ell in permutations(range(3)):
        for delta in (i - ell, j - ell):
            residues = Counter((delta * (full // prod(opt))) % p for opt in omissions)
            assert max(residues.values()) <= 2
            targets += 1
assert targets > 0

# Reversing a raw row keeps its joint list mass, including the random
# omission and the random permutation. Compute the transition on one group.
rows = defaultdict(Q)
slots = 3
for src in permutations(groups[0] + (13,), slots):
    for omit in range(slots):
        keep = src[:omit] + src[omit + 1:]
        for new in set(groups[0] + (13,)) - set(keep):
            for dst in permutations(keep + (new,)):
                rows[src, dst, prod(keep)] += Q(1, slots * 6)
for (src, dst, step), value in list(rows.items()):
    assert rows[dst, src, step] == value

for r in range(1, 60):
    for m in range(r):
        assert 1 + sum(2**j * comb(r, j) for j in range(m + 1)) <= 2 * 3**m * comb(r, m)

print(laws, "residue laws,", targets, "omission tests,", len(rows), "raw rows")
