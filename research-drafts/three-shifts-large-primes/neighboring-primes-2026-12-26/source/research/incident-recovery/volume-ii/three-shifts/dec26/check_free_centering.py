"""Exact local identities behind free-centering.md. Standard library only."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, gcd, prod


def resample(i, flags, primes):
    tables = []
    for hit, p in zip(flags, primes):
        if hit:
            table = {i: F(1)}
        else:
            table = {j: F(1, p - 1) for j in range(3) if j != i}
            table[3] = F(p - 3, p - 1)
        assert sum(table.values()) == 1
        tables.append(table)
    return {
        state: prod(t[s] for t, s in zip(tables, state))
        for state in product(*tables)
    }


def check_joint_law():
    trials = residues = 0
    primes = (5, 7)
    for i, m, q in product(range(3), (1, 5, 7, 35, 11, 13, 65), (1, 13, 169, 143)):
        others = [j for j in range(3) if j != i]
        Q = 108 // (3 - i)
        start = pow(m, -1, Q)
        phi = sum(1 for j in range(q) if gcd(j, q) == 1)
        target = Counter()
        actual = Counter()
        for k in range(q * prod(primes)):
            g = start + Q * k
            t = (3 - i) * m * g + i
            assert t % 108 == 3
            n = [(t - j) // (3 - j) for j in range(3)]
            assert n[i] == m * g
            if gcd(n[i], q) != 1:
                continue
            flags = tuple(n[i] % p == 0 for p in primes)
            target[flags] += 1
            state = tuple(next((j for j in range(3) if n[j] % p == 0), 3)
                          for p in primes)
            actual[n[i] % q, state] += 1
        model = Counter()
        for flags, frequency in target.items():
            law = resample(i, flags, primes)
            for state, prob in law.items():
                model[state] += F(frequency, phi) * prob
            for limits in product((3, 5, 7), repeat=2):
                avoid = sum(prob for state, prob in law.items()
                            if all(label != j or p > end for label, p in zip(state, primes)
                                   for j, end in zip(others, limits)))
                base = prod(1 - F(sum(p <= z for z in limits), p - 1)
                            for p in primes)
                inflated = prod(F(p - 1, p - 3)
                                for flag, p in zip(flags, primes) if flag)
                assert base <= avoid <= base * inflated
        for a in range(q):
            if gcd(a, q) == 1:
                assert all(actual[a, s] == model[s] for s in product(range(4), repeat=2))
                residues += 1
        trials += 1
    return trials, residues


def check_margins():
    for r in range(1, 80):
        for k in range(r):
            assert 1 + sum(2**j * comb(r, j) for j in range(k + 1)) <= (
                (1 + 3**k) * comb(r, k)
            )
    for p in (5, 7, 13, 19, 31, 37, 61, 97):
        assert 1 - F(2, p - 1) == (1 - F(3, p)) / (1 - F(1, p))
    for bits in range(1, 8):
        s = bits
        val = 0
        while s:
            val += (-1)**s.bit_count()
            s = (s - 1) & bits
        assert val == -1


if __name__ == "__main__":
    check_margins()
    tests, residues = check_joint_law()
    print(tests, "factor and modulus cases,", residues, "unit residues,",
          "3160 truncation inequalities and all seven centerings")
