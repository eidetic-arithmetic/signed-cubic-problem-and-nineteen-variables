"""Finite checks for fixed.md. Uses only the standard library.

For the prime chain, certify every deletion by an explicit CRT residue
class as in the proof. For a second list, build small prime witnesses
and substitute actual integers for all 44 possible single deletions.
"""

from math import isqrt, prod


def prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))


def character_bit(a, p):
    s = pow(a, p // 2, p)
    assert p > 2 and s in (1, p - 1)
    return int(s == p - 1)


M = 44
P = [p for p in range(17, 1154, 8) if prime(p)]
assert len(P) == M - 1
D = [P[0], *(p * q for p, q in zip(P, P[1:])), 2 * P[-1]]
assert prod(D) == 2 * prod(P)**2


def check_chain():
    for omit in range(M):
        # Prescribe all signs recursively using reciprocity at p = 1 mod 8.
        base, modulus, previous = 3, 8, 0
        for i, p in enumerate(P):
            bit = 1 ^ previous ^ int(i == omit)
            residue = next(r for r in range(1, p) if character_bit(r, p) == bit)
            base += modulus * ((residue - base) * pow(modulus, -1, p) % p)
            modulus *= p
            previous = bit
        assert base % 8 == 3 and modulus == 8 * prod(P)
        # Recompute the character of each negative radicand from the class.
        for i, d in enumerate(D):
            sign = 1 ^ int(d % 2 == 0)
            for p in P:
                if d % p == 0:
                    sign ^= character_bit(base, p)
            assert sign == int(i == omit)
    print("Prime chain verified for all 44 deletion classes.")


def witness_primes():
    basis = {}
    for x in range(3, 1020, 8):
        if not prime(x):
            continue
        row = sum(character_bit(g, x) << j for j, g in enumerate([2, *P]))
        while row:
            col = row.bit_length() - 1
            if col in basis:
                row ^= basis[col]
            else:
                basis[col] = row
                yield x
                break


def invert(rows):
    # The right side of row i starts at e_i, elimination gives E^-1.
    n = len(rows)
    both = [v | (1 << (n + i)) for i, v in enumerate(rows)]
    for i in range(n):
        j = next(j for j in range(i, n) if both[j] >> i & 1)
        both[i], both[j] = both[j], both[i]
        for j in range(n):
            if j != i and both[j] >> i & 1:
                both[j] ^= both[i]
    assert all(v % 2**n == 1 << i for i, v in enumerate(both))
    return [v >> n for v in both]


def small_witness_list():
    xs = list(witness_primes())
    assert len(xs) == M and max(xs) == 1019
    generators = [2, *P]
    e = [sum(character_bit(g, x) << j for j, g in enumerate(generators))
         for x in xs]
    inverse = invert(e)
    ds = []
    for i in range(M):
        # Each x is 3 mod 8, so -1 is a nonsquare. Demand that -d_i
        # be a nonsquare exactly at x_i and a square at the other x's.
        vector = (2**M - 1) ^ (1 << i)
        ds.append(prod(g for g, row in zip(generators, inverse)
                       if (row & vector).bit_count() % 2))
    r = prod(ds)
    assert 2 * isqrt(r // 2)**2 == r
    return xs, ds


def check_substitutions():
    xs, ds = small_witness_list()
    for omit, x in enumerate(xs):
        a = (x - 3) // 8
        assert 8 * a + 3 == x
        for i, d in enumerate(ds):
            if i == omit:
                assert character_bit(-d, x)
                continue
            z = pow(-d, (x + 1) // 4, x)
            y = (z*z + d) // x
            assert (8*a + 3)*y == z*z + d
    print("Second list verified by 44 integral witnesses with 3 <= x <= 1019.")


if __name__ == "__main__":
    check_chain()
    check_substitutions()
