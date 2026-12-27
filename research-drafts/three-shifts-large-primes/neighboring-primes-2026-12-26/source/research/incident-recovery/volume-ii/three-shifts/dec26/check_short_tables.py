#!/usr/bin/env python3
"""Exact finite checks for short-tables.md. No sieve or asymptotic estimate is tested."""

from fractions import Fraction
from itertools import permutations, product
from math import comb, gcd, prod
from random import Random


SITES = tuple(permutations(range(3)))
INERT = (7, 13, 19, 37, 61, 67, 73, 79)
CANDIDATES = (109, 433, 2917)  # Split primes congruent to 1 modulo 108.
ROUGH_PAIRS = ((1, 101), (103, 1), (107, 109), (113**2, 127), (131, 137))


def submasks(mask):
    subset = mask
    while True:
        yield subset
        if subset == 0:
            return
        subset = (subset - 1) & mask


def check_profiles():
    rng = Random(721)
    degree_cases = collision_vectors = 0
    for i, j, l in SITES:
        k, c = i - j, i - l
        zero = (False,) * 5
        local = []
        for p in INERT[:4]:
            vectors = {
                tuple(value % p == 0 for value in (m, 5*m+k, 5*m+c, 23*m+k, 23*m+c))
                for m in range(p)
            }
            collision_vectors += sum(sum(vector) > 1 for vector in vectors)
            local.append(sorted(vectors))
        table = {profile: rng.randint(-5, 5) for profile in product(*local)}
        for profile, value in table.items():
            support = sum(1 << j for j, vector in enumerate(profile) if vector != zero)
            degree = support.bit_count()
            layers = [0] * (degree + 1)
            for mask in submasks(support):
                layers[mask.bit_count()] += sum(
                    (-1)**(mask ^ subset).bit_count()
                    * table[tuple(vector if subset & (1 << j) else zero
                                  for j, vector in enumerate(profile))]
                    for subset in submasks(mask)
                )
            partial = 0
            for cutoff, layer in enumerate(layers):
                partial += layer
                if cutoff == degree:
                    assert partial == value
                else:
                    assert abs(partial - value) <= 5*(1 + 3**(cutoff+1))*comb(degree, cutoff+1)
                degree_cases += 1
    assert collision_vectors
    return degree_cases, collision_vectors


def crt(congruences):
    residue, modulus = 0, 1
    for other, step in congruences:
        common = gcd(modulus, step)
        difference = other - residue
        if difference % common:
            return None
        reduced_step = step // common
        if reduced_step > 1:
            residue += modulus * (difference // common * pow(modulus // common, -1, reduced_step)
                                  % reduced_step)
        modulus *= reduced_step
    return residue % modulus, modulus


def density(congruences):
    solution = crt(congruences)
    return Fraction(0) if solution is None else Fraction(1, solution[1])


def prescription(a, k, c, pair):
    return tuple((-shift * pow(a, -1, modulus) % modulus, modulus)
                 for shift, modulus in zip((k, c), pair) if modulus > 1)


def check_crt():
    coprime = overlap = collision_cases = compatible_controls = 0
    pairs = ((1, 1), (59, 1), (1, 61), (59, 61), (67, 1), (1, 59), (67, 71), (59**2, 1))
    for i, j, l in SITES:
        k, c = i - j, i - l
        for a, b in permutations((5, 7, 11, 13), 2):
            for h, g in product((k, c), repeat=2):
                cross = b*h - a*g
                assert cross != 0
                for q in (17, 19, 23, 59, 61, 67):
                    direct = any((a*m+h) % q == 0 and (b*m+g) % q == 0 for m in range(q))
                    assert direct == (cross % q == 0)
                    if q > abs(cross):
                        assert not direct
                    compatible_controls += direct
                    collision_cases += 1
            for small in ((), ((2, 7),), ((4, 11), (2, 7))):
                small_density = density(small)
                for pair, other_pair in product(pairs, repeat=2):
                    first = prescription(a, k, c, pair)
                    second = prescription(b, k, c, other_pair)
                    m, n = prod(pair), prod(other_pair)
                    centered = (density(small+first+second) - density(small+first)/n
                                - density(small+second)/m + small_density/(m*n))
                    if gcd(m, n) == 1:
                        assert centered == 0
                        coprime += 1
                    else:
                        assert crt(small+first+second) is None
                        assert centered == -small_density/(m*n)
                        overlap += 1
    assert compatible_controls
    return coprime, overlap, collision_cases, compatible_controls


def record(values):
    return tuple(tuple(value % p == 0 for value in values) for p in INERT)


def centered(v, u, pair):
    d, e = pair
    return int(v % d == 0 and u % e == 0) - Fraction(1, d*e)


def check_jumps():
    raw_normalizer = Fraction(503, 2)
    factors = [Fraction(1)]
    for p in INERT:
        factors.append(factors[-1] * Fraction(p-3, p))
    assert sum(Fraction(3, p)/survival for p, survival in zip(INERT, factors[1:])) == 1/factors[-1] - 1
    jumps = phase_sums = 0
    for i, j, l in SITES:
        rows = [(t-i, t-j, t-l) for t in range(111, 108*240+4, 108)]
        profiles = [tuple(map(any, record(row))) for row in rows]
        for pair in ROUGH_PAIRS:
            weights = [Fraction(w % 13 - 6, 6)*centered(v, u, pair) for w, v, u in rows]
            raw = [sum(weight for weight, hits in zip(weights, profiles) if not any(hits[:r]))
                   for r in range(len(factors))]
            phase = [Fraction((p + sum(pair) + i) % 7 - 3, 3) for p in INERT]
            left_sum = 0
            for r, p in enumerate(INERT):
                left = (raw[r]/factors[r] - raw[r+1]/factors[r+1])/raw_normalizer
                right = sum(weight*(int(hits[r]) - Fraction(3, p))
                            for weight, hits in zip(weights, profiles) if not any(hits[:r]))
                assert left == right/(raw_normalizer*factors[r+1])
                left_sum += phase[r]*left
                jumps += 1
            right_sum = sum(
                weight*sum(phase[r]*(int(hits[r]) - Fraction(3, p))/factors[r+1]
                           for r, p in enumerate(INERT) if not any(hits[:r]))
                for weight, hits in zip(weights, profiles)
            )/raw_normalizer
            assert left_sum == right_sum
            phase_sums += 1
    return jumps, phase_sums


def strip(n):
    for p in CANDIDATES:
        while n % p == 0:
            n //= p
    return n


def check_deletion():
    absent = squarefree = repeated = 0
    for i, j, l in SITES:
        k, c = i-j, i-l
        for base in (108*m+3-i for m in range(1, 9)):
            if strip(base) != base:
                continue
            for exponents in product(range(4), repeat=len(CANDIDATES)):
                w = base*prod(p**power for p, power in zip(CANDIDATES, exponents))
                v, u = w+k, w+c
                profile = record((w, v, u))
                f = Fraction(base % 17 - 8, 8)
                table = Fraction(sum((r+1)*sum(vector) for r, vector in enumerate(profile)) % 11 - 5, 5)
                original = f*table*centered(v, u, ROUGH_PAIRS[0])
                mark_count = sum(power > 0 for power in exponents)
                repeat_count = sum(power > 1 for power in exponents)
                load = marked = Fraction(0)
                for a in CANDIDATES:
                    if w % a:
                        continue
                    m = w//a
                    assert m % 108 == w % 108 and strip(m) == base
                    assert record((m, a*m+k, a*m+c)) == profile
                    reciprocal = Fraction(1, 1+sum(m % p == 0 for p in CANDIDATES))
                    load += reciprocal
                    marked += Fraction(strip(m) % 17 - 8, 8)*table*centered(a*m+k, a*m+c, ROUGH_PAIRS[0])*reciprocal
                if mark_count == 0:
                    expected = 0
                    absent += 1
                elif repeat_count == 0:
                    expected = 1
                    squarefree += 1
                else:
                    expected = 1 - Fraction(repeat_count, mark_count*(mark_count+1))
                    repeated += 1
                assert 0 <= load <= 1 and load == expected
                assert marked == original*expected
    return absent, squarefree, repeated


def main():
    profile_checks, collisions = check_profiles()
    coprime, overlap, collision_cases, controls = check_crt()
    jumps, phase_sums = check_jumps()
    absent, squarefree, repeated = check_deletion()
    print('Exact finite identities only. Sieve estimates and asymptotic bounds are not tested.')
    print(f'Profile expansions: {profile_checks:,} truncations, {collisions} local multiple-hit vectors.')
    print(f'CRT: {coprime:,} coprime cancellations, {overlap:,} shared-prime terms, '
          f'{collision_cases:,} collision checks ({controls} compatible controls).')
    print(f'Normalized sieve: {jumps} jumps and {phase_sums} signed phase sums.')
    print(f'Mark removal: {absent} absent, {squarefree} squarefree, {repeated:,} repeated configurations.')


if __name__ == '__main__':
    main()
