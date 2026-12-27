"""Finite identities in artin-observations.md. No asymptotic tests."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import isqrt


def primes(limit):
    flag = bytearray([1])*(limit+1)
    flag[:2] = b'\0\0'
    for i in range(2, isqrt(limit)+1):
        if flag[i]:
            for j in range(i*i, limit+1, i):
                flag[j] = 0
    return [p for p in range(limit+1) if flag[p]]


def sign(p):
    if p % 3 != 1:
        return 0
    return -2 if pow(2, (p-1)//3, p) == 1 else 1


def blocks(rows, left, modulus, window, length):
    result = defaultdict(list)
    positions = Counter()
    for p in rows:
        residue = p % modulus
        i = positions[residue]
        positions[residue] += 1
        result[residue, i//length, (p-left)//window].append((p, i))
    return result


def check_matching():
    ps = primes(8192)
    assert all(sign(p) == -(sum(pow(j, 3, p) == 2 for j in range(p))-1)
               for p in ps if 3 < p < 300)
    checks = pairs = 0
    for left in (256, 1024, 4096):
        rows = [p for p in ps if left <= p < 2*left and p % 3 == 1]
        for m, w, b in product(range(1, 44), (7, 23, 101), (2, 5, 17)):
            cells = blocks(rows, left, m, w*m, b)
            assert len(cells) <= m + len(rows)//b + m*(left//(w*m))
            unmatched = total = 0
            used = Counter()
            for cell in cells.values():
                inert = [x for x in cell if sign(x[0]) == 1]
                slots = [x for x in cell if sign(x[0]) == -2]*2
                for (p, i), (q, j) in zip(inert, slots):
                    assert p != q and (p-q) % m == 0
                    assert abs(i-j) < b and abs(p-q) < w*m
                    used[q] += 1
                    pairs += 1
                unmatched += len(cell)+len(slots)//2-2*min(len(inert), len(slots))
                total += abs(sum(sign(p) for p, _ in cell))
            assert total == unmatched and all(n <= 2 for n in used.values())
            checks += 1
    return checks, pairs


def check_replacement():
    rows = [p for p in primes(1024) if p >= 512 and p % 3 == 1]
    checks = 0
    for m in range(1, 13):
        cells = blocks(rows, 512, m, 41*m, 6)
        for mask in range(32):
            raw = averaged = l1 = paired = cost = 0
            for cell in cells.values():
                # Integer observations in 5 columns with a prescribed zero.
                weights = {p: Fraction(1, p) for p, i in cell}

                def obs(p):
                    if p % 7 == 2:
                        return 0
                    return Fraction(sum((p*(i+3)) % 11 for i in range(5)
                                        if mask >> i & 1), 50)

                mass = sum(weights.values())
                mean = sum(w*obs(p) for p, w in weights.items())/mass
                raw += sum(w*obs(p)*sign(p)/2 for p, w in weights.items())
                diff = sum(w*sign(p)/2 for p, w in weights.items())
                averaged += diff*mean
                cost += abs(diff)
                l1 += sum(w*abs(obs(p)-mean) for p, w in weights.items())
                paired += sum(v*w*abs(obs(p)-obs(q))
                              for p, v in weights.items()
                              for q, w in weights.items())/mass
            assert abs(raw-averaged) <= l1 <= paired <= 2*l1
            assert abs(averaged) <= cost
            checks += 1
    return checks


def check_character():
    # The three conjugacy classes of S3, with transpositions second.
    rows = ((1, 1, 1), (1, -1, 1), (2, 0, -1))
    for i, x in enumerate(rows):
        for j, y in enumerate(rows):
            assert sum(a*b*n for a, b, n in zip(x, y, (1, 3, 2))) == 6*(i == j)
    assert all(2*row[0]-2*row[2] == 0 for row in rows[:2])
    assert sum(row[0]**2 for row in rows) == 6
    return 9


if __name__ == '__main__':
    print("S3 character pairings", check_character())
    print("partitions and assigned pairs", check_matching())
    print("exact replacement inequalities", check_replacement())
