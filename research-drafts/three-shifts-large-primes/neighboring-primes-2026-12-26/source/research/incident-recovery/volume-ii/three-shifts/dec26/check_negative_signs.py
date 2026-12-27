"""Exact finite checks for negative-signs.md. Standard library only."""
from fractions import Fraction
from itertools import permutations, product
from math import isqrt, prod


H = 6
U = (0, -5, -2)
PAIRS = ((0, 1), (1, 2), (2, 0), (0, 2), (2, 1), (1, 0))
TABLE = ((0, -1, -2), (10, 1, -8), (4, -4, -12),
         (0, -4, -8), (4, 1, -2), (10, -1, -12))
LABELS = sorted({entry for row in TABLE for entry in row})


def d(i):
    a, b = PAIRS[i]
    return H + U[b] - U[a]


def check_geometry():
    assert len(LABELS) == 9
    for i, (a, b) in enumerate(PAIRS):
        assert tuple(-2*U[a]-k*d(i) for k in range(3)) == TABLE[i]
    assert [d(i) for i in range(6)] == [1, 9, 8, 4, 3, 11]
    total = 0
    for k in (2, 3):
        for first in permutations(range(3), k):
            for second in permutations(range(3, 6), k):
                walk = [v for pair in zip(first, second) for v in pair]
                scale, displacement = Fraction(1), Fraction(0)
                for i, j in zip(walk, walk[1:]+walk[:1]):
                    pivot, = [k for k in range(3) if TABLE[i][k] == TABLE[j][k]]
                    ratio = Fraction(d(i), d(j))
                    scale *= ratio
                    displacement = pivot + ratio*(displacement-pivot)
                assert (scale, displacement) == (1, 0)
                total += 1
    return total


def check_cuts():
    for mask in product((0, 1), repeat=6):
        a, b = sum(mask[:3]), sum(mask[3:])
        edge_set = set()
        for i, bit in enumerate(mask):
            if bit:
                edge_set.symmetric_difference_update(TABLE[i])
        assert len(edge_set) == 3*(a+b)-2*a*b
        if 2 <= a+b <= 4:
            assert len(edge_set) >= 4
    first = set(TABLE[3]) ^ set(TABLE[4])
    second = set(TABLE[1]) ^ set(TABLE[2]) ^ set(TABLE[5])
    assert len(first) == 6 and len(second) == 5
    assert first ^ second == set(TABLE[0])


def check_signs():
    even = {}
    selected = 0
    for values in product((-1, 1), repeat=9):
        edges = dict(zip(LABELS, values))
        signs = tuple(prod(edges[x] for x in row) for row in TABLE)
        assert prod(signs) == 1
        even[signs] = even.get(signs, 0) + 1
        A, B = signs[3]*signs[4], signs[1]*signs[2]*signs[5]
        assert A*B == signs[0]
        assert 4*int(A == 1 and B == -1) == 1+A-B-signs[0]
        if A == 1 and B == -1:
            selected += 1
            assert signs[0] == -1
    assert len(even) == 32 and set(even.values()) == {16}
    assert selected == 128
    return selected


def factors(n):
    output = set()
    for p in range(2, isqrt(n)+1):
        if p*p > n:
            break
        while n % p == 0:
            n //= p
            output.add(p)
    if n > 1:
        output.add(n)
    return output


def inert(p):
    return p % 3 == 1 and pow(2, (p-1)//3, p) != 1


def check_switch():
    Q, Y = 19, 23

    def symbol(n):
        a = pow(n, (Q-1)//2, Q)
        assert a in (1, Q-1)
        return 1 if a == 1 else -1

    activated = 0
    for t in range(111, 108*400+3, 108):
        labels = {}
        for h in LABELS:
            primes = factors(t+h)
            small = {p for p in primes if p <= Y and inert(p)}
            big = {p for p in primes if p > Y}
            allowed = {p for p in big if not inert(p)}
            D = big if small else big-allowed
            f = symbol(prod(big))*symbol(prod(allowed))**int(not small)
            assert f == symbol(prod(D))
            assert not D or any(map(inert, primes))
            assert not big or bool(D) == any(map(inert, primes))
            assert all(not (D & earlier) for earlier in labels.values())
            labels[h] = D
            if small and big and big == allowed:
                activated += 1
    assert activated > 0
    return activated


if __name__ == "__main__":
    print(check_geometry(), "oriented closed walks")
    check_cuts()
    print("64 cuts checked")
    print(check_signs(), "selected among 512 sign lists")
    print(check_switch(), "small inert hit with only allowed large primes")
