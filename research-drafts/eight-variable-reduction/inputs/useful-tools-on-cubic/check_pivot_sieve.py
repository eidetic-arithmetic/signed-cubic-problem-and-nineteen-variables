"""Contact sieve with extra digits. Standard-library arithmetic tests.

Each finite example uses incompatible local pivot choices. The estimates
with arbitrary exponents reduce to the indicated endpoint inequalities.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod


def pivot_boxes():
    n = 3
    primes = (2, 3, 5)
    modulus = prod(primes)
    boxes = 0
    for pivots in product(combinations(range(n), 2), repeat=3):
        local = []
        by_column = [1]*n
        for p, pair in zip(primes, pivots):
            for i in pair:
                by_column[i] *= p
                # Arbitrary later coefficients, including other pivots.
                row = tuple(0 if j < i else 1 if j == i
                            else 2*j+i+1 for j in range(n))
                local.append((p, row, (i+p-1) % p))
        assert prod(by_column) == modulus**2
        valid = [(x, y, z)
                 for x, y, z in product(range(modulus), repeat=3)
                 if all((r[0]*x+r[1]*y+r[2]*z-a) % p == 0
                        for p, r, a in local)]
        assert len(valid) == modulus
        for origin in ((-5, 6, -7), (1, 1, 1)):
            for side in (1, 2, 6, 9, 14, 30, 47, 98):
                def in_box(residues):
                    return prod((start+side-1-x)//modulus-(start-1-x)//modulus
                                for x, start in zip(residues, origin))
                total = sum(map(in_box, valid))
                bound = prod((side+m-1)//m for m in by_column)
                assert total <= bound
                assert prod(min(m, side) for m in by_column) >= min(modulus, side)**2
                assert bound*min(modulus, side)**2 <= 2**n * side**n
                boxes += 1
    print(boxes, "boxes with independent choices of local pivots")


def sieve():
    codim = (0, 1, 2, 3, 4, 6, 7, 9)
    saving = (0, Q(3, 2), Q(8, 3), 5, 6, 8, 9)
    for j, rho in enumerate(saving):
        if j:
            assert Q(rho, 3) >= Q(1, 2)
        for i in range(j+1, 8):
            b = codim[i]-1
            if b > rho and (j or i > 2):
                assert Q(b, 3) >= Q(1, 2)
            if j:
                continue
            if i <= 2:
                assert Q(i, 2)-1 <= 0
                continue
            assert b >= 2
            for e in (1, 2):
                # Saving in R after the local cost dominates the
                # contribution of this R to A^(2/3).
                assert b-e*(Q(i, 2)-1) >= Q(2*(3-e), 3)
    print("All retained contact levels pay for the extra support.")


def mixed():
    assert max(min(i+2, 8 if i <= 7 else 9)+Q(10-i, 2)
               for i in range(11)) == 10
    assert -4+Q(10, 3) > -1
    assert -4+Q(17, 6) == Q(-7, 6)
    assert -Q(9, 2)+Q(10, 3) == Q(-7, 6)

    def cost(e):
        return int(e % 2 == 1 and e >= 5)+Q(e//2-e % 2, 3)

    # On even e>=4 and odd e>=5 separately the ratio decreases.
    assert max((1+cost(e))/e for e in (3, 4, 5)) == Q(7, 15)
    for e in range(4, 100):
        assert cost(e+2)-cost(e) == Q(1, 3)
        assert (1+cost(e+2))/(e+2) < (1+cost(e))/e
    assert 10-(6+Q(7, 15)+Q(10, 3)) == Q(1, 5)
    assert 12+Q(10, 3)-10 == Q(16, 3)
    left = Q(1, 30*18)-Q(2, 10000)
    right = Q(29, 150)-Q(16, 90)
    assert min(left, right) > Q(1, 650)
    print("Mixed savings before epsilon:", left, right)


if __name__ == "__main__":
    pivot_boxes()
    sieve()
    mixed()
