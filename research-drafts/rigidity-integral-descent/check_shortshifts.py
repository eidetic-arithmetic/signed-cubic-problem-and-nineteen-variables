"""Finite arithmetic checks for Section 55, not a test of RH."""
from fractions import Fraction as Q
from itertools import product
from math import comb
from random import Random

from shortshifts import compatible, recover


def options(t, A):
    return [0] if not t else [t//q for q in range(1, t+1, A) if t % q == 0]


def tiny():
    count = 0
    for A in range(3, 14):
        for v in range(-60, 61):
            shifts = range(-2, 3)
            for data in product(*(options(abs(v+j), A) for j in shifts)):
                rows = list(zip(shifts, data))
                # Only cases with the decoder's exact finite promise.
                if 0 not in data and any(b != abs(v+j)
                        for j, b in sorted(rows, key=lambda r: -r[1])[:2]):
                    continue
                assert compatible(v, rows, A)
                assert recover(iter(rows), A) == v
                count += 1
    assert not compatible(17, [(0, 0)], 5)
    assert not compatible(17, [(0, 1)], 5)
    assert not compatible(0, [(0, 1)], 5)
    return count


def intervals():
    rng = Random(5501)
    incomplete = total = cases = 0
    for A in (3, 4, 5, 6, 8, 11):
        J = (A-1).bit_length()**6
        # Exact adversarial table, discard the largest possible quotient.
        table = [min(options(t, A)) for t in range(A**4+4*J+1)]
        for v in (0, 1, -1, A**4-1, 1-A**4,
                  *(rng.randrange(1-A**4, A**4) for _ in range(10))):
            rows = [(j, table[abs(v+j)]) for j in range(-4*J, 4*J+1)]
            rng.shuffle(rows)
            assert compatible(v, rows, A)
            assert recover(iter(rows), A) == v
            incomplete += sum(b < abs(v+j) for j, b in rows)
            total += len(rows)
            cases += 1
    return cases, incomplete, total


def no_zero():
    # Large signed inputs on short windows. Every row with a permissible
    # quotient in the tested progression is made incomplete.
    count = 0
    for A in (29, 60, 127, 210):
        for sign in (-1, 1):
            v = sign*(A**4//3+9)
            rows = []
            for j in range(-80, 81):
                t = abs(v+j)
                q = next(q for q in range(1+300*A, 0, -A) if not t % q)
                rows.append((j, t//q))
                count += q > 1
            assert compatible(v, rows, A)
            assert recover(iter(rows), A) == v
    return count


def taylor():
    # B = (1+A X + v+Y)^m has exactly the required Taylor vanishing.
    count = 0
    for A, a, b, j, m in product(range(2, 12), range(1, 6), range(1, 9),
                                  range(-4, 5), range(1, 5)):
        q = 1+A*a
        v = q*b-j
        value = sum(comb(m, k)*(A*a)**k*(1+v+j)**(m-k) for k in range(m+1))
        assert value % q**m == 0
        count += 1
    return count


def meshes():
    # Exact strict inequalities (S1), including the finite f count.
    sigma = Q(399, 100)
    eta, m = Q(1, 1000), 10000
    for i in range(3001):
        a = i*eta
        d = int(m*(float(sigma/(a+eta)))**0.5)
        lower = max((a+eta)*d, (a+eta)*d/2+sigma*m*(m+1)/(2*(d+1)))
        t = (lower+m*(1+a))/2
        assert lower < t < m*(1+a)
        f = 10**10
        assert (f+1)*(d+1)*(t-(a+eta)*d/2) > (d+t+sigma*f)*m*(m+1)/2
    return i+1


if __name__ == "__main__":
    print("short promised tables", tiny())
    print("full windows (cases, incomplete, total)", intervals())
    print("extra incomplete entries without zeros", no_zero())
    print("Taylor divisibilities", taylor())
    print("bands for exponent 3.99", meshes())
