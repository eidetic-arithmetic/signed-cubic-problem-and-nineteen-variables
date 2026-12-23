"""Exact arithmetic for the ten-variable contact prices and finite fibers."""
from fractions import Fraction as Q
from itertools import product


def levels():
    codim = (0, 1, 2, 3, 4, 6, 7, 9)
    rational = (0, Q(3, 2), Q(8, 3), 5, 6, 8, 9)
    first = [Q(j, 2)-Q(r, 3) for j, r in enumerate(rational)]
    second = [Q(j, 2)-1-Q(c-1, 3) for j, c in enumerate(codim)]
    assert max(first) == Q(1, 9)
    assert max(second) == 0
    for j, r in enumerate(rational):
        for i in range(j+1, 8):
            slack = Q(1, 9)-first[j]
            assert Q(i-j, 2)-1 <= slack+Q(codim[i]-1-r, 3)
    assert 10-(Q(13, 2)+max(first)+Q(10, 3)) == Q(1, 18)
    print("rational price", max(first), "local price", max(second))


def singular():
    # Worst-case lower bound for the integral descended weight sum.
    for c in range(3, 60):
        for kernel in range(3):
            for k in range(kernel, 3):
                for r in range(c-kernel+1):
                    lowest = (0, -2, -3)[k-kernel]
                    t = min(c-kernel-r, 2*r-3-lowest)
                    assert kernel+max(0, t) <= max(2, 2*c//3)
    for j in range(5, 10):
        assert 10-3*j < -4 and 3*(j-1) > 10
    for j in range(7, 9):
        assert 20-3*(j+1) < -2 and 13-3*j < -4


def legendre(a, p):
    r = pow(a, (p-1)//2, p)
    return -1 if r == p-1 else r


def fibers():
    count = 0
    for p in (3, 5, 7):
        for b in range(1, 6):
            for r in range(0, b+1):
                l = b-r
                # Vary the determinant class in every positive rank.
                for a in (range(1, p) if r else (1,)):
                    for linear in range(2 if l else 1):
                        hits = [0]*p
                        for v in product(range(p), repeat=b):
                            value = (a*v[0]**2+sum(t*t for t in v[1:r])
                                     if r else 0)
                            if linear:
                                value += v[-1]
                            hits[(-value) % p] += 1
                        for d, actual in enumerate(hits):
                            guess = p**(b-1)
                            if linear:
                                pass
                            elif not r:
                                guess = p**l * int(d == 0)
                            elif r % 2 == 0:
                                eta = legendre((-1)**(r//2)*a, p)
                                guess += eta*p**(l+r//2-1)*(p*int(d == 0)-1)
                            else:
                                eta = legendre((-1)**(r//2)*a, p)
                                guess += eta*p**(l+r//2)*legendre(-d, p)
                            assert guess == actual
                            count += 1
    print("fibers counted", count)


if __name__ == "__main__":
    levels()
    singular()
    fibers()
