"""Exact algebra and residue checks for sifted-tails.md."""
from fractions import Fraction as F
from itertools import permutations
from math import isqrt


def primes(x):
    return [p for p in range(2, x+1) if all(p % d for d in range(2, isqrt(p)+1))]


def verify_local():
    checks = 0
    for p in primes(90):
        if p < 5:
            continue
        for i, j, k in permutations(range(3)):
            surv = [t for t in range(p) if t != i and t != j]
            assert F(sum(t == k for t in surv), len(surv)) == F(1, p-2)
            assert (1-F(2, p))*(1-F(1, p-2)) == 1-F(3, p)
            # w = hr, v = hr+i-j, u = hr+i-k, with h a unit.
            for h in range(1, p):
                avoid_v = [r for r in range(1, p) if (h*r+i-j) % p]
                avoid_both = [r for r in avoid_v if (h*r+i-k) % p]
                assert F(len(avoid_v), p-1) == (1-F(2, p))/(1-F(1, p))
                assert F(len(avoid_both), p-1) == (1-F(3, p))/(1-F(1, p))
                checks += 1
    return checks


def verify_expansion():
    maximum = 5000
    small = primes(17)
    def large_part(n):
        for p in small:
            while n % p == 0:
                n //= p
        return n
    def table(r):
        return (r**2+37*r+5) % 43 - 21
    coeff = [0]*(maximum+1)
    restored = [0]*(maximum+1)
    short = [0]*(maximum+1)
    for d in range(1, maximum+1):
        if large_part(d) != d:
            continue
        coeff[d] = table(d)-restored[d]
        for n in range(d, maximum+1, d):
            restored[n] += coeff[d]
            if d <= 500:
                short[n] += coeff[d]
    exceptional = 0
    for n in range(1, maximum+1):
        r = large_part(n)
        assert restored[n] == table(r)
        if short[n] != restored[n]:
            assert r > 500 and n // r < 10
            exceptional += 1
    # Product with a disjoint divisor polynomial, centered before multiplication.
    endpoint = {d: c for d, c in enumerate(coeff[:501]) if c}
    endpoint[1] -= sum(F(c, d) for d, c in endpoint.items())
    third = {1: 1, 7: -1, 13: -1, 7*13: 1}
    assert sum(F(c*b, d*e) for d, c in endpoint.items()
               for e, b in third.items()) == 0
    assert len({d*e for d in endpoint for e in third}) == len(endpoint)*len(third)
    return maximum, exceptional


if __name__ == '__main__':
    n, exc = verify_expansion()
    print(f'{verify_local()} local configurations and {n} divisor expansions passed, '
          f'including {exc} truncation changes.')
