"""Exact local and convolution checks for free-factors.md. Standard library only."""
from fractions import Fraction
from itertools import product
from math import isqrt


def factor(n):
    p = 2
    while p * p <= n:
        if n % p == 0:
            a = 0
            while n % p == 0:
                n //= p
                a += 1
            yield p, a
        p += 1
    if n > 1:
        yield n, 1


def inert(p):
    # Nontrivial cubic residue of 2 among primes split in Q(sqrt(-3)).
    return p > 3 and p % 3 == 1 and pow(2, (p - 1) // 3, p) != 1


def chi(n):
    return (0, 1, -1)[n % 3]


def check_prime_average():
    count = 0
    for j in range(1, 65):
        for negative in range(j + 1):
            a = (j, j - 1, abs(1 - j + 2 * negative))
            assert a[2] <= j + 1
            assert Fraction(2 * a[0] + a[1] + 3 * a[2], 6) <= j + Fraction(1, 3)
            if negative == j:
                assert Fraction(2 * a[0] + a[1] + 3 * a[2], 6) == j + Fraction(1, 3)
            count += 1
    # Harmonic lengths of the successive intervals are distances between
    # consecutive entries of sorted log(1/delta), starting at zero.
    for k in range(1, 6):
        for levels in product(range(1, 6), repeat=k):
            integral = sum(Fraction(sum(v >= i for v in levels)) - Fraction(1, 3)
                           for i in range(1, max(levels) + 1))
            assert sum(levels) - integral == Fraction(max(levels), 3)
            count += 1
    return count


def convolution(a, b):
    n = len(a)
    c = [0] * n
    for x in range(1, n):
        if a[x]:
            for y in range(1, (n - 1) // x + 1):
                c[x*y] += a[x] * b[y]
    return c


def local(density, phases, denominator, order):
    # Return coefficients of (9) truncated at the supplied prime power.
    c = [density**i for i in range(order + 1)]
    for a in phases:
        for i in range(order, 0, -1):
            c[i] -= a * c[i-1]
    for a in denominator:
        for i in range(1, order + 1):
            c[i] += a * c[i-1]
    return c


def run(N=1200):
    fac = [()] + [tuple(factor(n)) for n in range(1, N + 1)]
    mu = [0] + [(-1)**len(f) if all(a == 1 for _, a in f) else 0 for f in fac[1:]]
    rho = [0] + [int(not any(inert(p) for p, _ in f)) for f in fac[1:]]
    # Test log using a free additive symbol at each prime.
    for p in range(2, isqrt(N) + 1):
        if fac[p] != ((p, 1),):
            continue
        vp = [dict(f).get(p, 0) for f in fac]
        assert convolution(mu, vp) == [int(len(f) == 1 and f[0][0] == p) for f in fac]
    # Completely multiplicative sign changes model Mellin factors.
    phase = [[0] + [(-1)**sum(a for p, a in f if p % 7 in residues)
                   for f in fac[1:]] for residues in ({1, 2}, {3, 4}, {5, 6})]
    count = 0
    for k in range(1, 4):
        for types in product((0, 1), repeat=k):
            th = [[phase[j][n] * (chi(n) if types[j] else 1)
                   for n in range(N + 1)] for j in range(k)]
            K = rho
            for a in th:
                K = convolution(K, [mu[n] * a[n] for n in range(N + 1)])
            for n, factors in enumerate(fac[1:], 1):
                z = 1
                for p, l in factors:
                    c = local(rho[p], [x[p] for x in th], [], l)
                    assert abs(c[l]) <= 2**k
                    z *= c[l]
                assert z == K[n]
            for limits in (tuple(11**(j+1) for j in range(k)), (N,)*k, (1,)*k):
                # Intersect with a prime cutoff before taking the auxiliary phases.
                B = K
                for j in range(k):
                    a = [th[j][n] * phase[(j+1) % 3][n]
                         if all(p <= limits[j] for p, _ in f) else 0
                         for n, f in enumerate(fac)]
                    B = convolution(B, a)
                for n, factors in enumerate(fac[1:], 1):
                    z = 1
                    for p, l in factors:
                        num = [x[p] for x in th]
                        den = [x[p] * phase[(j+1) % 3][p]
                               for j, x in enumerate(th) if p <= limits[j]]
                        z *= local(rho[p], num, den, l)[l]
                    assert z == B[n]
                    count += 1
            # With all phases paired the numerator disappears to all orders.
            paired = K
            for a in th:
                paired = convolution(paired, a)
            assert paired == rho
    return count


if __name__ == "__main__":
    print(check_prime_average(), "prime and cutoff margins,", run(), "convolution coefficients passed")
