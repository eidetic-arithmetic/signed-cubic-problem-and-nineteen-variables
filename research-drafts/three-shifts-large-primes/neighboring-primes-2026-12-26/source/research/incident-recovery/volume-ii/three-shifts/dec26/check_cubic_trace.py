"""Finite identities in cubic-trace.md, independent of the asymptotic estimates."""

from fractions import Fraction as F
from math import gcd, isqrt
from itertools import product


def norm(x, y):
    return x*x-x*y+y*y


def primes(n):
    return [p for p in range(2, n+1) if all(p % q for q in range(2, isqrt(p)+1))]


def theta_check(n):
    radius = 2*isqrt(n)+2
    theta = [0]*(n+1)
    reps = [0]*(n+1)
    for x, y in product(range(-radius, radius+1), repeat=2):
        if x % 3 != 1 or y % 3:
            continue
        m = norm(x, y)
        if m > n or gcd(m, 6) != 1:
            continue
        theta[m] += 2 if y % 2 == 0 else -1  # twice real part
        reps[m] += 1
    ps = primes(n)
    for p in ps[2:]:
        root = p % 3 == 1
        trace = 0 if not root else 2 if pow(2, (p-1)//3, p) == 1 else -1
        assert reps[p] == 2*root
        assert theta[p] == 2*trace
    cases = 0
    for a in range(1, n+1):
        for b in range(1, n//a+1):
            if gcd(a, b) == gcd(a*b, 6) == 1:
                assert theta[a]*theta[b] == 2*theta[a*b]
                assert reps[a]*reps[b] == reps[a*b]
                cases += 1
    return cases


def local_check():
    count = 0
    for p in primes(100)[2:]:
        chi = 1 if p % 3 == 1 else -1
        residues = [0]*p
        for x, y in product(range(p), repeat=2):
            residues[norm(x, y) % p] += 1
            count += 1
        assert residues[0] == p + chi*(p-1)
        assert all(h == p-chi for h in residues[1:])
    for modulus in (6, 12, 18, 24, 30, 36, 42, 54, 60, 72):
        two = modulus & -modulus
        odd = modulus//two
        e = odd*pow(odd, -1, two)
        labels = {(1, 0): 0, (0, 1): 1, (1, 1): 2}
        for x, y in product(range(modulus), repeat=2):
            u, v = (x+e*(-y-x)) % modulus, (y+e*(x-2*y)) % modulus
            assert (norm(u, v)-norm(x, y)) % modulus == 0
            assert (u-x) % odd == (v-y) % odd == 0
            if (x | y) & 1:
                assert (labels[u % 2, v % 2]-labels[x % 2, y % 2]) % 3 == 1
            count += 1
    return count


def exponent_check():
    k = F(1, 10**6)
    assert 1 + F(".008") + F(".003") + 80*k + (F(".5")+10*k)/2 - F(".5") < F(".9")
    assert 3000*(F(".002")-30*k) > 5
    assert F(".9")+4*k < 1
    assert F("1.95")/2+F("1.1")*5*k+F(".007") < F(".984")
    assert F(".998")+4*k < 1


if __name__ == "__main__":
    exponent_check()
    print(f"Passed {theta_check(20000)} multiplicative checks, {local_check()} local cases, and exponent checks.")
