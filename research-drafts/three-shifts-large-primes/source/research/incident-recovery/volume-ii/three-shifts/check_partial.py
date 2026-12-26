"""Exact local calculations and margins in partial-law.md, not the limit estimates."""
from fractions import Fraction as Q
from itertools import permutations

from check_moments import log_interval


def check_margins():
    saving, h = Q(1, 150), Q(1, 80)
    support = Q(55, 1000)
    assert Q(1, 2) - Q(148, 100) * log_interval(Q(3, 2))[0] < -support
    assert h - Q(1, 2) + Q(3, 2)*log_interval(Q(4, 3))[1] < -support
    assert (support - 3*h)/2 > saving > Q(1, 300)
    assert (3*4095 + 1 - 100000*log_interval(Q(2))[0]/3)/4 < -100
    assert Q(101, 10**5) < Q(1, 100)
    assert Q(1, 100) < h < Q(1, 4)


def check_local(p):
    x = 1 if p % 3 == 1 else -1
    inert = not any(pow(a, 3, p) == 2 for a in range(p))
    assert not inert or x == 1
    F = 1 + Q(x*p, (p-1)*(p-x))

    def r(s):
        return sum(x**h for h in range(s+1))

    def phi(s):
        return p**(s-1)*(p-1) if s else 1

    def G(s):
        # Sum over powers of the hyperbola divisor with lcm at least p^s.
        return Q(r(s), phi(s)) + Q(x**(s+1)*p, phi(s+1)*(p-x))

    assert F == G(0) == Q(p-3, p-1) + G(1) + Q(1, p-1)
    for s in range(1, 11):
        assert G(s) - G(s+1) == Q(r(s), p**s)
        assert Q(1, phi(s)) - Q(1, phi(s+1)) == Q(1, p**s)
        assert 0 < G(s)/F < 1
    base = Q(p, p-x)
    if inert:
        assert Q(p-1, p)*F == 1 + Q(1, p*(p-1))
        assert F/base * (1 - 1/((p-1)*F)) == Q(p-1, p)*(1 + Q(1, (p-1)**2))
    else:
        assert Q(1, p) + Q(p-1, p)*F == base


def check_classes(p):
    # Directly count conditional valuations truncated at 3 on t = 3 + 108u.
    counts = [0]*4
    for u in range(p**3):
        n = [1 + 108//g*u for g in (3, 2, 1)]
        assert sum(v % p == 0 for v in n) <= 1
        counts[sum(v % p == 0 for v in n)] += 1
    assert counts == [(p-3)*p*p, 3*p*p, 0, 0]
    for i, j, k in permutations(range(3)):
        for s in range(1, 4):
            assert sum(1 for t in range(p**3) if (t-i) % p
                       and (t-j) % p and (t-k) % p**s == 0) == p**(3-s)


if __name__ == "__main__":
    check_margins()
    for prime in (5, 7, 11, 13, 17, 19, 23, 29, 31):
        check_local(prime)
        check_classes(prime)
    print("Strip and truncation margins, local factors and CRT classes passed.")
