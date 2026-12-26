"""Exact exponent and local checks for two-heights.md. No analytic sieve estimates."""
from fractions import Fraction as F
from itertools import permutations
from math import gcd

top, low = F(1), F(".602")
z_top, z_low = F(".4"), F(".075")
r_min, r_max = F(".204"), F(".205")
kappa = F(".000001")
a_max = top - z_top
b_max = low - r_min

# The short prime still leaves a fixed power, and the two rows fit together.
assert low - a_max - kappa > 8 * kappa
assert a_max + b_max == F(".998")
assert top - a_max - b_max - kappa > F(".001")
assert low - r_max - kappa > F(".39")
assert top - b_max - kappa > F(".6")

# The top sieve uses the open margin at 5/4. The lower height has strict slack.
assert top / 2 == F(5, 4) * z_top
assert low / 2 - 8 * kappa - r_max > F(5, 4) * z_low
assert 3 * r_min > low
assert r_min + 6 * z_low > low
assert r_min + 5 * z_low < low

# Normalized site classes, including substitution of a single prime.
replacements = 0
for i in range(3):
    g, Q = 3 - i, 108 // (3 - i)
    for retained in range(Q):
        if gcd(retained, Q) != 1 or retained % 3 != 1:
            continue
        for p in range(Q):
            if (g * retained * p + i) % 108 != 3:
                continue
            assert p == pow(retained, -1, Q)
            assert p % 3 == 1
            for q in range(p + Q, p + 8 * Q, Q):
                assert (g * retained * q + i) % 108 == 3
                replacements += 1

# At a designated prime and a sieve prime there are always two distinct unit
# roots on the free prime, in either orientation of the neighboring sites.
roots = 0
for ell in range(5, 200):
    if any(ell % a == 0 for a in range(2, ell)):
        continue
    for i, j, k in permutations(range(3)):
        for c in range(1, ell):
            inv = pow((3 - i) * c, -1, ell)
            rj, rk = (j - i) * inv % ell, (k - i) * inv % ell
            assert len({0, rj, rk}) == 3
            assert ((3 - i) * c * rj + i - j) % ell == 0
            assert ((3 - i) * c * rk + i - k) % ell == 0
            roots += 1

print(f"Exponents checked, {replacements} substitutions and {roots} root pairs")
