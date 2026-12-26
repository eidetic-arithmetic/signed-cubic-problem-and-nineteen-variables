"""Check the CRT identity and the rational exponent margins in beyond-half.md."""

from fractions import Fraction as F
from itertools import product
from math import gcd


def check_inverse_phase():
    count = 0
    for d, a, other, c, q, r in product(
        range(1, 9), range(1, 22), range(1, 22), (-2, -1, 1, 2),
        (23, 29, 31), (23, 29, 31)
    ):
        if q == r or a == other or (a - other) % d or gcd(a, d) != 1:
            continue
        D = d * a * other
        assert gcd(q * r, D) == 1
        for b0 in range(d):
            if gcd(b0, d) != 1:
                continue
            # Multiply (5) by D q r and take the canonical integer residue.
            U = (
                c * other
                + c * (a - other) * q * pow(q, -1, D * r)
                + (a * other * b0 - c * a) * q * r * pow(q * r, -1, D)
            ) % (D * q * r)
            m, rem = divmod(U, a * other)
            assert not rem
            assert (m - b0) % d == (a * m - c) % q == (other * m - c) % r == 0
            count += 1
    assert count > 10000
    return count


def check_exponents():
    N, Q, D, H = map(F, (".002", ".503", ".0042", ".0105"))
    assert F(".0001") + 2 * N < D
    first = F("1.95") * Q + F("1.1") * D + H
    second = F("1.875") * Q + D + H
    assert first == F(".99597") and second < F(".958")
    assert max(first, second, 2 * Q - H) < F(".997")
    saving = min(F(".001"), 1 - N - F(".997")) / 2
    assert saving > F(".0004") > F(".0002") + F(".0001")


if __name__ == "__main__":
    check_exponents()
    print(f"Checked {check_inverse_phase()} CRT phases and all exponent margins.")
